#include "jam_transport.h"

#include <stdexcept>

#ifdef ISS_WITH_JAM
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <mutex>
#include <string>

#include "jam2/JAM.h"

namespace {

std::mutex jam_mutex;

constexpr const char* table_names[] = {"BWintjam2a.dat", "BWintjam2b.dat"};

class JamTables {
  public:
    explicit JamTables(Pythia8::Settings& settings) {
        const char* path = std::getenv("ISS_JAM_TABULATIONS");
        directory_ = std::filesystem::absolute(path ? path : ".");
        std::filesystem::create_directories(directory_);
        const char* keys[] = {"Cascade:bwFileName1", "Cascade:bwFileName2"};
        for (int i = 0; i < 2; ++i) {
            auto file = directory_ / table_names[i];
            if (!std::filesystem::exists(file)) {
                if (scratch_.empty()) {
                    auto pattern = (directory_ / ".iss-jam-XXXXXX").string();
                    const char* scratch = mkdtemp(pattern.data());
                    if (!scratch)
                        throw std::runtime_error(
                            "Cannot create a temporary JAM table directory");
                    scratch_ = scratch;
                }
                file = scratch_ / table_names[i];
            }
            settings.word(keys[i], file.string());
        }
    }

    ~JamTables() {
        if (scratch_.empty()) return;
        std::error_code error;
        std::filesystem::remove_all(scratch_, error);
    }

    void publish() const {
        if (scratch_.empty()) return;
        for (const char* name : table_names) {
            const auto generated = scratch_ / name;
            if (std::filesystem::exists(generated))
                std::filesystem::rename(generated, directory_ / name);
        }
    }

  private:
    std::filesystem::path directory_, scratch_;
};

std::string xml_directory() {
    const char* override = std::getenv("ISS_JAM_PYTHIA8DATA");
    std::string directory = override ? override : ISS_JAM_XMLDIR;
    if (!std::ifstream(directory + "/Index.xml")) {
        throw std::runtime_error(
            "Cannot read JAM's PYTHIA 8.244mod2 XML data. Set "
            "ISS_JAM_PYTHIA8DATA to its xmldoc directory");
    }
    return directory + "/";
}

class SampleInitialCondition : public jam2::UserInitialCondition {
  public:
    explicit SampleInitialCondition(jam2::JAM& jam)
        : jam2::UserInitialCondition(jam.settings, nullptr, jam.rndm),
          jam_(jam) {}

    void init() override {
        jamParticleData = jam_.jamParticleData;
        particleData = jamParticleData->getParticleData();
        outputPhaseSpace = 0;
        masA = masB = 0;
        pzAcm = pzBcm = eA = eB = mA = mB = 0.;
        gamA = gamB = 1.;
        yCM = bMin = bMax = eLab = pLab = zSep = 0.;
        eCM = settings->parm("Beams:eCM");
    }

    void generate(jam2::Collision* event, int) override {
        for (auto& particle : pending) {
            particle->setLifeTime(
                particle->getTf()
                + jamParticleData->lifeTime(
                    particle->getParticleDataEntry(), particle->getMass(),
                    particle->getP().e()));
            event->setPListB(particle.get());
            particle.release();  // JAM owns the particle once inserted.
        }
        pending.clear();
    }

    std::vector<std::unique_ptr<jam2::EventParticle>> pending;

  private:
    jam2::JAM& jam_;
};

std::unique_ptr<jam2::EventParticle> make_particle(
    const iSS_Hadron& input, jam2::JamParticleData& data, double duration) {
    for (double component :
         {input.E, input.px, input.py, input.pz,
          static_cast<double>(input.mass), static_cast<double>(input.t),
          static_cast<double>(input.x), static_cast<double>(input.y),
          static_cast<double>(input.z)}) {
        if (!std::isfinite(component))
            throw std::invalid_argument(
                "JAM input contains non-finite particle data");
    }
    if (!(input.E > 0.) || input.mass < 0. || input.t >= duration) {
        throw std::invalid_argument(
            "JAM requires positive energy, nonnegative mass, and emission "
            "before jam_duration");
    }
    const double on_shell = std::hypot(
        input.mass, std::hypot(input.px, std::hypot(input.py, input.pz)));
    if (std::abs(input.E - on_shell) > 1e-6 * std::max(1., input.E)) {
        throw std::invalid_argument(
            "JAM input energy is inconsistent with its momentum and mass");
    }
    // PYTHIA's lookup uses the absolute ID for the entry. Check the signed ID
    // as well, so an invalid antiparticle cannot enter the cascade.
    if (!data.getParticleData()->isParticle(input.pid)
        || !data.hasPid(input.pid)) {
        throw std::invalid_argument(
            "JAM does not recognize PDG code " + std::to_string(input.pid));
    }
    auto* type = data.find(input.pid);
    const Pythia8::Vec4 vertex(input.x, input.y, input.z, input.t);
    const Pythia8::Vec4 momentum(input.px, input.py, input.pz, input.E);
    auto particle = std::make_unique<jam2::EventParticle>(
        input.pid, input.mass, vertex, momentum, type);
    particle->setPID(data.pid(input.pid));
    // Keep the original vertex and formation time. Only the propagation
    // coordinate is moved to the common cascade start at zero.
    particle->setR(particle->propagate(0., 0));
    if (input.t > 0.) {
        particle->setConstQuark(0, 0);
        particle->setConstQuark(1, 0);
    }
    return particle;
}

}  // namespace

struct JamTransport::State {
    explicit State(double duration_in, int steps, int seed)
        : duration(duration_in), jam("", xml_directory(), false) {
        jam.settings->mode("Cascade:initialCondition", 3);
        jam.settings->mode("Cascade:model", 1);
        jam.settings->mode("Cascade:TimeStep", steps);
        jam.settings->parm("Cascade:TimeStepSize", duration / steps);
        // The afterburner gets each collision's energy from the incoming
        // hadron pair, so the hydro beam energy is irrelevant here.
        // Use a fixed reference sqrt(s) of 200 GeV to initialize PYTHIA.
        jam.settings->parm("Beams:eCM", 200.);
        jam.settings->flag("Random:setSeed", true);
        jam.settings->mode("Random:seed", seed);
        // Match the stable hadrons configured by upstream's cascade.inp.
        for (int pdg :
             {111, 221, 311, 321, 3122, 3212, 3112, 3222, 3322, 3312, 3334})
            jam.particleData->mayDecay(pdg, false);
        JamTables tables(*jam.settings);
        // JAM takes ownership of the external initial-condition object.
        initial = new SampleInitialCondition(jam);
        if (!jam.init(initial))
            throw std::runtime_error("JAM initialization failed");
        tables.publish();
    }

    double duration;
    jam2::JAM jam;
    SampleInitialCondition* initial;
};
#else
struct JamTransport::State {};
#endif

bool JamTransport::available() noexcept {
#ifdef ISS_WITH_JAM
    return true;
#else
    return false;
#endif
}

JamTransport::JamTransport(double duration, double max_step, int seed) {
#ifdef ISS_WITH_JAM
    if (!std::isfinite(duration) || duration < .02 || !std::isfinite(max_step)
        || max_step < .01 || seed < 1 || seed > max_seed) {
        throw std::invalid_argument(
            "JAM requires duration >= 0.02 fm/c, max step >= 0.01 fm/c, "
            "and a seed in [1, 900000000]");
    }
    // JAM's propagation skips the single-step case. Use equal steps so the
    // propagation reaches the requested duration without overshooting it.
    const double steps = std::max(2., std::ceil(duration / max_step));
    if (steps >= std::numeric_limits<int>::max() || duration / steps < .01) {
        throw std::invalid_argument(
            "JAM duration and max step yield an unsupported step size or "
            "count");
    }
    const std::lock_guard<std::mutex> lock(jam_mutex);
    state_ = std::make_unique<State>(duration, static_cast<int>(steps), seed);
#else
    (void)duration;
    (void)max_step;
    (void)seed;
    throw std::runtime_error(
        "In-memory JAM requires a build with ISS_ENABLE_JAM=ON");
#endif
}

JamTransport::~JamTransport() {
#ifdef ISS_WITH_JAM
    const std::lock_guard<std::mutex> lock(jam_mutex);
    state_.reset();
#endif
}

bool JamTransport::supports_particle(int pdg_id) const {
#ifdef ISS_WITH_JAM
    const std::lock_guard<std::mutex> lock(jam_mutex);
    auto& data = *state_->jam.jamParticleData;
    return data.getParticleData()->isParticle(pdg_id) && data.hasPid(pdg_id);
#else
    (void)pdg_id;
    return false;
#endif
}

std::vector<iSS_Hadron> JamTransport::evolve(
    const std::vector<iSS_Hadron>& event,
    std::vector<iSS_data::Vec4>* last_interaction_points) {
    if (last_interaction_points) last_interaction_points->clear();
#ifdef ISS_WITH_JAM
    if (event.empty()) return {};

    const std::lock_guard<std::mutex> lock(jam_mutex);
    auto& jam = state_->jam;
    auto& pending = state_->initial->pending;
    pending.clear();
    pending.reserve(event.size());
    for (const auto& input : event) {
        pending.push_back(
            make_particle(input, *jam.jamParticleData, state_->duration));
    }
    if (!jam.next()) throw std::runtime_error("JAM failed to evolve the event");

    const auto& particles = jam.getEvent();
    std::vector<iSS_Hadron> result;
    result.reserve(particles.size());
    if (last_interaction_points)
        last_interaction_points->reserve(particles.size());
    for (auto* particle : particles) {
        const auto p = particle->getP();
        const auto r = particle->getR();
        result.push_back(
            {particle->getID(), static_cast<float>(particle->getMass()), p.e(),
             p.px(), p.py(), p.pz(), static_cast<float>(r.e()),
             static_cast<float>(r.px()), static_cast<float>(r.py()),
             static_cast<float>(r.pz())});
        if (last_interaction_points) {
            const auto v = particle->getV();
            last_interaction_points->push_back(
                {static_cast<float>(v.e()), static_cast<float>(v.px()),
                 static_cast<float>(v.py()), static_cast<float>(v.pz())});
        }
    }
    return result;
#else
    (void)event;
    throw std::runtime_error(
        "In-memory JAM requires a build with ISS_ENABLE_JAM=ON");
#endif
}
