#include "smash_transport.h"

#include <stdexcept>

#ifdef ISS_WITH_SMASH
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <mutex>
#include <ostream>
#include <string>
#include <utility>

#include "smash/experiment.h"
#include "smash/library.h"
#include "smash/listmodus.h"
#include "smash/propagation.h"
#include "smash/setup_particles_decaymodes.h"

namespace {

// SMASH has a process-wide particle registry, logging and random state.
std::mutex smash_mutex;

class InMemoryList : public smash::ListModus {
  public:
    InMemoryList(
        smash::Configuration config, const smash::ExperimentParameters &) {
        config.take(smash::InputKeys::modi_list_optionalQuantities);
    }

    friend std::ostream &operator<<(std::ostream &out, const InMemoryList &) {
        return out << "-- List Modus with in-memory particles\n";
    }

    void set_particles(smash::ParticleList particles) {
        pending_ = std::move(particles);
    }

    double initial_conditions(
        smash::Particles *particles, const smash::ExperimentParameters &) {
        double first_time = std::numeric_limits<double>::infinity();
        double last_time = -std::numeric_limits<double>::infinity();
        for (const auto &particle : pending_) {
            const double time = particle.position().x0();
            first_time = std::min(first_time, time);
            last_time = std::max(last_time, time);
            particles->insert(particle);
        }
        pending_.clear();
        // Match List mode: freely stream back to a common start time and
        // suppress interactions until each particle's original emission time.
        if (first_time < last_time) {
            smash::backpropagate_straight_line(particles, first_time);
        }
        return first_time;
    }

  private:
    smash::ParticleList pending_;
};

void initialize_smash() {
    smash::set_default_loglevel(einhard::INFO);
    smash::create_all_loggers(
        smash::Configuration(
            "{}", smash::Configuration::InitializeFromYAMLString));
    auto [particles, decays] = smash::load_particles_and_decaymodes({}, {});
    smash::Configuration config(
        "{}", smash::Configuration::InitializeFromYAMLString);
    config.set_value(smash::InputKeys::particles, particles);
    config.set_value(smash::InputKeys::decaymodes, decays);
    const char *tabulations = std::getenv("ISS_SMASH_TABULATIONS");
    smash::initialize_particles_decays_and_tabulations(
        config, SMASH_VERSION, tabulations ? tabulations : "");
}

}  // namespace

struct SmashTransport::State {
    State(double end, int seed) : end_time(end) {
        static std::once_flag initialize;
        std::call_once(initialize, initialize_smash);

        smash::Configuration config(
            "General: {Modus: List, Time_Step_Mode: None, Nevents: 1}\n"
            "Modi: {List: {Optional_Quantities: []}}",
            smash::Configuration::InitializeFromYAMLString);
        config.set_value(smash::InputKeys::gen_endTime, end_time);
        config.set_value(
            smash::InputKeys::gen_randomseed, static_cast<int64_t>(seed));
        experiment =
            std::make_unique<smash::Experiment<InMemoryList>>(config, ".");
    }

    const double end_time;
    std::unique_ptr<smash::Experiment<InMemoryList>> experiment;
    bool warn_about_mass = true;
    bool warn_about_shell = true;
};
#else
struct SmashTransport::State {};
#endif

bool SmashTransport::available() noexcept {
#ifdef ISS_WITH_SMASH
    return true;
#else
    return false;
#endif
}

SmashTransport::SmashTransport(double end_time, int seed) {
#ifdef ISS_WITH_SMASH
    if (!std::isfinite(end_time) || end_time <= 0. || seed <= 0) {
        throw std::invalid_argument(
            "SMASH requires a finite positive end time and a positive seed");
    }
    const std::lock_guard<std::mutex> lock(smash_mutex);
    state_ = std::make_unique<State>(end_time, seed);
#else
    (void)end_time;
    (void)seed;
    throw std::runtime_error(
        "In-memory SMASH requires a build with ISS_ENABLE_SMASH=ON");
#endif
}

SmashTransport::~SmashTransport() {
#ifdef ISS_WITH_SMASH
    const std::lock_guard<std::mutex> lock(smash_mutex);
    state_.reset();
#endif
}

std::vector<iSS_Hadron> SmashTransport::evolve(
    const std::vector<iSS_Hadron> &event) {
    return evolve(event, nullptr);
}

std::vector<iSS_Hadron> SmashTransport::evolve(
    const std::vector<iSS_Hadron> &event,
    std::vector<iSS_data::Vec4> *last_interaction_points) {
    if (last_interaction_points) last_interaction_points->clear();
#ifdef ISS_WITH_SMASH
    if (event.empty()) return {};

    const std::lock_guard<std::mutex> lock(smash_mutex);
    smash::ParticleList particles;
    particles.reserve(event.size());
    for (const auto &particle : event) {
        const double values[] = {particle.t,  particle.x,  particle.y,
                                 particle.z,  particle.E,  particle.px,
                                 particle.py, particle.pz, particle.mass};
        for (double value : values) {
            if (!std::isfinite(value)) {
                throw std::invalid_argument(
                    "SMASH input contains non-finite particle data");
            }
        }
        if (particle.t >= state_->end_time) {
            throw std::invalid_argument(
                "smash_end_time must be later than every emission time");
        }
        if (particle.E <= 0. || particle.mass < 0.) {
            throw std::invalid_argument(
                "SMASH input requires positive energy and nonnegative mass");
        }
        try {
            particles.push_back(
                smash::create_valid_smash_particle_matching_provided_quantities(
                    smash::PdgCode::from_decimal(particle.pid), particle.mass,
                    {particle.t, particle.x, particle.y, particle.z},
                    {particle.E, particle.px, particle.py, particle.pz},
                    smash::LogArea::List::id, state_->warn_about_mass,
                    state_->warn_about_shell));
        } catch (const smash::ParticleType::PdgNotFoundFailure &) {
            throw std::invalid_argument(
                "SMASH does not recognize PDG code "
                + std::to_string(particle.pid));
        }
    }

    auto &experiment = *state_->experiment;
    experiment.modus()->set_particles(std::move(particles));
    experiment.initialize_new_event();
    experiment.run_time_evolution(state_->end_time);
    experiment.do_final_interactions();
    experiment.final_output();
    experiment.increase_event_number();

    std::vector<iSS_Hadron> result;
    result.reserve(experiment.first_ensemble()->size());
    if (last_interaction_points)
        last_interaction_points->reserve(experiment.first_ensemble()->size());
    for (const auto &particle : *experiment.first_ensemble()) {
        const auto &p = particle.momentum();
        const auto &r = particle.position();
        result.push_back(
            {particle.pdgcode().get_decimal(),
             static_cast<float>(particle.effective_mass()), p.x0(), p.x1(),
             p.x2(), p.x3(), static_cast<float>(r.x0()),
             static_cast<float>(r.x1()), static_cast<float>(r.x2()),
             static_cast<float>(r.x3())});
        if (last_interaction_points) {
            // List mode propagates along straight lines between actions.
            // SMASH initializes the history time to the emission time.
            const double time = particle.get_history().time_last_collision;
            const auto point =
                r.threevec() - (r.x0() - time) * particle.velocity();
            last_interaction_points->push_back(
                {static_cast<float>(time), static_cast<float>(point.x1()),
                 static_cast<float>(point.x2()),
                 static_cast<float>(point.x3())});
        }
    }
    return result;
#else
    (void)event;
    throw std::runtime_error(
        "In-memory SMASH requires a build with ISS_ENABLE_SMASH=ON");
#endif
}
