#include "microcanonical_sampler.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

#include "ParameterReader.h"
#include "Table.h"
#include "microcanonical_sampler/microcanonical_sampler.h"
#include "smash/constants.h"
#include "smash/random.h"

namespace {

std::mutex sampler_mutex;

class TemporaryDirectory {
  public:
    TemporaryDirectory() {
        auto pattern = (std::filesystem::temp_directory_path()
                        / "iss-microcanonical-XXXXXX")
                           .string();
        const char* directory = mkdtemp(pattern.data());
        if (!directory)
            throw std::runtime_error(
                "Cannot create microcanonical input directory");
        path = directory;
    }

    ~TemporaryDirectory() { remove(); }

    void remove() {
        if (path.empty()) return;
        std::error_code error;
        std::filesystem::remove_all(path, error);
        if (!error) path.clear();
    }

    std::filesystem::path path;
};

int integer_parameter(
    ParameterReader& parameters, const char* name, int fallback, int minimum) {
    const double value = parameters.getVal(name, fallback);
    if (!(value >= minimum && value <= std::numeric_limits<int>::max())
        || value != std::floor(value)) {
        throw std::invalid_argument(
            std::string(name) + " has an invalid event or step count");
    }
    return static_cast<int>(value);
}

void write_surface(
    const std::filesystem::path& filename, const std::vector<FO_surf>& surface,
    ParameterReader& parameters) {
    std::ofstream output(filename, std::ios::binary);
    output.exceptions(std::ios::badbit | std::ios::failbit);
    const bool boost_invariant = parameters.getVal("hydro_mode") != 2;
    double low = 0., width = 1.;
    int bins = 1;
    if (boost_invariant) {
        low = parameters.getVal("eta_s_LB", -0.5);
        const double high = parameters.getVal("eta_s_RB", 0.5);
        const double max_width =
            parameters.getVal("microcanonical_delta_eta", 0.4);
        const double count = std::ceil((high - low) / max_width);
        if (!(std::isfinite(low) && std::isfinite(high)
              && std::isfinite(max_width) && high > low && max_width > 0.
              && count >= 1. && count <= std::numeric_limits<int>::max())) {
            throw std::invalid_argument(
                "Invalid boost-invariant rapidity range or "
                "microcanonical_delta_eta");
        }
        bins = static_cast<int>(count);
        width = (high - low) / bins;
    }

    // The sampler's MUSIC reader expects 34 native floats per cell. It
    // inserts the Milne Jacobian and transforms the normal into Cartesian
    // coordinates. Boost-invariant normals are per unit spacetime rapidity.
    for (const auto& cell : surface) {
        if (cell.da0 == 0.f && cell.da1 == 0.f && cell.da2 == 0.f
            && cell.da3 == 0.f)
            continue;
        float record[34] = {
            cell.tau,
            cell.xpt,
            cell.ypt,
            cell.eta,
            static_cast<float>(cell.da0 * width),
            static_cast<float>(cell.da1 * width),
            static_cast<float>(cell.da2 * width),
            static_cast<float>(cell.da3 * width),
            cell.u0,
            cell.u1,
            cell.u2,
            cell.u3,
            0.f,
            static_cast<float>(cell.Tdec / smash::hbarc),
            static_cast<float>(cell.muB / smash::hbarc),
            static_cast<float>(cell.muS / smash::hbarc),
            static_cast<float>(cell.muQ / smash::hbarc),
        };
        for (int bin = 0; bin < bins; ++bin) {
            if (boost_invariant)
                record[3] = static_cast<float>(low + (bin + 0.5) * width);
            output.write(reinterpret_cast<const char*>(record), sizeof(record));
        }
    }
    output.close();
}

std::map<int, int> write_species(
    const std::filesystem::path& filename,
    const std::vector<particle_info>& particles, Table& chosen_particles,
    double max_mass) {
    std::set<int> chosen;
    for (long row = 1; row <= chosen_particles.getNumberOfRows(); ++row)
        chosen.insert(static_cast<int>(chosen_particles.get(1, row)));

    std::ofstream output(filename);
    output.exceptions(std::ios::badbit | std::ios::failbit);
    output << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::set<int> written;
    std::map<int, int> selected;
    for (const auto& particle : particles) {
        if (!chosen.count(particle.monval)
            || !(particle.mass > 0. && particle.mass < max_mass))
            continue;
        int pid = std::abs(particle.monval);
        // Match the upstream iSS reader's aliases for UrQMD baryons whose
        // legacy IDs encode their spin with a final zero.
        if (pid == 2110 || pid == 2210 || pid == 12110 || pid == 12210)
            pid += 19920009;
        const auto code = smash::PdgCode::from_decimal(pid);
        if (!code.is_hadron()) continue;
        // The external SMASH-format reader adds antiparticles. The selection
        // predicate below keeps exactly the signed IDs chosen by iSS.
        if (written.insert(pid).second)
            output << "pdg" << pid << ' ' << particle.mass << ' '
                   << particle.width << " + " << pid << '\n';
        const int signed_pid = particle.monval > 0 ? pid : -pid;
        if (!selected.emplace(signed_pid, particle.monval).second)
            throw std::invalid_argument(
                "Duplicate microcanonical PDG ID "
                + std::to_string(signed_pid));
    }
    output.close();
    return selected;
}

void check_patch(const HyperSurfacePatch& patch) {
    const auto momentum = patch.pmu();
    if (!(momentum.x0() > 0. && std::isfinite(momentum.sqr())
          && momentum.sqr() > 0.))
        throw std::runtime_error(
            "Microcanonical patch needs finite, future-timelike four-momentum");
    const std::array<int, 3> charges = {patch.B(), patch.S(), patch.Q()};
    const auto species = patch.sampled_types();
    // Upstream initialization reduces each nonzero charge with species of
    // matching sign. Ensure that it can finish even after the other two
    // charges have already been filled.
    for (std::size_t i = 0; i < charges.size(); ++i) {
        if (charges[i] == 0) continue;
        std::array<int, 3> unit = {};
        unit[i] = charges[i] > 0 ? 1 : -1;
        if (std::none_of(
                species.begin(), species.end(), [&](ParticleTypePtr type) {
                    const std::array<int, 3> bsq = {
                        type->baryon_number(), type->strangeness(),
                        type->charge()};
                    return bsq == unit;
                }))
            throw std::runtime_error(
                "Microcanonical patch requires an elementary charge carrier "
                "missing from the chosen particle list");
    }
}

}  // namespace

void sample_microcanonical_events(
    const std::vector<FO_surf>& surface,
    const std::vector<particle_info>& particle_table, Table& chosen_particles,
    ParameterReader& parameters, int seed, const SampleEventSink& consume) {
    const int events =
        integer_parameter(parameters, "number_of_repeated_sampling", 1, 0);
    if (events == 0) return;
    const int warmup = integer_parameter(
        parameters, "microcanonical_warmup_steps", 1000000, 1);
    const int interval = integer_parameter(
        parameters, "microcanonical_steps_between_events", 500, 1);
    const double patch_energy =
        parameters.getVal("microcanonical_patch_energy", 10.);
    const double max_mass = parameters.getVal("microcanonical_max_mass", 2.5);
    if (!(std::isfinite(patch_energy) && patch_energy > 0.
          && std::isfinite(max_mass) && max_mass > 0.))
        throw std::invalid_argument(
            "Microcanonical patch energy and maximum mass must be finite and "
            "positive");

    TemporaryDirectory inputs;
    const auto surface_file = inputs.path / "surface.dat";
    const auto particle_file = inputs.path / "particles.txt";
    write_surface(surface_file, surface, parameters);
    const auto selected = write_species(
        particle_file, particle_table, chosen_particles, max_mass);
    const auto is_sampled = [&](ParticleTypePtr type) {
        return selected.count(type->pdgcode().get_decimal()) != 0;
    };

    // Upstream owns the species table and RNG globally. Keep both valid and
    // private to this run for the lifetime of the patches and Markov chain.
    const std::lock_guard<std::mutex> lock(sampler_mutex);
    smash::random::set_seed(static_cast<std::uint32_t>(seed));
    sampler::read_particle_list(
        particle_file.string(), ParticleListFormat::SMASH);
    const auto& types = ParticleType::list_all();
    if (std::none_of(types.begin(), types.end(), [&](const ParticleType& type) {
            return is_sampled(&type) && type.baryon_number() == 0
                   && type.strangeness() == 0 && type.charge() == 0;
        }))
        throw std::invalid_argument(
            "Microcanonical sampling requires a selected neutral, nonstrange "
            "meson");

    // Match the external standalone sampler's Boltzmann distribution.
    constexpr bool quantum_statistics = false;
    HyperSurfacePatch full(
        surface_file.string(),
        HyperSurfacePatch::InputFormat::MUSIC_ASCII_3plus1D, {}, is_sampled,
        quantum_statistics);
    inputs.remove();
    const auto momentum = full.pmu();
    if (momentum.x0() == 0. && momentum.threevec().sqr() == 0. && full.B() == 0
        && full.S() == 0 && full.Q() == 0) {
        for (int index = 0; index < events; ++index) {
            std::vector<iSS_Hadron> event;
            consume(event, index, events);
        }
        return;
    }

    check_patch(full);
    std::vector<HyperSurfacePatch> patches;
    if (full.pmu().abs() > patch_energy && full.Ncells() > 1) {
        if (full.pmu().abs() / patch_energy > std::numeric_limits<int>::max())
            throw std::invalid_argument(
                "Microcanonical patch energy is too small for this surface");
        patches = full.split(patch_energy);
    } else {
        patches.push_back(std::move(full));
    }
    MicrocanonicalSampler sampler(is_sampled, 0, quantum_statistics);
    std::vector<MicrocanonicalSampler::SamplerParticleList> samples(
        patches.size());
    for (std::size_t index = 0; index < patches.size(); ++index) {
        check_patch(patches[index]);
        sampler.initialize(patches[index], samples[index]);
        if (samples[index].size() < 2)
            throw std::runtime_error(
                "Microcanonical patch cannot initialize two particles. "
                "Increase microcanonical_patch_energy or the surface size");
    }

    step_until_sufficient_decorrelation(sampler, patches, samples, warmup);
    for (int index = 0; index < events; ++index) {
        step_until_sufficient_decorrelation(
            sampler, patches, samples, interval);
        std::vector<iSS_Hadron> event;
        for (std::size_t patch = 0; patch < patches.size(); ++patch) {
            for (const auto& particle : samples[patch]) {
                const auto& r = patches[patch].cell(particle.cell_index).r;
                const auto& p = particle.momentum;
                event.push_back(
                    {selected.at(particle.type->pdgcode().get_decimal()),
                     static_cast<float>(particle.type->mass()), p.x0(), p.x1(),
                     p.x2(), p.x3(), static_cast<float>(r.x0()),
                     static_cast<float>(r.x1()), static_cast<float>(r.x2()),
                     static_cast<float>(r.x3())});
            }
        }
        consume(event, index, events);
    }
}
