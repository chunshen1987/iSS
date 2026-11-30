#include "iSS.h"

#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include "Histogram.h"
#include "Random.h"
#include "Table.h"
#include "arsenal.h"
#include "data_struct.h"
#include "jam_transport.h"
#include "microcanonical_sampler.h"
#include "sample_output.h"
#include "smash_transport.h"
#include "urqmd_output.h"
#include "urqmd_transport.h"

using iSS_data::Vec4;

struct iSS::SampleChecks {
    double momentum_flux[4][4] = {};
    std::array<double, 3> charge = {};
    Histogram pion {0., 5., 100};
    Histogram proton {0., 5., 100};
    int event_count = 0;
    int last_pid = 0;
    std::array<int, 3> particle_charge = {};

    void add(iSS &sampler, const std::vector<iSS_Hadron> &event, bool spectra) {
        for (const auto &particle : event) {
            if (particle.pid != last_pid) {
                sampler.getParticleQuantumNumbers(
                    particle.pid, particle_charge);
                last_pid = particle.pid;
            }
            // The surface uses the charge order (B, Q, S).
            charge[0] += particle_charge[0];
            charge[1] += particle_charge[2];
            charge[2] += particle_charge[1];
            const double p[4] = {
                particle.E, particle.px, particle.py, particle.pz};
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    momentum_flux[i][j] += p[i] * p[j] / p[0];

            if (spectra && particle.pid == 211) {
                pion.fill(
                    sqrt(particle.px * particle.px + particle.py * particle.py),
                    1.);
            } else if (spectra && particle.pid == 2212) {
                proton.fill(
                    sqrt(particle.px * particle.px + particle.py * particle.py),
                    1.);
            }
        }
        ++event_count;
        if (spectra) {
            pion.add_an_event();
            proton.add_an_event();
        }
    }

    void write_spectra() {
        pion.output_histogram("check_211_spectra.dat");
        proton.output_histogram("check_2212_spectra.dat");
    }
};

iSS::iSS(
    std::string path, std::string table_path, std::string particle_table_path,
    std::string inputfile, std::string surface_filename)
    : path_(path),
      table_path_(table_path),
      particle_table_path_(particle_table_path),
      surface_filename_(surface_filename) {
    flag_PCE_ = 0;
    paraRdr_ptr = new ParameterReader;
    paraRdr_ptr->readFromFile(inputfile);
}

iSS::~iSS() {
    clear();
    delete paraRdr_ptr;
}

void iSS::clear() {
    polarizor.reset();
    efa_.reset();
    spectra_sampler_.reset();
    transported_events_.clear();
    microcanonical_events_.clear();
    FOsurf_array_.clear();
    FOsurf_LRF_array_.clear();
    FOsurf_Tmunu_.clear();
    FOsurf_Q_.clear();
    FOsurf_volume_ = 0.;
    for (const auto &particle : particle_) {
        for (auto *channel : particle.decay_channels) delete channel;
    }
    particle_.clear();
}

int iSS::shell() {
    const double sampling_mode = paraRdr_ptr->getVal("MC_sampling");
#ifndef ISS_WITH_MICROCANONICAL
    if (sampling_mode == 5) {
        messager.error("MC_sampling = 5 requires ISS_ENABLE_MICROCANONICAL=ON");
        return 1;
    }
#endif
    const bool run_urqmd = paraRdr_ptr->getVal("run_urqmd_in_memory", 0) != 0;
    const bool run_smash = paraRdr_ptr->getVal("run_smash_in_memory", 0) != 0;
    const bool run_jam = paraRdr_ptr->getVal("run_jam_in_memory", 0) != 0;
    if (run_urqmd + run_smash + run_jam > 1) {
        messager.error("Choose at most one in-memory transport backend");
        return 1;
    }
    if (run_urqmd && !UrqmdTransport::available()) {
        messager.error(
            "In-memory UrQMD requires a build with ISS_ENABLE_URQMD=ON");
        return 1;
    }
    if (run_smash && !SmashTransport::available()) {
        messager.error(
            "In-memory SMASH requires a build with ISS_ENABLE_SMASH=ON");
        return 1;
    }
    if (run_jam && !JamTransport::available()) {
        messager.error("In-memory JAM requires a build with ISS_ENABLE_JAM=ON");
        return 1;
    }
    if ((run_urqmd || run_smash || run_jam) && sampling_mode == 0) {
        messager.error(
            "In-memory transport requires MC_sampling = 1 through 5");
        return 1;
    }
    if (sampling_mode != 4 && paraRdr_ptr->exist("perform_checks")
        && paraRdr_ptr->getVal("perform_checks") == 1) {
        messager.error("perform_checks = 1 requires MC_sampling = 4");
        exit(1);
    }
    const bool calculate_vn =
        (paraRdr_ptr->getVal("calculate_vn", 0) == 1 || sampling_mode == 3);
    if (calculate_vn) {
        if (sampling_mode < 0 || sampling_mode > 3
            || sampling_mode != std::floor(sampling_mode)) {
            messager.error("calculate_vn requires MC_sampling = 0, 1, 2, or 3");
            exit(1);
        }
        if (paraRdr_ptr->getVal("include_deltaf_bulk") == 1) {
            const double kind = paraRdr_ptr->getVal("bulk_deltaf_kind");
            if (kind < 0 || kind > 4 || kind != std::floor(kind)) {
                messager << "Smooth spectra and v_n do not support "
                         << "bulk_deltaf_kind = " << kind
                         << ". Use bulk_deltaf_kind = 0, 1, 2, 3, or 4, "
                         << "or set include_deltaf_bulk = 0.";
                messager.flush("error");
                exit(1);
            }
        }
    }
    if ((sampling_mode == 1 || sampling_mode == 3)
        && paraRdr_ptr->getVal("hydro_mode") == 2) {
        messager << "MC_sampling = " << sampling_mode
                 << " requires a boost-invariant surface";
        messager.flush("error");
        exit(1);
    }

    int status = read_in_FO_surface();
    if (status != 0) {
        messager << "Some errors happened in reading in the hyper-surface";
        messager.flush("error");
        exit(-1);
    }

    if (paraRdr_ptr->getVal("calculate_polarization", 0) == 1) {
        compute_spin_polarization();
    }

    // MC_sampling = 0 with calculate_vn = 1 computes the smooth spectra and
    // v_n (EmissionFunctionArray::shell) without sampling particles
    if (sampling_mode != 0 || calculate_vn) {
        set_random_seed();
        return generate_samples();
    }
    return (0);
}

bool iSS::has_samples_for_checks() {
    if (!spectra_sampler_ || FOsurf_LRF_array_.empty()
        || spectra_sampler_->get_number_of_sampled_events() == 0) {
        messager.warning(
            "Sample checks require a surface and events from MC_sampling = 4.");
        return false;
    }
    return true;
}

void iSS::perform_checks() {
    if (!has_samples_for_checks()) return;
    messager.info("Performing checks for the samples ...");
    SampleChecks checks;
    const int count = get_number_of_sampled_events();
    for (int iev = 0; iev < count; ++iev) {
        checks.add(*this, *get_hadron_list_iev(iev), true);
    }
    write_sample_reconstruction(checks);
    checks.write_spectra();
}

int iSS::read_in_FO_surface() {
    clear();
    std::vector<FO_surf> FOsurf_temp;
    read_FOdata freeze_out_data(
        paraRdr_ptr, path_, table_path_, particle_table_path_);
    // freeze_out_data.read_in_freeze_out_data(FOsurf_array_);
    freeze_out_data.read_in_freeze_out_data(FOsurf_temp, surface_filename_);
    messager << "total number of cells: " << FOsurf_temp.size();
    messager.flush("info");
    if (FOsurf_temp.size() == 0) {
        messager << "No freeze-out fluid cell, exit now ...";
        messager.flush("Warning");
        exit(1);
    }

    afterburner_type_ = freeze_out_data.get_afterburner_type();
    freeze_out_data.read_in_chemical_potentials(FOsurf_temp, particle_);
    flag_PCE_ = freeze_out_data.get_flag_PCE();

    computeFOSurfTmunu(FOsurf_temp);
    if (paraRdr_ptr->getVal("MC_sampling") == 4) {
        transform_to_local_rest_frame(FOsurf_temp, FOsurf_LRF_array_);
        if (paraRdr_ptr->getVal("calculate_polarization", 0) == 1)
            FOsurf_array_ = FOsurf_temp;
    } else {
        FOsurf_array_ = FOsurf_temp;
    }
    messager.info(" -- Read in data finished!");
    FOsurf_temp.clear();
    return (0);
}

void iSS::set_random_seed() {
    randomSeed_ = paraRdr_ptr->getVal("randomSeed");
    ran_gen_ptr_ = std::shared_ptr<RandomUtil::Random>(
        new RandomUtil::Random(randomSeed_));
}

void iSS::set_random_seed(int randomSeed_in) {
    randomSeed_ = randomSeed_in;
    ran_gen_ptr_ = std::shared_ptr<RandomUtil::Random>(
        new RandomUtil::Random(randomSeed_));
}

std::string iSS::chosen_particle_table() const {
    if (afterburner_type_ == AfterburnerType::SMASH)
        return particle_table_path_ + "/chosen_particles_SMASH.dat";
    if (afterburner_type_ == AfterburnerType::UrQMD)
        return particle_table_path_ + "/chosen_particles_urqmd_v3.3+.dat";
    if (afterburner_type_ == AfterburnerType::JAM)
        return particle_table_path_ + "/chosen_particles_JAM.dat";
    return particle_table_path_ + "/chosen_particles_s95p-v1.dat";
}

void iSS::sample_microcanonical(Table &chosen, const SampleEventSink &consume) {
#ifdef ISS_WITH_MICROCANONICAL
    if (flag_PCE_) {
        throw std::invalid_argument(
            "MC_sampling = 5 requires chemical equilibrium (no "
            "species-dependent PCE potentials)");
    }
    for (const char *flag :
         {"sample_upto_desired_particle_number", "perform_decays",
          "include_spectators", "local_charge_conservation"}) {
        if (paraRdr_ptr->getVal(flag, 0) != 0) {
            throw std::invalid_argument(
                std::string("MC_sampling = 5 does not support ") + flag);
        }
    }
    if (paraRdr_ptr->getVal("include_deltaf_shear", 0) != 0
        || paraRdr_ptr->getVal("include_deltaf_bulk", 0) != 0
        || paraRdr_ptr->getVal("include_deltaf_diffusion", 0) != 0) {
        messager.warning(
            "MC_sampling = 5 uses equilibrium Boltzmann sampling without "
            "viscous corrections");
    }
    sample_microcanonical_events(
        FOsurf_array_, particle_, chosen, *paraRdr_ptr,
        static_cast<int>(ran_gen_ptr_->seed_for_call(ran_gen_ptr_->get_seed())),
        consume);
#else
    (void)chosen;
    (void)consume;
    throw std::invalid_argument(
        "MC_sampling = 5 requires ISS_ENABLE_MICROCANONICAL=ON");
#endif
}

int iSS::generate_samples() {
    transported_events_.clear();
    microcanonical_events_.clear();
    const double sampling_mode = paraRdr_ptr->getVal("MC_sampling");
    const bool run_urqmd = paraRdr_ptr->getVal("run_urqmd_in_memory", 0) != 0;
    const bool run_smash = paraRdr_ptr->getVal("run_smash_in_memory", 0) != 0;
    const bool run_jam = paraRdr_ptr->getVal("run_jam_in_memory", 0) != 0;
    if (run_urqmd + run_smash + run_jam > 1) {
        messager.error("Choose at most one in-memory transport backend");
        return 1;
    }
    // Repeated calls must not reuse the seeds of the previous batch.
    ran_gen_ptr_->begin_sampling_call();
    const char *transport_name =
        run_jam ? "JAM" : (run_smash ? "SMASH" : "UrQMD");
    std::unique_ptr<UrqmdTransport> urqmd;
    std::unique_ptr<SmashTransport> smash;
    std::unique_ptr<JamTransport> jam;
    if (run_urqmd || run_smash || run_jam) {
        const char *seed_key =
            run_jam ? "jam_seed" : (run_smash ? "smash_seed" : "urqmd_seed");
        const double seed_override = paraRdr_ptr->getVal(seed_key, -1);
        const double seed =
            seed_override == -1 ? ran_gen_ptr_->get_seed() : seed_override;
        try {
            if (!(sampling_mode >= 1 && sampling_mode <= 5)
                || sampling_mode != std::floor(sampling_mode)) {
                throw std::invalid_argument(
                    "In-memory transport requires MC_sampling = 1 through 5");
            }
            const auto required_type =
                run_jam ? AfterburnerType::JAM
                        : (run_smash ? AfterburnerType::SMASH
                                     : AfterburnerType::UrQMD);
            if (afterburner_type_ != required_type) {
                throw std::invalid_argument(
                    run_jam ? "In-memory JAM requires afterburner_type = 3"
                    : run_smash
                        ? "In-memory SMASH requires afterburner_type = 2"
                        : "In-memory UrQMD requires afterburner_type = 1");
            }
            if (!(seed >= 1 && seed <= std::numeric_limits<int>::max())
                || seed != std::floor(seed)) {
                throw std::invalid_argument(
                    std::string(transport_name)
                    + " requires a positive integer seed from randomSeed or "
                    + seed_key);
            }
            int transport_seed = static_cast<int>(
                ran_gen_ptr_->seed_for_call(static_cast<long>(seed)));
            if (run_jam) {
                if (seed_override != -1 && seed > JamTransport::max_seed) {
                    throw std::invalid_argument(
                        "jam_seed must be in the range 1 to 900000000");
                }
                transport_seed =
                    1 + (transport_seed - 1) % JamTransport::max_seed;
                jam.reset(new JamTransport(
                    paraRdr_ptr->getVal("jam_duration", 8000.),
                    paraRdr_ptr->getVal("jam_max_step", 8000.), transport_seed));
            } else if (run_smash) {
                smash.reset(new SmashTransport(
                    paraRdr_ptr->getVal("smash_end_time", 8000.),
                    transport_seed));
            } else {
                urqmd.reset(new UrqmdTransport(
                    paraRdr_ptr->getVal("urqmd_duration", 8000.),
                    paraRdr_ptr->getVal("urqmd_max_step", 8000.),
                    transport_seed));
            }
            messager << "iSS random seed = " << ran_gen_ptr_->get_seed() << ", "
                     << transport_name
                     << " transport seed = " << transport_seed;
            messager.flush("info");
        } catch (const std::exception &error) {
            messager.error(error.what());
            return 1;
        }
    }

    Table chosen_particles(chosen_particle_table());
    Table jam_particles;
    Table *chosen = &chosen_particles;
    if (jam) {
        long count = 0;
        for (long row = 1; row <= chosen_particles.getNumberOfRows(); ++row) {
            const int pid = static_cast<int>(chosen_particles.get(1, row));
            if (jam->supports_particle(pid)) jam_particles.set(1, ++count, pid);
        }
        if (count == 0) {
            messager.error("The chosen particle list contains no JAM species");
            return 1;
        }
        messager << "JAM supports " << count << " of "
                 << chosen_particles.getNumberOfRows() << " selected species.";
        messager.flush("info");
        chosen = &jam_particles;
    }
    messager.info("Start computation and generating samples ...");
    const bool fast_sampler = sampling_mode == 4;
    const bool microcanonical = sampling_mode == 5;
    Table pT_tab, phi_tab, eta_tab;
    if (fast_sampler) {
        spectra_sampler_.reset(new FSSW(
            ran_gen_ptr_, chosen, particle_, FOsurf_LRF_array_, flag_PCE_,
            paraRdr_ptr, path_, table_path_, afterburner_type_));
    } else if (!microcanonical) {
        pT_tab.loadTableFromFile(
            table_path_ + "/bin_tables/pT_gauss_table.dat");
        phi_tab.loadTableFromFile(
            table_path_ + "/bin_tables/phi_gauss_table.dat");
        eta_tab.loadTableFromFile(
            table_path_ + "/bin_tables/eta_uni_table.dat");
        efa_.reset(new EmissionFunctionArray(
            ran_gen_ptr_, chosen, &pT_tab, &phi_tab, &eta_tab, particle_,
            FOsurf_array_, flag_PCE_, paraRdr_ptr, path_, table_path_,
            afterburner_type_));
    }

    if (urqmd || smash || jam) {
        try {
            long long collisions = 0;
            const auto evolve =
                [&](const std::vector<iSS_Hadron> &event,
                    std::vector<Vec4> *last_interaction_points) {
                    if (jam) return jam->evolve(event, last_interaction_points);
                    if (smash)
                        return smash->evolve(event, last_interaction_points);
                    auto result = urqmd->evolve(event, last_interaction_points);
                    collisions += result.collision_attempts;
                    return std::move(result.particles);
                };
            stream_transport_events(
                transport_name, evolve, urqmd ? &collisions : nullptr, *chosen);
        } catch (const std::exception &error) {
            messager.error(error.what());
            return 1;
        }
    } else if (fast_sampler) {
        spectra_sampler_->shell();
    } else if (microcanonical) {
        try {
            const bool urqmd_output =
                paraRdr_ptr->getVal("use_UrQMD_format", 0) != 0;
            if (!urqmd_output
                && paraRdr_ptr->getVal("use_OSCAR_format", 0) != 0) {
                throw std::invalid_argument(
                    "Standalone MC_sampling = 5 supports binary, gzip, or "
                    "UrQMD file output");
            }
            sample_microcanonical(
                *chosen, [&](std::vector<iSS_Hadron> &event, int, int) {
                    microcanonical_events_.push_back(std::move(event));
                });
            std::vector<std::vector<iSS_Hadron> *> events;
            events.reserve(microcanonical_events_.size());
            for (auto &event : microcanonical_events_) events.push_back(&event);
            if (urqmd_output) {
                iSS_data::write_urqmd_samples(
                    "fort.14", table_path_ + "/OSCAR_header.txt", events);
            } else if (paraRdr_ptr->getVal("use_gzip_format", 0) != 0) {
                iSS_data::write_gzip_samples("particle_samples.gz", events);
            } else if (paraRdr_ptr->getVal("use_binary_format", 0) != 0) {
                iSS_data::write_binary_samples("particle_samples.bin", events);
            }
        } catch (const std::exception &error) {
            messager.error(error.what());
            return 1;
        }
    } else {
        efa_->shell();
    }
    return 0;
}

void iSS::stream_transport_events(
    const char *name,
    const std::function<std::vector<iSS_Hadron>(
        const std::vector<iSS_Hadron> &, std::vector<Vec4> *)> &evolve,
    const long long *collision_attempts, Table &chosen) {
    messager << "Running " << name << " transport in memory ...";
    messager.flush("info");
    std::unique_ptr<iSS_data::GzipSampleWriter> gzip;
    std::unique_ptr<iSS_data::BinarySampleWriter> binary;
    if (paraRdr_ptr->getVal("use_gzip_format") != 0) {
        gzip.reset(new iSS_data::GzipSampleWriter("particle_samples.gz"));
    } else if (paraRdr_ptr->getVal("use_binary_format") != 0) {
        binary.reset(new iSS_data::BinarySampleWriter("particle_samples.bin"));
    }

    const bool check_samples = paraRdr_ptr->getVal("perform_checks", 0) == 1
                               && paraRdr_ptr->getVal("MC_sampling") == 4;
    SampleChecks checks;
    int processed = 0;
    std::vector<Vec4> last_interaction_points;
    auto *disk_positions =
        (gzip || binary) ? &last_interaction_points : nullptr;
    const auto consume = [&](std::vector<iSS_Hadron> &event, int iev,
                             int count) {
        if (check_samples) checks.add(*this, event, true);
        messager << name << " processes event: " << iev << "/" << count;
        messager.flush("info");
        auto final = evolve(event, disk_positions);
        if (gzip) {
            gzip->write(final, disk_positions);
            gzip->flush();
        } else if (binary) {
            binary->write(final, disk_positions);
            binary->flush();
        }
        if (gzip || binary) {
            event = std::move(final);
        } else {
            transported_events_.push_back(std::move(final));
        }
        ++processed;
    };
    const double sampling_mode = paraRdr_ptr->getVal("MC_sampling");
    if (sampling_mode == 5) {
        sample_microcanonical(
            chosen, [&](std::vector<iSS_Hadron> &event, int iev, int count) {
                consume(event, iev, count);
                if ((gzip || binary) && iev == count - 1)
                    microcanonical_events_.push_back(std::move(event));
            });
    } else if (sampling_mode == 4) {
        spectra_sampler_->shell(consume);
    } else {
        efa_->shell(consume);
    }
    if (gzip) gzip->close();
    if (binary) binary->close();
    if (check_samples && checks.event_count != 0) {
        write_sample_reconstruction(checks);
        checks.write_spectra();
    }
    messager << name << " processed " << processed << " samples";
    if (collision_attempts)
        messager << " with " << *collision_attempts << " collision attempts";
    messager << ".";
    messager.flush("info");
}

// this function transform all the variables to local rest frame of the fluid
// cell and trasform them to the t-z coordinate
void iSS::transform_to_local_rest_frame(
    std::vector<FO_surf> &FOsurf_ptr,
    std::vector<FO_surf_LRF> &FOsurf_LRF_ptr) {
    messager.info("Transforming fluid cells to their local rest frame ...");
    for (auto &surf_i : FOsurf_ptr) {
        FO_surf_LRF surf_LRF_i;
        surf_LRF_i.tau = surf_i.tau;
        surf_LRF_i.xpt = surf_i.xpt;
        surf_LRF_i.ypt = surf_i.ypt;
        surf_LRF_i.eta = surf_i.eta;
        surf_LRF_i.Edec = surf_i.Edec;
        surf_LRF_i.Tdec = surf_i.Tdec;
        surf_LRF_i.Pdec = surf_i.Pdec;
        surf_LRF_i.Bn = surf_i.Bn;
        surf_LRF_i.muB = surf_i.muB;
        surf_LRF_i.muS = surf_i.muS;
        surf_LRF_i.muQ = surf_i.muQ;
        surf_LRF_i.bulkPi = surf_i.bulkPi;
        surf_LRF_i.particle_mu_PCE = surf_i.particle_mu_PCE;
        surf_LRF_i.visCoeffs = surf_i.visCoeffs;
        float cosh_eta = cosh(surf_i.eta);
        float sinh_eta = sinh(surf_i.eta);
        float ut = surf_i.u0 * cosh_eta + surf_i.u3 * sinh_eta;
        float uz = surf_i.u3 * cosh_eta + surf_i.u0 * sinh_eta;
        float ux = surf_i.u1;
        float uy = surf_i.u2;
        surf_LRF_i.u_tz[0] = ut;
        surf_LRF_i.u_tz[1] = ux;
        surf_LRF_i.u_tz[2] = uy;
        surf_LRF_i.u_tz[3] = uz;
        double LorentzBoost[4][4] = {
            {ut, -ux, -uy, -uz},
            {-ux, 1. + ux * ux / (ut + 1.), ux * uy / (ut + 1.),
             ux * uz / (ut + 1.)},
            {-uy, ux * uy / (ut + 1.), 1. + uy * uy / (ut + 1.),
             uy * uz / (ut + 1.)},
            {-uz, ux * uz / (ut + 1.), uy * uz / (ut + 1.),
             1. + uz * uz / (ut + 1.)}};
        Vec4 da_upper = {
            surf_i.tau * surf_i.da0 * cosh_eta - surf_i.da3 * sinh_eta,
            -surf_i.tau * surf_i.da1, -surf_i.tau * surf_i.da2,
            -surf_i.da3 * cosh_eta + surf_i.tau * surf_i.da0 * sinh_eta};
        Vec4 da_LRF = {0., 0., 0., 0.};
        // double udotdsimga = surf_i.tau*(
        //     surf_i.u0*surf_i.da0 + surf_i.u1*surf_i.da1 +
        //     surf_i.u2*surf_i.da2
        //     + surf_i.u3*surf_i.da3/surf_i.tau);
        // double udotdsimga2 = (ut*da_upper[0] - ux*da_upper[1]
        //                       - uy*da_upper[2] - uz*da_upper[3]);
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                da_LRF[i] += LorentzBoost[i][j] * da_upper[j];
            }
            if (i == 0) {
                surf_LRF_i.da_mu_LRF[i] = da_LRF[i];
            } else {
                surf_LRF_i.da_mu_LRF[i] = -da_LRF[i];
            }
        }
        if (surf_LRF_i.da_mu_LRF[0] < 0) continue;
        // cout << "check: " << udotdsimga << "  " << udotdsimga2 << "  "
        //      << surf_i.da_mu_LRF[0] << endl;

        // transform the diffusion current
        Vec4 qmu_tz = {
            surf_i.qmu0 * cosh_eta + surf_i.qmu3 * sinh_eta, surf_i.qmu1,
            surf_i.qmu2, surf_i.qmu3 * cosh_eta + surf_i.qmu0 * sinh_eta};
        Vec4 qmu_LRF = {0., 0., 0., 0.};
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                qmu_LRF[i] += LorentzBoost[i][j] * qmu_tz[j];
            }
        }
        // cout << qmu_LRF[0] << endl;
        surf_LRF_i.qmuLRF_x = qmu_LRF[1];
        surf_LRF_i.qmuLRF_y = qmu_LRF[2];
        surf_LRF_i.qmuLRF_z = qmu_LRF[3];

        // transform the shear stress tensor
        float pi_tz[4][4];
        pi_tz[0][0] =
            (surf_i.pi00 * cosh_eta * cosh_eta
             + 2. * surf_i.pi03 * cosh_eta * sinh_eta
             + surf_i.pi33 * sinh_eta * sinh_eta);
        pi_tz[0][1] = surf_i.pi01 * cosh_eta + surf_i.pi13 * sinh_eta;
        pi_tz[0][2] = surf_i.pi02 * cosh_eta + surf_i.pi23 * sinh_eta;
        pi_tz[0][3] =
            (surf_i.pi00 * cosh_eta * sinh_eta
             + surf_i.pi03 * (cosh_eta * cosh_eta + sinh_eta * sinh_eta)
             + surf_i.pi33 * sinh_eta * cosh_eta);
        pi_tz[1][0] = pi_tz[0][1];
        pi_tz[1][1] = surf_i.pi11;
        pi_tz[1][2] = surf_i.pi12;
        pi_tz[1][3] = surf_i.pi01 * sinh_eta + surf_i.pi13 * cosh_eta;
        pi_tz[2][0] = pi_tz[0][2];
        pi_tz[2][1] = surf_i.pi12;
        pi_tz[2][2] = surf_i.pi22;
        pi_tz[2][3] = surf_i.pi02 * sinh_eta + surf_i.pi23 * cosh_eta;
        pi_tz[3][0] = pi_tz[0][3];
        pi_tz[3][1] = pi_tz[1][3];
        pi_tz[3][2] = pi_tz[2][3];
        pi_tz[3][3] =
            (surf_i.pi00 * sinh_eta * sinh_eta
             + 2. * surf_i.pi03 * sinh_eta * cosh_eta
             + surf_i.pi33 * cosh_eta * cosh_eta);
        float pi_LRF[4][4];
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                pi_LRF[i][j] = 0.;
                for (int a = 0; a < 4; a++) {
                    for (int b = 0; b < 4; b++) {
                        pi_LRF[i][j] +=
                            (LorentzBoost[i][a] * pi_tz[a][b]
                             * LorentzBoost[b][j]);
                    }
                }
            }
        }
        // std::cout << pi_LRF[0][0] << "  " << pi_LRF[0][1] << "  "
        //           << pi_LRF[0][2] << "  " << pi_LRF[0][3] << std::endl;
        surf_LRF_i.piLRF_xx = pi_LRF[1][1];
        surf_LRF_i.piLRF_xy = pi_LRF[1][2];
        surf_LRF_i.piLRF_xz = pi_LRF[1][3];
        surf_LRF_i.piLRF_yy = pi_LRF[2][2];
        surf_LRF_i.piLRF_yz = pi_LRF[2][3];

        FOsurf_LRF_ptr.push_back(surf_LRF_i);
    }
}

void iSS::compute_spin_polarization() {
    polarizor = std::unique_ptr<SpinPolarization>(new SpinPolarization(
        FOsurf_array_, particle_, path_, table_path_, *paraRdr_ptr));
    polarizor->compute_spin_polarization_shell();
}

void iSS::construct_Tmunu_from_particle_samples() {
    if (!has_samples_for_checks()) return;
    SampleChecks checks;
    const int count = get_number_of_sampled_events();
    for (int iev = 0; iev < count; ++iev) {
        checks.add(*this, *get_hadron_list_iev(iev), false);
    }
    write_sample_reconstruction(checks);
}

void iSS::write_sample_reconstruction(const SampleChecks &checks) {
    messager.info("Constructing the fluid cell T^{mu nu} from samples ...");
    const double volume = FOsurf_volume_;
    if (!std::isfinite(volume) || volume <= 0.) {
        messager.error(
            "Sample reconstruction requires a finite, positive surface volume");
        exit(1);
    }
    const int nev = checks.event_count;

    std::ofstream output("checkReconstructedTmunu.dat");
    if (!output) {
        iSS_data::sample_output_error(
            "checkReconstructedTmunu.dat", "cannot open file");
    }
    output << "# Tmunu_FOcell[GeV/fm^3]  Tmunu_Particles[GeV/fm^3]  diff"
           << std::endl;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            const double reconstructed =
                checks.momentum_flux[i][j] / (nev * volume);
            output << std::scientific << std::setprecision(8)
                   << FOsurf_Tmunu_[4 * i + j] << "  " << reconstructed << "  "
                   << (FOsurf_Tmunu_[4 * i + j] - reconstructed) << std::endl;
            messager << "check: T[" << i << "][" << j
                     << "] = " << FOsurf_Tmunu_[4 * i + j] << " GeV/fm^3,  "
                     << reconstructed << " GeV/fm^3, diff = "
                     << (FOsurf_Tmunu_[4 * i + j] - reconstructed)
                     << " GeV/fm^3";
            messager.flush("info");
        }
    }
    for (int i = 0; i < 3; i++) {
        const double charge = checks.charge[i] / nev;
        float Err = std::abs((FOsurf_Q_[i] - charge) / volume);
        if (i == 0) {  // only check net baryon density for now
            output << std::scientific << std::setprecision(8) << FOsurf_Q_[i]
                   << "  " << charge << "  " << Err << std::endl;
        }
        messager << "check: nQ[" << i << "] = " << FOsurf_Q_[i] << "," << charge
                 << ", diff = " << Err;
        messager.flush("info");
    }
    output.close();
    if (!output) {
        iSS_data::sample_output_error(
            "checkReconstructedTmunu.dat", "write failed");
    }
}

void iSS::getParticleQuantumNumbers(long monval, std::array<int, 3> &Qarr) {
    for (auto particle_i : particle_) {
        if (particle_i.monval == monval) {
            Qarr[0] = particle_i.baryon;
            Qarr[1] = particle_i.strange;
            Qarr[2] = particle_i.charge;
            return;
        }
    }
}

void iSS::computeFOSurfTmunu(std::vector<FO_surf> &FOsurf_ptr) {
    FOsurf_Tmunu_.clear();
    FOsurf_Tmunu_.resize(16, 0.);
    FOsurf_Q_.clear();
    FOsurf_Q_.resize(3, 0.);
    FOsurf_volume_ = 0.;
    float gmunu[4][4];  // define the metric
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) gmunu[i][j] = 0.;
    gmunu[0][0] = 1.;
    for (int i = 1; i < 4; i++) gmunu[i][i] = -1.;

    float u[4];
    float pi_tz[4][4];
    float Tmunu[4][4];
    for (auto &surf_i : FOsurf_ptr) {
        const double udotsigma = iSS_data::surface_flux(surf_i);
        FOsurf_Q_[0] += surf_i.Bn * udotsigma;
        FOsurf_Q_[1] += surf_i.Qn * udotsigma;
        FOsurf_Q_[2] += surf_i.Sn * udotsigma;
        float cosh_eta = cosh(surf_i.eta);
        float sinh_eta = sinh(surf_i.eta);
        u[0] = surf_i.u0 * cosh_eta + surf_i.u3 * sinh_eta;
        u[1] = surf_i.u1;
        u[2] = surf_i.u2;
        u[3] = surf_i.u3 * cosh_eta + surf_i.u0 * sinh_eta;
        // Use the same lab-frame volume convention for each surface cell.
        const double cell_volume = udotsigma / u[0];
        FOsurf_volume_ += cell_volume;
        pi_tz[0][0] =
            (surf_i.pi00 * cosh_eta * cosh_eta
             + 2. * surf_i.pi03 * cosh_eta * sinh_eta
             + surf_i.pi33 * sinh_eta * sinh_eta);
        pi_tz[0][1] = surf_i.pi01 * cosh_eta + surf_i.pi13 * sinh_eta;
        pi_tz[0][2] = surf_i.pi02 * cosh_eta + surf_i.pi23 * sinh_eta;
        pi_tz[0][3] =
            (surf_i.pi00 * cosh_eta * sinh_eta
             + surf_i.pi03 * (cosh_eta * cosh_eta + sinh_eta * sinh_eta)
             + surf_i.pi33 * sinh_eta * cosh_eta);
        pi_tz[1][0] = pi_tz[0][1];
        pi_tz[1][1] = surf_i.pi11;
        pi_tz[1][2] = surf_i.pi12;
        pi_tz[1][3] = surf_i.pi01 * sinh_eta + surf_i.pi13 * cosh_eta;
        pi_tz[2][0] = pi_tz[0][2];
        pi_tz[2][1] = surf_i.pi12;
        pi_tz[2][2] = surf_i.pi22;
        pi_tz[2][3] = surf_i.pi02 * sinh_eta + surf_i.pi23 * cosh_eta;
        pi_tz[3][0] = pi_tz[0][3];
        pi_tz[3][1] = pi_tz[1][3];
        pi_tz[3][2] = pi_tz[2][3];
        pi_tz[3][3] =
            (surf_i.pi00 * sinh_eta * sinh_eta
             + 2. * surf_i.pi03 * sinh_eta * cosh_eta
             + surf_i.pi33 * cosh_eta * cosh_eta);
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                Tmunu[i][j] =
                    (surf_i.Edec * u[i] * u[j]
                     - (surf_i.Pdec + surf_i.bulkPi)
                           * (gmunu[i][j] - u[i] * u[j])
                     + pi_tz[i][j]);
                FOsurf_Tmunu_[4 * i + j] += cell_volume * Tmunu[i][j];
            }
        }
    }
    if (FOsurf_volume_ > 0.) {
        for (auto &element : FOsurf_Tmunu_) element /= FOsurf_volume_;
    }
    // messager << "The total energy-momentum tensor from the surface:";
    // messager.flush("info");
    // for (int i = 0; i < 4; i++) {
    //     for (int j = 0; j < 4; j++) {
    //         messager << "T[" << i << "][" << j << "] = "
    //                  << std::scientific << std::setprecision(6)
    //                  << FOsurf_Tmunu_[4*i+j] << " GeV/fm^3.";
    //         messager.flush("info");
    //     }
    // }
    messager << "The total charges from the surface (B, Q, S):";
    messager.flush("info");
    for (int i = 0; i < 3; i++) {
        messager << "nQ[" << i << "] = " << std::scientific
                 << std::setprecision(6) << FOsurf_Q_[i];
        messager.flush("info");
    }
}
