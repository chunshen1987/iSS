// Copyright @ 2020 Chun Shen

#include "FSSW.h"

#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_expint.h>
#include <gsl/gsl_sf_lambert.h>
#include <stdio.h>
#include <stdlib.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "ParameterReader.h"
#include "RandomVariable1DArray.h"
#include "RandomVariable2DArray.h"
#include "Stopwatch.h"
#include "arsenal.h"
#include "data_struct.h"
#include "readindata.h"
#include "sample_output.h"
#include "urqmd_output.h"

#ifdef _OPENMP
#include <omp.h>
#else
#define omp_get_thread_num() 0
#define omp_get_max_threads() 1
#endif

using iSS_data::AMOUNT_OF_OUTPUT;
using iSS_data::hbarC;
using iSS_data::VecD4;
using std::cout;
using std::endl;
using std::ifstream;
using std::ofstream;
using std::ostream;
using std::setw;
using std::string;
using std::vector;

//***************************************************************************
FSSW::FSSW(
    std::shared_ptr<RandomUtil::Random> ran_gen, Table *chosen_particles_in,
    std::vector<particle_info> particles_in,
    const std::vector<FO_surf_LRF> &FOsurf_ptr_in, int flag_PCE,
    ParameterReader *paraRdr_in, string path, string table_path,
    AfterburnerType afterburner_type)
    : path_(path),
      table_path_(table_path),
      afterburner_type_(afterburner_type),
      FOsurf_ptr(FOsurf_ptr_in) {
    ran_gen_ptr = ran_gen;

    // get info
    flag_PCE_ = flag_PCE;

    iEoS_MUSIC_ = paraRdr_in->getVal("iEoS_MUSIC");

    particles = particles_in;
    const int Nparticles = particles.size();
    particleIndex_.reserve(particles.size());
    for (int i = 0; i < Nparticles; ++i) {
        particleIndex_.emplace(particles[i].monval, i);
    }

    // FOsurf_ptr = FOsurf_ptr_in;
    FO_length = FOsurf_ptr.size();

    paraRdr = paraRdr_in;

    hydro_mode = paraRdr->getVal("hydro_mode");

    use_urqmd_format_ = paraRdr->getVal("use_UrQMD_format", 0) != 0;
    USE_OSCAR_FORMAT = paraRdr->getVal("use_OSCAR_format");
    USE_OSCAR2013 = paraRdr->getVal("use_OSCAR2013", 0);
    USE_GZIP_FORMAT = paraRdr->getVal("use_gzip_format");
    USE_BINARY_FORMAT = paraRdr->getVal("use_binary_format");

    if (paraRdr->getVal("include_deltaf_shear", 1) == 0) {
        INCLUDE_SHEAR_DELTAF = false;
    } else {
        INCLUDE_SHEAR_DELTAF = true;
    }
    if (paraRdr->getVal("include_deltaf_bulk", 1) == 0) {
        INCLUDE_BULK_DELTAF = false;
    } else {
        INCLUDE_BULK_DELTAF = true;
    }
    if (paraRdr->getVal("include_deltaf_diffusion", 0) == 0) {
        INCLUDE_DIFFUSION_DELTAF = false;
    } else {
        INCLUDE_DIFFUSION_DELTAF = true;
    }

    bulk_deltaf_kind_ = paraRdr->getVal("bulk_deltaf_kind", 20);
    deltaf_max_ratio_ = paraRdr->getVal("deltaf_max_ratio", 1.0);
    deltaf_max_ratio_ = std::max(0., std::min(1., deltaf_max_ratio_));
    if (deltaf_max_ratio_ == 0.) {
        INCLUDE_SHEAR_DELTAF = false;
        INCLUDE_BULK_DELTAF = false;
        INCLUDE_DIFFUSION_DELTAF = false;
    }
    // bound on 1 + delta f used by the momentum rejection sampler
    deltaf_envelope_ = 1.;
    if (INCLUDE_SHEAR_DELTAF || INCLUDE_BULK_DELTAF
        || INCLUDE_DIFFUSION_DELTAF) {
        deltaf_envelope_ += deltaf_max_ratio_;
    }

    NEoS_deltaf_kind_ = -1;
    if (INCLUDE_BULK_DELTAF || INCLUDE_SHEAR_DELTAF) {
        if (bulk_deltaf_kind_ == 21) {
            NEoS_deltaf_kind_ = 1;
        } else if (bulk_deltaf_kind_ == 20) {
            NEoS_deltaf_kind_ = 0;
        }
    }

    local_charge_conservation = paraRdr->getVal("local_charge_conservation");
    number_of_repeated_sampling =
        (paraRdr->getVal("number_of_repeated_sampling"));
    maximumSamplingEvents_ = paraRdr->getVal("maximum_sampling_events");

    flag_output_samples_into_files =
        (paraRdr->getVal("output_samples_into_files"));
    flag_store_samples_in_memory = 1;
    Hadron_list = new vector<vector<iSS_Hadron> *>;

    if (paraRdr->getVal("perform_decays") == 1
        && paraRdr->getVal("run_jam_in_memory", 0) == 0) {
        flag_perform_decays_ = true;
        decayer_ptr_ = std::unique_ptr<particle_decay>(
            new particle_decay(ran_gen_ptr, afterburner_type_, table_path_));
    } else {
        flag_perform_decays_ = false;
    }

    int flag_include_spectators = paraRdr->getVal("include_spectators", 0);
    if (flag_include_spectators != 0) {
        flag_spectators_ = true;
        spectators_ptr_ = std::unique_ptr<Spectators>(
            new Spectators(flag_include_spectators));
        std::ostringstream spectatorFilename;
        spectatorFilename << path_ << "/spectators.dat";
        spectators_ptr_->readInSpectatorsFromFile(spectatorFilename.str());
    } else {
        flag_spectators_ = false;
    }

    // deal with chosen_particle_xxx tables
    number_of_chosen_particles = chosen_particles_in->getNumberOfRows();
    chosen_particles_sampling_table.resize(number_of_chosen_particles, 0);
    std::vector<int> unidentifiedPid_table;
    // first copy the chosen_particles table, but now using indecies
    // instead of monval
    int current_idx = 0;
    for (int m = 0; m < number_of_chosen_particles; m++) {
        int monval = chosen_particles_in->get(1, m + 1);
        for (int n = 0; n < Nparticles; n++) {
            if (particles[n].monval == monval) {
                chosen_particles_sampling_table[current_idx] = n;
                current_idx++;
                break;
            } else if (n == Nparticles - 1) {
                unidentifiedPid_table.push_back(monval);
            }
        }
    }
    // check whether all chosen particles are in the particle list
    if (number_of_chosen_particles != current_idx) {
        messager_ << "not all chosen particles are "
                  << "in the pdg particle list!";
        messager_.flush("warning");
        messager_ << "There are " << number_of_chosen_particles - current_idx
                  << " particles can not be found in the pdg particle list!";
        messager_.flush("warning");
        messager_ << "Their monte carlo numbers are:";
        messager_.flush("warning");
        for (auto const &ipart : unidentifiedPid_table) {
            messager_ << ipart;
            messager_.flush("warning");
        }
        number_of_chosen_particles = current_idx;
    }

    // sort particle list by its mass
    for (int m = 0; m < number_of_chosen_particles; m++) {
        for (int n = 0; n < number_of_chosen_particles - m - 1; n++)
            if (particles[chosen_particles_sampling_table[n]].mass
                > particles[chosen_particles_sampling_table[n + 1]].mass) {
                // swap them
                int particle_idx = chosen_particles_sampling_table[n + 1];
                chosen_particles_sampling_table[n + 1] =
                    (chosen_particles_sampling_table[n]);
                chosen_particles_sampling_table[n] = particle_idx;
            }
    }

    OSCAR_header_filename_ = table_path_ + "/OSCAR_header.txt";
    OSCAR_output_filename_ = "OSCAR.DAT";

    dN_dxtdy_for_one_particle_species.resize(FO_length, 0.);

    gsl_rng_env_setup();
    gsl_type_random_number = gsl_rng_default;
    gsl_random_r = gsl_rng_alloc(gsl_type_random_number);
    gsl_rng_set(
        gsl_random_r, ran_gen_ptr->seed_for_call(ran_gen_ptr->get_seed()));

    // arrays for bulk delta f coefficients
    if (INCLUDE_BULK_DELTAF) {
        if (bulk_deltaf_kind_ == 0) {
            bulkdf_coeff_ =
                std::unique_ptr<Table>(new Table(
                    table_path_
                    + "/deltaf_tables/"
                      "BulkDf_Coefficients_Hadrons_s95p-v0-PCE.dat"));
        } else if (bulk_deltaf_kind_ == 11) {
            load_bulk_deltaf_14mom_table(table_path_ + "/deltaf_tables");
        }
    }

    if (iEoS_MUSIC_ == 20) {
        // the 4D delta f coefficients are interpolated per cell by
        // read_FOdata (surf->visCoeffs), which only does so with regulateEOS
        if (NEoS_deltaf_kind_ >= 0 && paraRdr->getVal("regulateEOS", 0) != 1) {
            messager_ << "EOS_to_use = 20 with bulk_deltaf_kind = "
                      << bulk_deltaf_kind_ << " requires regulateEOS = 1";
            messager_.flush("error");
            exit(1);
        }
    } else {
        if (NEoS_deltaf_kind_ == 1) {
            load_CE_deltaf_NEOSBQS_table(table_path_ + "/deltaf_tables");
        } else if (NEoS_deltaf_kind_ == 0) {
            load_22mom_deltaf_NEOSBQS_table(table_path_ + "/deltaf_tables");
        }
    }

    // load table for diffusion delta f coeffient
    if (INCLUDE_DIFFUSION_DELTAF) {
        load_deltaf_qmu_coeff_table(
            table_path_ + "/deltaf_tables/Coefficients_RTA_diffusion.dat");
    }

    // Yields and sampled momenta use the same coefficients for each cell.
    cellFactors_.resize(FO_length);
    for (long l = 0; l < FO_length; ++l) {
        const auto &surf = FOsurf_ptr[l];
        auto &factors = cellFactors_[l];
        auto &visCoefficients = factors.visCoefficients;
        if (iEoS_MUSIC_ == 20) {
            if (NEoS_deltaf_kind_ >= 0) {
                visCoefficients = surf.visCoeffs;
            }
            if (NEoS_deltaf_kind_ == 1) {
                // the 4D table stores {c2_hat, zeta_hat, eta_hat}
                convertCECoefficients(visCoefficients);
            }
        } else if (NEoS_deltaf_kind_ == 1) {
            getCENEOSBQSCoefficients(
                surf.Edec, std::abs(surf.Bn), visCoefficients);
        } else if (NEoS_deltaf_kind_ == 0) {
            get22momNEOSBQSCoefficients(surf.Edec, surf.Bn, visCoefficients);
        }

        if (INCLUDE_BULK_DELTAF && NEoS_deltaf_kind_ < 0) {
            if (bulk_deltaf_kind_ == 11) {
                getbulkvisCoefficients(surf.Tdec, surf.muB, visCoefficients);
            } else {
                getbulkvisCoefficients(surf.Tdec, visCoefficients);
            }
        }
        if (INCLUDE_DIFFUSION_DELTAF) {
            factors.diffusionCoefficient =
                get_deltaf_qmu_coeff(surf.Tdec, surf.muB);
        }
    }

    // The yield of every species loops over all cells, and that loop is
    // limited by memory traffic. Keep what it reads in one compact array.
    yieldCells_.resize(FO_length);
    for (long l = 0; l < FO_length; ++l) {
        const auto &surf = FOsurf_ptr[l];
        auto &cell = yieldCells_[l];
        cell.Tdec = surf.Tdec;
        cell.muB = surf.muB;
        cell.muS = surf.muS;
        cell.muQ = surf.muQ;
        cell.dsigma0 = surf.da_mu_LRF[0];
        cell.bulkPi = surf.bulkPi;
        cell.beta = 1. / static_cast<double>(cell.Tdec);
        cell.coefficients.fill(0.);
        const auto &coefficients = cellFactors_[l].visCoefficients;
        if (coefficients.size() > cell.coefficients.size()) {
            messager_ << "FSSW: " << coefficients.size()
                      << " delta f coefficients per cell, at most "
                      << cell.coefficients.size() << " are supported";
            messager_.flush("error");
            exit(1);
        }
        std::copy(
            coefficients.begin(), coefficients.end(),
            cell.coefficients.begin());
    }

    // create arrays for special functions who are needed to compute
    // particle yields
    initialize_special_function_arrays();
}
//***************************************************************************

//***************************************************************************
FSSW::~FSSW() {
    if (INCLUDE_BULK_DELTAF) {
        if (bulk_deltaf_kind_ == 11) {
            for (int i = 0; i < deltaf_bulk_coeff_14mom_table_length_T_; i++) {
                delete[] deltaf_bulk_coeff_14mom_c0_tb_[i];
                delete[] deltaf_bulk_coeff_14mom_c1_tb_[i];
                delete[] deltaf_bulk_coeff_14mom_c2_tb_[i];
            }
            delete[] deltaf_bulk_coeff_14mom_c0_tb_;
            delete[] deltaf_bulk_coeff_14mom_c1_tb_;
            delete[] deltaf_bulk_coeff_14mom_c2_tb_;
        }
    }

    if (INCLUDE_DIFFUSION_DELTAF) {
        for (int i = 0; i < deltaf_qmu_coeff_table_length_T; i++) {
            delete[] deltaf_qmu_coeff_tb[i];
        }
        delete[] deltaf_qmu_coeff_tb;
    }

    gsl_rng_free(gsl_random_r);

    // clean arrays for special functions
    for (int i = 0; i < sf_tb_length; i++) {
        delete[] sf_bessel_Kn[i];
        if (INCLUDE_DIFFUSION_DELTAF) {
            delete[] sf_expint_En[i];
        }
    }
    delete[] sf_bessel_Kn;
    if (INCLUDE_DIFFUSION_DELTAF) {
        delete[] sf_expint_En;
    }

    for (auto *event : *Hadron_list) {
        delete event;
    }
    delete Hadron_list;
}
//***************************************************************************

//***************************************************************************
inline long FSSW::determine_number_to_sample(
    double dN_dy_in, int model, double para1, RandomUtil::Random &ran,
    gsl_rng *multiplicity) {
    // From a non-integer averaged particles number dN, return an actual
    // interger particle number that can be used in sampling.
    if (dN_dy_in < 0) {
        cout << "FSSW::"
             << "determine_number_to_sample error: "
             << "dN_dy should be positive but receives " << dN_dy_in << endl;
        exit(-1);
    }
    double dN_dy = dN_dy_in;
    long number_to_sample;
    long dN_dy_int = long(dN_dy);               // integer part
    double dN_dy_fraction = dN_dy - dN_dy_int;  // fractional part
    double p, k;                                // parameters in NBD

    // determine actual number of particles
    switch (model)  // explained in parameters.dat
    {
        case 1:  // with possibly 1 more particle
            number_to_sample = dN_dy_int;
            // lucky! 1 more particle...
            if (ran.rand_uniform() < dN_dy_fraction) number_to_sample++;
            break;
        case 10:  // use NBD
            k = para1 * dN_dy_fraction;
            p = 1.0 / (1.0 + para1);
            if (k < 1e-15)
                number_to_sample = dN_dy_int;
            else
                number_to_sample =
                    (dN_dy_int + gsl_ran_negative_binomial(multiplicity, p, k));
            break;
        case 20:
            k = para1 * dN_dy;
            p = 1.0 / (1.0 + para1);
            if (k < 1e-15)
                number_to_sample = dN_dy_int;
            else
                number_to_sample =
                    (gsl_ran_negative_binomial(multiplicity, p, k));
            break;
        case 30:  // use Poisson distribution
            if (dN_dy < 1e-15)
                number_to_sample = 0;
            else
                number_to_sample = gsl_ran_poisson(multiplicity, dN_dy);
            break;
        default:
            cout << "FSSW::"
                 << "determine_number_to_sample error: "
                 << "the model specified (" << model << ") "
                 << "to determine the number of particles is not found" << endl;
            exit(-1);
    }

    return number_to_sample;
}
//***************************************************************************

//***************************************************************************
bool FSSW::particles_are_the_same(int idx1, int idx2) {
    if (particles[idx1].sign != particles[idx2].sign) return false;
    if (particles[idx1].gspin != particles[idx2].gspin) return false;
    if (particles[idx1].baryon != particles[idx2].baryon) return false;
    if (particles[idx1].strange != particles[idx2].strange) return false;
    if (particles[idx1].charge != particles[idx2].charge) return false;
    double tolerance = paraRdr->getVal("grouping_tolerance");
    if (std::abs(
            (particles[idx1].mass - particles[idx2].mass)
            / (particles[idx2].mass + 1e-30))
        > tolerance)
        return false;
    if (flag_PCE_ == 1) {
        for (long l = 0; l < FO_length; l++) {
            double chem1 = FOsurf_ptr[l].particle_mu_PCE[idx1];
            double chem2 = FOsurf_ptr[l].particle_mu_PCE[idx2];
            if (std::abs((chem1 - chem2) / (chem2 + 1e-30)) > tolerance) {
                return false;
            }
        }
    }
    return true;
}

//***************************************************************************
struct FSSW::EventTotals {
    std::array<double, 7> sum = {};
    std::array<double, 7> sum_squared = {};
    int count = 0;
    long unknown = 0;
};

void FSSW::finish_sampled_events(TransportEventStreams *streams) {
    if (flag_perform_decays_ && afterburner_type_ != AfterburnerType::SMASH) {
        perform_resonance_feed_down(Hadron_list, streams);
    }
    if (flag_spectators_) addSpectatorsToHadronList();
}

void FSSW::shell(const SampleEventSink &consume) {
    if (consume) {
        const int count = sampling_event_count();
        EventTotals totals;
        sample_transport_batches(
            count, *Hadron_list, *ran_gen_ptr, gsl_type_random_number, consume,
            messager_, [&](TransportEventStreams &streams, bool) {
                sample_events(static_cast<int>(streams.size()), &streams);
                finish_sampled_events(&streams);
                for (const auto *event : *Hadron_list)
                    accumulate_event_totals(*event, totals);
            });
        print_event_totals(totals);
        return;
    }

    sample_using_dN_dxtdy_4all_particles_conventional();
    finish_sampled_events();

    computeAvgTotalEnergyMomentum();

    if (paraRdr->getVal("run_urqmd_in_memory", 0) != 0) return;

    if (use_urqmd_format_) {
        iSS_data::write_urqmd_samples(
            "fort.14", OSCAR_header_filename_, *Hadron_list);
    } else if (USE_OSCAR_FORMAT) {
        if (USE_OSCAR2013 == 1) {
            combine_samples_to_OSCAR2013();
        } else {
            combine_samples_to_OSCAR();
        }
    } else if (USE_GZIP_FORMAT) {
        combine_samples_to_gzip_file();
    } else if (USE_BINARY_FORMAT) {
        combine_samples_to_binary_file();
    }
}

//***************************************************************************
void FSSW::combine_samples_to_OSCAR() {
    Stopwatch sw;
    sw.tic();
    messager_.info(" -- Now combine sample files to OSCAR file...");

    char line_buffer[500];

    // open file for output
    ofstream oscar(OSCAR_output_filename_.c_str());
    if (!oscar)
        iSS_data::sample_output_error(
            OSCAR_output_filename_, "cannot open file");

    // write header first
    ifstream header(OSCAR_header_filename_.c_str());
    if (!header.is_open()) {
        cout << endl
             << "combine_samples_to_OSCAR error: OSCAR header file "
             << OSCAR_header_filename_.c_str() << " not found." << endl;
        exit(-1);
    }
    while (true) {
        header.getline(line_buffer, 500);
        if (!header.eof()) {
            oscar << line_buffer << '\n';
        } else {
            break;
        }
    }
    header.close();

    if (flag_store_samples_in_memory == 0) {
        // open control and sample files
        vector<ifstream *> controls(number_of_chosen_particles);
        vector<ifstream *> samples(number_of_chosen_particles);
        for (int m = 0; m < number_of_chosen_particles; m++) {
            int monval = particles[chosen_particles_sampling_table[m]].monval;
            // control files first
            std::stringstream samples_control_filename;
            samples_control_filename << path_ << "/samples_control_" << monval
                                     << ".dat";
            controls[m] = new ifstream;
            controls[m]->open(samples_control_filename.str().c_str());
            if (!controls[m]->is_open()) {
                cout << endl
                     << "combine_samples_to_OSCAR error: control file "
                     << samples_control_filename.str() << " not found." << endl;
                exit(-1);
            }
            std::stringstream samples_filename;
            samples_filename << path_ << "/samples_" << monval << ".dat";
            samples[m] = new ifstream;
            samples[m]->open(samples_filename.str().c_str());
            if (!samples[m]->is_open()) {
                cout << endl
                     << "combine_samples_to_OSCAR error: sample file "
                     << samples_filename.str() << " not found." << endl;
                exit(-1);
            }
        }

        // big loop for generating OSCAR
        if (AMOUNT_OF_OUTPUT > 7) print_progressbar(-1);
        for (long sample_idx = 1; sample_idx <= number_of_repeated_sampling;
             sample_idx++) {
            // read-in number of particles for each species
            int number_of_particles[number_of_chosen_particles];
            long total_number_of_particles = 0;
            for (int m = 0; m < number_of_chosen_particles; m++) {
                (*controls[m]) >> number_of_particles[m];
                total_number_of_particles += number_of_particles[m];
            }
            // sub-header for each event
            oscar << setw(10) << sample_idx << "  " << setw(10)
                  << total_number_of_particles << "  " << setw(8) << 0.0 << "  "
                  << setw(8) << 0.0 << '\n';

            // now copy each line from samples file to OSCAR file
            long ipart = 1;
            for (int m = 0; m < number_of_chosen_particles; m++) {
                int monval =
                    (particles[chosen_particles_sampling_table[m]].monval);
                for (long ii = 1; ii <= number_of_particles[m]; ii++) {
                    oscar << setw(10) << ipart << "  " << setw(10) << monval
                          << "  ";
                    samples[m]->getline(line_buffer, 500);
                    oscar << line_buffer << '\n';
                    ipart++;
                }
            }
            if (AMOUNT_OF_OUTPUT > 7) {
                print_progressbar(
                    static_cast<double>(
                        sample_idx / number_of_repeated_sampling));
            }
        }
    } else {
        for (unsigned int iev = 0; iev < Hadron_list->size(); iev++) {
            int total_number_of_particles = (*Hadron_list)[iev]->size();
            if (total_number_of_particles > 0) {
                // sub-header for each event
                oscar << setw(10) << iev << "  " << setw(10)
                      << total_number_of_particles << "  " << setw(8) << 0.0
                      << "  " << setw(8) << 0.0 << '\n';
                for (int ipart = 0; ipart < total_number_of_particles;
                     ipart++) {
                    oscar << setw(10) << ipart + 1 << "  " << setw(10)
                          << (*(*Hadron_list)[iev])[ipart].pid << "  ";
                    snprintf(
                        line_buffer, 500,
                        "%24.16e  %24.16e  %24.16e  %24.16e  %24.16e  %24.16e  "
                        "%24.16e  %24.16e  %24.16e",
                        (*(*Hadron_list)[iev])[ipart].px,
                        (*(*Hadron_list)[iev])[ipart].py,
                        (*(*Hadron_list)[iev])[ipart].pz,
                        (*(*Hadron_list)[iev])[ipart].E,
                        (*(*Hadron_list)[iev])[ipart].mass,
                        (*(*Hadron_list)[iev])[ipart].x,
                        (*(*Hadron_list)[iev])[ipart].y,
                        (*(*Hadron_list)[iev])[ipart].z,
                        (*(*Hadron_list)[iev])[ipart].t);
                    oscar << line_buffer << '\n';
                }
            }
        }
    }

    oscar.close();
    if (!oscar)
        iSS_data::sample_output_error(OSCAR_output_filename_, "write failed");

    sw.toc();
    cout << endl
         << " -- combine_samples_to_OSCAR samples finishes " << sw.takeTime()
         << " seconds." << endl;
}

void FSSW::combine_samples_to_OSCAR2013() {
    Stopwatch sw;
    sw.tic();
    messager_.info(" -- Now combine sample files to OSCAR 2013 file...");

    char line_buffer[500];

    // open file for output
    ofstream oscar(OSCAR_output_filename_.c_str());
    if (!oscar)
        iSS_data::sample_output_error(
            OSCAR_output_filename_, "cannot open file");

    // write header first
    oscar << "#!OSCAR2013 particle_lists t x y z mass p0 px py pz pdg ID charge"
          << '\n';
    oscar << "# Units: fm fm fm fm GeV GeV GeV GeV GeV none none e" << '\n';

    const particle_info *particle_info_local = &particles[0];
    for (unsigned int iev = 0; iev < Hadron_list->size(); iev++) {
        const auto &event = *(*Hadron_list)[iev];
        const int total_number_of_particles = event.size();
        oscar << "# event " << iev + 1 << " out " << total_number_of_particles
              << '\n';
        for (int ipart = 0; ipart < total_number_of_particles; ipart++) {
            const auto &particle = event[ipart];
            if (particle_info_local->monval != particle.pid) {
                for (const auto &info : particles) {
                    if (info.monval == particle.pid) {
                        particle_info_local = &info;
                        break;
                    }
                }
            }
            snprintf(
                line_buffer, sizeof(line_buffer),
                "%24.16e  %24.16e  %24.16e  %24.16e  %24.16e  %24.16e  %24.16e "
                " %24.16e  %24.16e  %d  %d  %d",
                particle.t, particle.x, particle.y, particle.z, particle.mass,
                particle.E, particle.px, particle.py, particle.pz, particle.pid,
                ipart + 1, particle_info_local->charge);
            oscar << line_buffer << '\n';
        }
        oscar << "# event " << iev + 1 << " end 0 impact 0.000" << '\n';
    }

    oscar.close();
    if (!oscar)
        iSS_data::sample_output_error(OSCAR_output_filename_, "write failed");

    sw.toc();
    cout << endl
         << " -- combine_samples_to_OSCAR2013 samples finishes "
         << sw.takeTime() << " seconds." << endl;
}

void FSSW::combine_samples_to_gzip_file() {
    Stopwatch sw;
    sw.tic();
    messager_.info(" -- Now combine sample files to a gzip file...");

    iSS_data::write_gzip_samples("particle_samples.gz", *Hadron_list);

    sw.toc();
    cout << endl
         << " -- combine_samples_to_gzip_file finishes " << sw.takeTime()
         << " seconds." << endl;
}

void FSSW::combine_samples_to_binary_file() {
    Stopwatch sw;
    sw.tic();
    messager_.info(" -- Now combine sample files to a binary file...");

    iSS_data::write_binary_samples("particle_samples.bin", *Hadron_list);

    sw.toc();
    cout << endl
         << " -- combine_samples_to_binary_file finishes " << sw.takeTime()
         << " seconds." << endl;
}

//***************************************************************************
void FSSW::calculate_dN_dxtdy_for_one_particle_species(
    const int real_particle_idx) {
    /*
       The p_integral_table is a table stores results for the integral
         int( p^2 / ( exp(sqrt(p^2+m^2)-mu) + 1), p=0..inf)
       and m_integral_table is a table stores results for the integral
         int( p^2 / ( exp(sqrt(p^2+m^2)-mu) - 1), p=0..inf)
       for different m and mu values.
       The m values changes with row indices and it starts with
       integral_table_m0 with step integral_table_dm.
       The m-mu values changes with column indices and it starts with
       integral_table_m_minus_mu0 with step integral_table_dm_minus_mu.
       Note that here m and mu represent in fact m/T and mu/T so they are
       unitless.
    */
    Stopwatch sw;
    sw.tic();

    // now loop over all freeze-out cells and particles
    const double unit_factor =
        1.0 / pow(hbarC, 3);  // unit: convert to unitless
    const bool use_bulk_quadrature =
        (bulk_deltaf_kind_ == 0
         || (bulk_deltaf_kind_ >= 2 && bulk_deltaf_kind_ <= 4));

    const particle_info *particle = &particles[real_particle_idx];

    const int degen = particle->gspin;
    const int baryon = particle->baryon;
    const int strange = particle->strange;
    const int charge = particle->charge;
    const double mass = particle->mass;
    const double prefactor = degen / (2. * M_PI * M_PI);

// The cells are independent. calculate_dN_analytic depends only on
// (T, mu), which neighbouring cells often share (exactly, at constant
// energy density and mu_B = 0), so each thread keeps its last result.
#pragma omp parallel
    {
        double cached_T = std::nan("");
        double cached_mu = std::nan("");
        std::array<double, 6> cached_results = {{0.}};
#pragma omp for schedule(static)
        for (long l = 0; l < FO_length; l++) {
            // The common path reads only the compact copy of the cell.
            // Diffusion, PCE and the bulk quadrature read the full cell.
            const YieldCell &cell = yieldCells_[l];
            const FO_surf_LRF *surf = &FOsurf_ptr[l];
            const double temp = cell.Tdec;
            const double *visCoefficients = cell.coefficients.data();

            double dsigma_dot_u = cell.dsigma0;

            // bulk delta f contribution
            const double bulkPi = INCLUDE_BULK_DELTAF
                                      ? bulk_pressure_for_deltaf(cell.bulkPi)
                                      : 0.;

            // diffusion delta f
            double dsigma_dot_q = 0.0;
            double deltaf_qmu_coeff = 1.0;
            double prefactor_qmu = 0.0;
            if (INCLUDE_DIFFUSION_DELTAF) {
                deltaf_qmu_coeff = cellFactors_[l].diffusionCoefficient;
                dsigma_dot_q =
                    (surf->qmuLRF_x * surf->da_mu_LRF[1]
                     + surf->qmuLRF_y * surf->da_mu_LRF[2]
                     + surf->qmuLRF_z * surf->da_mu_LRF[3]);

                double rho_B = surf->Bn;
                double Edec = surf->Edec;
                double Pdec = surf->Pdec;
                prefactor_qmu = rho_B / (Edec + Pdec);  // 1/GeV
            }

            double mu =
                baryon * cell.muB + strange * cell.muS + charge * cell.muQ;
            if (flag_PCE_ == 1) {
                double mu_PCE = surf->particle_mu_PCE[real_particle_idx];
                mu += mu_PCE;
            }

            // calculate dN / (dxt dy)
            if (!(temp == cached_T && mu == cached_mu)) {
                calculate_dN_analytic(
                    particle, mu, temp, cell.beta, cached_results);
                cached_T = temp;
                cached_mu = mu;
            }
            const std::array<double, 6> &results_ptr = cached_results;

            double N_eq =
                unit_factor * prefactor * dsigma_dot_u * results_ptr[0];

            double deltaN_bulk = 0.0;
            if (INCLUDE_BULK_DELTAF) {
                if (use_bulk_quadrature) {
                    deltaN_bulk =
                        (unit_factor * prefactor * dsigma_dot_u
                         * integrate_bulk_deltaf(
                             *particle, mu, temp, bulkPi,
                             cellFactors_[l].visCoefficients));
                } else if (bulk_deltaf_kind_ == 1) {
                    deltaN_bulk =
                        (unit_factor * prefactor * dsigma_dot_u
                         * (-bulkPi * visCoefficients[0])
                         * (-visCoefficients[1] * results_ptr[1]
                            + results_ptr[2]));
                } else if (bulk_deltaf_kind_ == 11) {
                    deltaN_bulk =
                        (unit_factor * prefactor * dsigma_dot_u * bulkPi
                         * (results_ptr[1] * mass * mass * visCoefficients[0]
                            + results_ptr[2] * baryon * visCoefficients[1]
                            + results_ptr[3] * visCoefficients[2]));
                } else if (bulk_deltaf_kind_ == 21) {
                    // WSU Chapman-Enskog for NEoS BQS
                    deltaN_bulk =
                        (unit_factor * prefactor * dsigma_dot_u
                         * (-bulkPi * visCoefficients[0])
                         * (-visCoefficients[1] * results_ptr[1]
                            + results_ptr[2]));
                } else if (bulk_deltaf_kind_ == 20) {
                    // WSU 22-mom for NEoS BQS
                    deltaN_bulk =
                        (unit_factor * prefactor * dsigma_dot_u * bulkPi
                         * (results_ptr[1] * mass * mass * visCoefficients[2]
                            + results_ptr[2]
                                  * (baryon * visCoefficients[3]
                                     + strange * visCoefficients[4]
                                     + charge * visCoefficients[5])
                            + results_ptr[3]
                                  * (visCoefficients[1] - visCoefficients[2])));
                }
            }

            double deltaN_qmu = 0.0;
            if (INCLUDE_DIFFUSION_DELTAF) {
                deltaN_qmu =
                    (unit_factor * prefactor * dsigma_dot_q / deltaf_qmu_coeff
                     * (-prefactor_qmu * results_ptr[4]
                        - baryon * results_ptr[5]));
            }

            const double total_N = N_eq + deltaN_bulk + deltaN_qmu;

            dN_dxtdy_for_one_particle_species[l] = std::max(0., total_N);
        }
    }  // omp parallel

    sw.toc();
    if (AMOUNT_OF_OUTPUT > 2) {
        cout << endl
             << " -- calculate_dN_dxtdy_for_one_particle_species finished in "
             << sw.takeTime() << " seconds." << endl;
    }
}

//***************************************************************************
void FSSW::calculate_dN_analytic(
    const particle_info *particle, double mu, double Temperature, double beta,
    std::array<double, 6> &results) {
    /* calculate particle yield using analytic formula as a series sum of Bessel
       functions. The particle yield emitted from a given fluid cell is
       \dsigma_mu u^\mu times the return value from this function
    */
    double N_eq = 0.0;               // equilibrium contribution
    double deltaN_bulk_term1 = 0.0;  // contribution from bulk delta f
    double deltaN_bulk_term2 = 0.0;  // contribution from bulk delta f
    double deltaN_bulk_term3 = 0.0;  // contribution from bulk delta f
    double deltaN_qmu_term1 = 0.0;   // contribution from baryon diffusion
    double deltaN_qmu_term2 = 0.0;   // contribution from baryon diffusion

    const int sign = particle->sign;
    const double mass = particle->mass;

    const bool bulk_ce = INCLUDE_BULK_DELTAF
                         && (bulk_deltaf_kind_ == 1 || bulk_deltaf_kind_ == 21);
    const bool bulk_moment =
        INCLUDE_BULK_DELTAF
        && (bulk_deltaf_kind_ == 11 || bulk_deltaf_kind_ == 20);
    const int min_bessel_order = bulk_ce || bulk_moment ? 1 : 2;
    const int max_bessel_order = bulk_moment ? 3 : 2;
    const double mbeta = mass * beta;
    std::array<double, sf_expint_truncate_order - 1> expint;
    // Each term is theta_n lambda^n K(n m/T) = weight_n K(x) e^x, with
    // weight_n = (-sign)^(n-1) e^{n (mu - m)/T} and the Bessel functions
    // scaled by e^x: lambda^n alone overflows at low T and large mu.
    // sign = 0 (no quantum statistics) keeps the Boltzmann term.
    const int truncate_order =
        (sign == 0 || (sign == 1 && std::abs(mu) > mass))
            ? 1
            : iSS_data::QUANTUM_SERIES_TERMS;
    const double ratio = exp(beta * (mu - mass));  // e^{(mu - m)/T}
    double weight = ratio;
    double theta = 1.;
    // compute the sum in the series
    for (int n = 1; n <= truncate_order; n++) {
        const double arg = n * mbeta;  // argument inside bessel functions
        const double one_over_n = 1. / n;

        std::array<double, 3> bessel;
        interpolate_bessel_scaled(
            arg, min_bessel_order, max_bessel_order, bessel);
        const double K_2 = bessel[1];
        const double term = theta * weight;

        N_eq += term * one_over_n * K_2;
        if (std::isnan(N_eq)) {
            cout << "N_eq is nan"
                 << ", theta = " << theta << ", n = " << n
                 << ", T = " << Temperature << "GeV, mu = " << mu << " GeV"
                 << ", exp(n*(mu-m)/T) = " << weight
                 << ", n*m/T = " << arg << ", K_2 e^x = " << K_2 << endl;
            exit(1);
        }

        if (bulk_ce) {
            const double K_1 = bessel[0];
            deltaN_bulk_term1 += term * (mbeta * K_1 + 3 * K_2 * one_over_n);
            deltaN_bulk_term2 += term * K_1;
        } else if (bulk_moment) {
            const double K_1 = bessel[0];
            const double K_3 = bessel[2];
            deltaN_bulk_term1 += term * K_2;
            deltaN_bulk_term2 += term * (mbeta * K_1 + 3 * K_2 * one_over_n);
            deltaN_bulk_term3 += term * (mbeta * K_2 + 3 * K_3 * one_over_n);
        }

        if (INCLUDE_DIFFUSION_DELTAF) {
            deltaN_qmu_term1 += term * one_over_n * K_2;

            fill_expint_scaled(arg, expint.data());
            static const auto factors = [] {
                std::array<double, sf_expint_truncate_order - 1> weights;
                weights[0] = 3. / 8.;
                double double_factorial = 1.;
                double factorial = 2.;
                double power_of_two = 4.;
                for (int k = 3; k <= sf_expint_truncate_order; ++k) {
                    double_factorial *= 2 * k - 5;
                    factorial *= k;
                    power_of_two *= 2.;
                    weights[k - 2] =
                        3. * double_factorial / power_of_two / factorial;
                }
                return weights;
            }();
            // I_1_n e^{arg}
            const double leading =
                1. / arg * (2. / (arg * arg) + 2. / arg - 1. / 2.);
            double I_1_n = leading + factors[0] * expint[0];
            for (int k = 3; k <= sf_expint_truncate_order; ++k) {
                I_1_n += factors[k - 2] * expint[k - 2];
            }
            I_1_n = -(mbeta * mbeta * mbeta) * I_1_n;
            deltaN_qmu_term2 += n * term * I_1_n;
        }
        // the next term is at most ratio times this one
        weight *= ratio;
        theta *= -sign;
        if (weight < 1e-16 * ratio) break;
    }

    // equilibrium contribution
    double prefactor_Neq = mass * mass * Temperature;
    N_eq = prefactor_Neq * N_eq;

    // contribution from bulk viscosity
    if (INCLUDE_BULK_DELTAF) {
        if (bulk_deltaf_kind_ == 1 || bulk_deltaf_kind_ == 21) {
            // Chapman-Enskog
            deltaN_bulk_term1 = mass * mass * Temperature * deltaN_bulk_term1;
            deltaN_bulk_term2 =
                mass * mass * mass * (1. / 3.) * deltaN_bulk_term2;
            deltaN_bulk_term3 = 0.0;
        } else if (bulk_deltaf_kind_ == 11 || bulk_deltaf_kind_ == 20) {
            // 14-moment/22-moment
            deltaN_bulk_term1 = mass * mass * Temperature * deltaN_bulk_term1;
            deltaN_bulk_term2 =
                mass * mass * Temperature * Temperature * deltaN_bulk_term2;
            deltaN_bulk_term3 =
                (mass * mass * mass * Temperature * Temperature
                 * deltaN_bulk_term3);
        }
    } else {
        deltaN_bulk_term1 = 0.0;
        deltaN_bulk_term2 = 0.0;
        deltaN_bulk_term3 = 0.0;
    }

    // contribution from baryon diffusion
    if (INCLUDE_DIFFUSION_DELTAF) {
        deltaN_qmu_term1 = mass * mass / (beta * beta) * deltaN_qmu_term1;
        deltaN_qmu_term2 = 1. / (3. * beta * beta * beta) * deltaN_qmu_term2;
    }

    // final results
    results[0] = N_eq;
    results[1] = deltaN_bulk_term1;
    results[2] = deltaN_bulk_term2;
    results[3] = deltaN_bulk_term3;
    results[4] = deltaN_qmu_term1;
    results[5] = deltaN_qmu_term2;
}

int FSSW::compute_number_of_sampling_needed(double number_of_particles_needed) {
    double dNdy_thermal_pion = 0.;
    const int pion_idx = getParticleInfo(211);  // thermal pion^+
    if (pion_idx >= 0) {
        calculate_dN_dxtdy_for_one_particle_species(pion_idx);
        for (long l = 0; l < FO_length; l++) {
            dNdy_thermal_pion += dN_dxtdy_for_one_particle_species[l];
        }
    }
    if (!std::isfinite(dNdy_thermal_pion) || dNdy_thermal_pion <= 0.) {
        messager_.warning(
            "Cannot estimate oversampling from the thermal pion yield. "
            "Generating one event.");
        return 1;
    }
    if (number_of_particles_needed <= 0.) return 1;

    double nev_needed = number_of_particles_needed / (6. * dNdy_thermal_pion);
    if (hydro_mode == 2) {
        nev_needed *= 10.;
    }
    const double bounded_events = std::max(
        1., std::min(static_cast<double>(maximumSamplingEvents_), nev_needed));
    return static_cast<int>(bounded_events);
}

//***************************************************************************
int FSSW::sampling_event_count() {
    if (paraRdr->getVal("sample_upto_desired_particle_number") == 1) {
        return compute_number_of_sampling_needed(
            paraRdr->getVal("number_of_particles_needed"));
    }
    return number_of_repeated_sampling;
}

void FSSW::sample_using_dN_dxtdy_4all_particles_conventional() {
    number_of_repeated_sampling = sampling_event_count();
    sample_events(number_of_repeated_sampling);
}

void FSSW::sample_events(int event_count, TransportEventStreams *streams) {
    /*
     Sample using the already calculated dN_dxtdy_4all array.
     Different model can be used in the sampling.
    */
    Stopwatch sw_total;
    sw_total.tic();
    const bool verbose = !streams || AMOUNT_OF_OUTPUT > 7;
    if (verbose) {
        messager_.info(
            " Function sample_using_dN_dxtdy_4all_particles started...");
    }

    // control variables
    int sampling_model = paraRdr->getVal("dN_dy_sampling_model");
    double sampling_para1 = paraRdr->getVal("dN_dy_sampling_para1");

    if (sampling_model > 100) {
        cout << "FSSW::"
             << "sample_using_dN_dxtdy_4all_particles error: sampling model "
             << sampling_model << " is not supported." << endl;
        exit(-1);
    }

    if (flag_store_samples_in_memory == 1 && !streams) {
        for (int isample = 0; isample < event_count; isample++) {
            Hadron_list->push_back(new vector<iSS_Hadron>);
        }
    }

    // Each event samples from its own stream, keyed by two draws from the
    // main generator. A fixed randomSeed gives the same events for any
    // number of threads, and repeated calls continue the main stream.
    std::vector<std::unique_ptr<RandomUtil::Random>> event_ran;
    if (!streams) {
        const auto stream_key_hi = ran_gen_ptr->rand_uint32();
        const auto stream_key_lo = ran_gen_ptr->rand_uint32();
        event_ran.reserve(event_count);
        for (int iev = 0; iev < event_count; iev++) {
            event_ran.emplace_back(
                new RandomUtil::Random(stream_key_hi, stream_key_lo, iev));
        }
    }
    std::vector<long> number_to_sample(event_count, 0);

    // The momentum samplers cache the last (m - mu)/T, so each thread
    // needs its own.
    const auto number_of_threads = static_cast<std::size_t>(
        std::max(1, std::min(event_count, omp_get_max_threads())));
    while (momentum_samplers_.size() < number_of_threads) {
        momentum_samplers_.emplace_back(new MomentumSamplerShell(ran_gen_ptr));
    }

    // use "conventional" sampling
    // reusable variables
    // dN_dxtdy for 1 particle
    // vector<double> dN_dxtdy_single_particle(FO_length, 0);
    if (verbose) {
        messager_ << "Sampling using dN/dy with "
                  << "sample_using_dN_dxtdy_4all_particles function.";
        messager_.flush("info");
        messager_ << "number of repeated sampling = " << event_count;
        messager_.flush("info");
    }
    for (int n = 0; n < number_of_chosen_particles; n++) {
        int real_particle_idx = chosen_particles_sampling_table[n];
        const particle_info *particle = &particles[real_particle_idx];
        const double mass = particle->mass;
        const int sign = particle->sign;
        const int baryon = particle->baryon;
        const int strange = particle->strange;
        const int charge = particle->charge;
        const int conjugate_idx =
            (flag_PCE_ == 1 && local_charge_conservation == 1 && charge > 0)
                ? getParticleInfo(-particle->monval)
                : -1;
        if (verbose) {
            messager_ << "Index: " << n << ", Name: " << particle->name
                      << ", Monte-carlo index: " << particle->monval;
            messager_.flush("info");
        }
        if (local_charge_conservation == 1 && particle->charge < 0) {
            if (verbose) {
                cout << "local charge conservation is turn on~ "
                     << "Skip the negative charge particles." << endl;
            }
            continue;
        }

        calculate_dN_dxtdy_for_one_particle_species(real_particle_idx);

        // prepare the inverse CDF
        RandomVariable1DArray rand1D(
            &dN_dxtdy_for_one_particle_species, ran_gen_ptr, 0);

        // first get total number of particles
        double dN_dy = rand1D.return_sum();

        // get y range for sampling
        const double y_LB = paraRdr->getVal("y_LB");
        const double y_RB = paraRdr->getVal("y_RB");
        double dN;
        if (hydro_mode != 2) {
            dN = (y_RB - y_LB) * dN_dy;
        } else {
            // for (3+1)-d case, dN_dy is total N (summing over all etas)
            dN = dN_dy;
        }
        if (verbose) {
            messager_ << " -- Sampling using dN_dy=" << dN_dy << ", "
                      << "dN=" << dN << "...";
            messager_.flush("info");
        }

        Stopwatch sw;
        sw.tic();

        if (AMOUNT_OF_OUTPUT > 7) {
            print_progressbar(-1);
        }

        // The counts come from the serial generators, in event order.
        for (int iev = 0; iev < event_count; iev++) {
            number_to_sample[iev] = determine_number_to_sample(
                dN, sampling_model, sampling_para1,
                streams ? (*streams)[iev].momentum : *ran_gen_ptr,
                streams ? (*streams)[iev].multiplicity.get() : gsl_random_r);
        }

// Events are independent: each one only writes its own hadron list
// and draws from its own stream, so the samples do not depend on
// the number of threads.
#pragma omp parallel if (number_of_threads > 1) num_threads(number_of_threads)
        {
            MomentumSamplerShell &sampler =
                *momentum_samplers_[omp_get_thread_num()];
#pragma omp for schedule(dynamic)
            for (int iev = 0; iev < event_count; iev++) {
                RandomUtil::Random &ran =
                    streams ? (*streams)[iev].momentum : *event_ran[iev];
                const long repeated_sampling_idx = iev + 1;
                long sample_idx = 1;
                while (sample_idx <= number_to_sample[iev]) {
                    // first, sample eta and freeze-out cell index
                    long FO_idx = rand1D.rand(ran);
                    const FO_surf_LRF *surf = &FOsurf_ptr[FO_idx];

                    const auto &factors = cellFactors_[FO_idx];
                    const auto &visCoefficients = factors.visCoefficients;
                    const double deltaf_qmu_coeff =
                        factors.diffusionCoefficient;

                    // next sample pt and phi
                    double pT, phi, y_minus_eta_s;
                    const double mu_PCE =
                        flag_PCE_ == 1
                            ? surf->particle_mu_PCE[real_particle_idx]
                            : 0.;
                    int status = sample_momemtum_from_a_fluid_cell(
                        sampler, ran, mass, sign, baryon, strange, charge, surf,
                        visCoefficients, deltaf_qmu_coeff, pT, phi,
                        y_minus_eta_s, mu_PCE);

                    if (status == 0) {
                        continue;
                    } else {
                        sample_idx++;
                    }

                    double eta_s = surf->eta;
                    if (hydro_mode != 2) {
                        double rap = y_LB + (y_RB - y_LB) * ran.rand_uniform();
                        eta_s = rap - y_minus_eta_s;
                    }

                    add_one_sampled_particle(
                        repeated_sampling_idx, surf, particle->monval, mass, pT,
                        phi, y_minus_eta_s, eta_s);

                    if (local_charge_conservation == 1
                        && particle->charge > 0) {
                        // sample a negative particle from the same fluid cell
                        double pT2, phi2, y_minus_eta_s2;
                        const double conjugate_mu_PCE =
                            conjugate_idx >= 0
                                ? surf->particle_mu_PCE[conjugate_idx]
                                : 0.;
                        int status2 = 0;
                        do {
                            status2 = sample_momemtum_from_a_fluid_cell(
                                sampler, ran, mass, sign, -baryon, -strange,
                                -charge, surf, visCoefficients,
                                deltaf_qmu_coeff, pT2, phi2, y_minus_eta_s2,
                                conjugate_mu_PCE);
                        } while (status2 == 0);
                        add_one_sampled_particle(
                            repeated_sampling_idx, surf, -particle->monval,
                            mass, pT2, phi2, y_minus_eta_s2, eta_s);
                    }
                }
            }
        }  // omp parallel
        if (AMOUNT_OF_OUTPUT > 7) print_progressbar(1);

        sw.toc();
        if (verbose && AMOUNT_OF_OUTPUT > 2) {
            cout << endl
                 << "Sampling finished in " << sw.takeTime() << " seconds."
                 << endl;
        }

    }  // n; particle loop

    sw_total.toc();
    if (verbose) {
        cout << endl
             << "sample_using_dN_dxtdy_4all_particles finished in "
             << sw_total.takeTime() << " seconds." << endl;
    }
}

void FSSW::getbulkvisCoefficients(
    const double Tdec, std::vector<double> &bulkvisCoefficients) {
    bulkvisCoefficients.resize(3, 0.);
    const double Tdec_fm = Tdec / hbarC;  // [1/fm]
    double Tdec_fm_power[11];  // cache the polynomial power of Tdec_fm
    Tdec_fm_power[1] = Tdec_fm;
    for (int ipower = 2; ipower < 11; ipower++) {
        Tdec_fm_power[ipower] = Tdec_fm_power[ipower - 1] * Tdec_fm;
    }
    if (bulk_deltaf_kind_ == 0) {
        // 14 moment expansion
        // load from file

        // B0 [fm^3/GeV^3]
        bulkvisCoefficients[0] =
            (bulkdf_coeff_->interp(1, 2, Tdec_fm, 5) / pow(hbarC, 3));

        // D0 [fm^3/GeV^2]
        bulkvisCoefficients[1] =
            (bulkdf_coeff_->interp(1, 3, Tdec_fm, 5) / pow(hbarC, 2));

        // E0 [fm^3/GeV^3]
        bulkvisCoefficients[2] =
            (bulkdf_coeff_->interp(1, 4, Tdec_fm, 5) / pow(hbarC, 3));

        // parameterization for mu = 0
        // B0[fm^3/GeV^3]
        // bulkvisCoefficients[0] = (
        //              exp(-15.04512474*Tdec_fm + 11.76194266)/pow(hbarC, 3));
        // D0 [fm^3/GeV^2]
        // bulkvisCoefficients[1] = (
        //              exp( -12.45699277*Tdec_fm + 11.4949293)/hbarC/hbarC);
        // E0 [fm^3/GeV^3]
        // bulkvisCoefficients[2] = (
        //            -exp(-14.45087586*Tdec_fm + 11.62716548)/pow(hbarC, 3));
    } else if (bulk_deltaf_kind_ == 1) {  // relaxation type
        // parameterization from JF
        // A Polynomial fit to each coefficient -- X is the temperature in fm^-1
        // Both fits are reliable between T=100 -- 180 MeV,
        // do not trust it beyond
        bulkvisCoefficients[0] =
            (642096.624265727 - 8163329.49562861 * Tdec_fm_power[1]
             + 47162768.4292073 * Tdec_fm_power[2]
             - 162590040.002683 * Tdec_fm_power[3]
             + 369637951.096896 * Tdec_fm_power[4]
             - 578181331.809836 * Tdec_fm_power[5]
             + 629434830.225675 * Tdec_fm_power[6]
             - 470493661.096657 * Tdec_fm_power[7]
             + 230936465.421 * Tdec_fm_power[8]
             - 67175218.4629078 * Tdec_fm_power[9]
             + 8789472.32652964 * Tdec_fm_power[10]);

        bulkvisCoefficients[1] =
            (1.18171174036192 - 17.6740645873717 * Tdec_fm_power[1]
             + 136.298469057177 * Tdec_fm_power[2]
             - 635.999435106846 * Tdec_fm_power[3]
             + 1918.77100633321 * Tdec_fm_power[4]
             - 3836.32258307711 * Tdec_fm_power[5]
             + 5136.35746882372 * Tdec_fm_power[6]
             - 4566.22991441914 * Tdec_fm_power[7]
             + 2593.45375240886 * Tdec_fm_power[8]
             - 853.908199724349 * Tdec_fm_power[9]
             + 124.260460450113 * Tdec_fm_power[10]);
    } else if (bulk_deltaf_kind_ == 2) {
        // A Polynomial fit to each coefficient -- X is the temperature in fm^-1
        // Both fits are reliable between T=100 -- 180 MeV
        // do not trust it beyond
        bulkvisCoefficients[0] =
            (21091365.1182649 - 290482229.281782 * Tdec_fm_power[1]
             + 1800423055.01882 * Tdec_fm_power[2]
             - 6608608560.99887 * Tdec_fm_power[3]
             + 15900800422.7138 * Tdec_fm_power[4]
             - 26194517161.8205 * Tdec_fm_power[5]
             + 29912485360.2916 * Tdec_fm_power[6]
             - 23375101221.2855 * Tdec_fm_power[7]
             + 11960898238.0134 * Tdec_fm_power[8]
             - 3618358144.18576 * Tdec_fm_power[9]
             + 491369134.205902 * Tdec_fm_power[10]);

        bulkvisCoefficients[1] =
            (4007863.29316896 - 55199395.3534188 * Tdec_fm_power[1]
             + 342115196.396492 * Tdec_fm_power[2]
             - 1255681487.77798 * Tdec_fm_power[3]
             + 3021026280.08401 * Tdec_fm_power[4]
             - 4976331606.85766 * Tdec_fm_power[5]
             + 5682163732.74188 * Tdec_fm_power[6]
             - 4439937810.57449 * Tdec_fm_power[7]
             + 2271692965.05568 * Tdec_fm_power[8]
             - 687164038.128814 * Tdec_fm_power[9]
             + 93308348.3137008 * Tdec_fm_power[10]);
    } else if (bulk_deltaf_kind_ == 3) {
        bulkvisCoefficients[0] =
            (160421664.93603 - 2212807124.97991 * Tdec_fm_power[1]
             + 13707913981.1425 * Tdec_fm_power[2]
             - 50204536518.1767 * Tdec_fm_power[3]
             + 120354649094.362 * Tdec_fm_power[4]
             - 197298426823.223 * Tdec_fm_power[5]
             + 223953760788.288 * Tdec_fm_power[6]
             - 173790947240.829 * Tdec_fm_power[7]
             + 88231322888.0423 * Tdec_fm_power[8]
             - 26461154892.6963 * Tdec_fm_power[9]
             + 3559805050.19592 * Tdec_fm_power[10]);
        bulkvisCoefficients[1] =
            (33369186.2536556 - 460293490.420478 * Tdec_fm_power[1]
             + 2851449676.09981 * Tdec_fm_power[2]
             - 10443297927.601 * Tdec_fm_power[3]
             + 25035517099.7809 * Tdec_fm_power[4]
             - 41040777943.4963 * Tdec_fm_power[5]
             + 46585225878.8723 * Tdec_fm_power[6]
             - 36150531001.3718 * Tdec_fm_power[7]
             + 18353035766.9323 * Tdec_fm_power[8]
             - 5504165325.05431 * Tdec_fm_power[9]
             + 740468257.784873 * Tdec_fm_power[10]);
    } else if (bulk_deltaf_kind_ == 4) {
        bulkvisCoefficients[0] =
            (1167272041.90731 - 16378866444.6842 * Tdec_fm_power[1]
             + 103037615761.617 * Tdec_fm_power[2]
             - 382670727905.111 * Tdec_fm_power[3]
             + 929111866739.436 * Tdec_fm_power[4]
             - 1540948583116.54 * Tdec_fm_power[5]
             + 1767975890298.1 * Tdec_fm_power[6]
             - 1385606389545 * Tdec_fm_power[7]
             + 709922576963.213 * Tdec_fm_power[8]
             - 214726945096.326 * Tdec_fm_power[9]
             + 29116298091.9219 * Tdec_fm_power[10]);
        bulkvisCoefficients[1] =
            (5103633637.7213 - 71612903872.8163 * Tdec_fm_power[1]
             + 450509014334.964 * Tdec_fm_power[2]
             - 1673143669281.46 * Tdec_fm_power[3]
             + 4062340452589.89 * Tdec_fm_power[4]
             - 6737468792456.4 * Tdec_fm_power[5]
             + 7730102407679.65 * Tdec_fm_power[6]
             - 6058276038129.83 * Tdec_fm_power[7]
             + 3103990764357.81 * Tdec_fm_power[8]
             - 938850005883.612 * Tdec_fm_power[9]
             + 127305171097.249 * Tdec_fm_power[10]);
    }
    return;
}

void FSSW::load_bulk_deltaf_14mom_table(string filepath) {
    std::string folder_name = "/urqmd";
    if (afterburner_type_ == AfterburnerType::SMASH) {
        folder_name = "/smash_box";
    }
    std::stringstream file_c0;
    file_c0 << filepath << folder_name << "/c0.dat";
    ifstream c0_table(file_c0.str().c_str());
    if (!c0_table) {
        messager_ << "Can not found file: " << file_c0.str();
        messager_.flush("error");
        exit(1);
    }
    std::stringstream file_c1;
    file_c1 << filepath << folder_name << "/c1.dat";
    ifstream c1_table(file_c1.str().c_str());
    if (!c1_table) {
        messager_ << "Can not found file: " << file_c1.str();
        messager_.flush("error");
        exit(1);
    }
    std::stringstream file_c2;
    file_c2 << filepath << folder_name << "/c2.dat";
    ifstream c2_table(file_c2.str().c_str());
    if (!c2_table) {
        messager_ << "Can not found file: " << file_c2.str();
        messager_.flush("error");
        exit(1);
    }

    // get table size
    c0_table >> deltaf_bulk_coeff_14mom_table_length_T_
        >> deltaf_bulk_coeff_14mom_table_length_mu_;

    string dummy;
    // read header
    std::getline(c0_table, dummy);

    for (int i = 0; i < 3; i++) {
        std::getline(c1_table, dummy);
        std::getline(c2_table, dummy);
    }

    // allocate 2D tables
    deltaf_bulk_coeff_14mom_c0_tb_ =
        (new double *[deltaf_bulk_coeff_14mom_table_length_T_]);
    deltaf_bulk_coeff_14mom_c1_tb_ =
        (new double *[deltaf_bulk_coeff_14mom_table_length_T_]);
    deltaf_bulk_coeff_14mom_c2_tb_ =
        (new double *[deltaf_bulk_coeff_14mom_table_length_T_]);
    for (int i = 0; i < deltaf_bulk_coeff_14mom_table_length_T_; i++) {
        deltaf_bulk_coeff_14mom_c0_tb_[i] =
            (new double[deltaf_bulk_coeff_14mom_table_length_mu_]);
        deltaf_bulk_coeff_14mom_c1_tb_[i] =
            (new double[deltaf_bulk_coeff_14mom_table_length_mu_]);
        deltaf_bulk_coeff_14mom_c2_tb_[i] =
            (new double[deltaf_bulk_coeff_14mom_table_length_mu_]);
    }

    // load 2D table
    double temp1, temp2;
    for (int j = 0; j < deltaf_bulk_coeff_14mom_table_length_mu_; j++) {
        for (int i = 0; i < deltaf_bulk_coeff_14mom_table_length_T_; i++) {
            c0_table >> temp1 >> temp2 >> deltaf_bulk_coeff_14mom_c0_tb_[i][j];
            c1_table >> temp1 >> temp2 >> deltaf_bulk_coeff_14mom_c1_tb_[i][j];
            c2_table >> temp1 >> temp2 >> deltaf_bulk_coeff_14mom_c2_tb_[i][j];
            if (j == 0) {
                if (i == 0) {
                    deltaf_bulk_coeff_14mom_table_T0_ = temp1;
                    deltaf_bulk_coeff_14mom_table_mu0_ = temp2;
                } else if (i == 1) {
                    deltaf_bulk_coeff_14mom_table_dT_ =
                        (temp1 - deltaf_bulk_coeff_14mom_table_T0_);
                }
            } else if (j == 1) {
                if (i == 0) {
                    deltaf_bulk_coeff_14mom_table_dmu_ =
                        (temp2 - deltaf_bulk_coeff_14mom_table_mu0_);
                }
            }
        }
    }
    c0_table.close();
    c1_table.close();
    c2_table.close();
}

//! The NEoS-BQS delta f coefficient tables are made with the hadron list
//! of the afterburner; PDG decays use the UrQMD tables.
std::string FSSW::NEoSBQSDeltafFolder() const {
    if (afterburner_type_ == AfterburnerType::SMASH) {
        return "/smash";
    } else if (afterburner_type_ == AfterburnerType::JAM) {
        return "/jam";
    }
    return "/urqmd";
}

void FSSW::load_CE_deltaf_NEOSBQS_table(string filepath) {
    const std::string folder_name = NEoSBQSDeltafFolder();
    std::stringstream filename;
    filename << filepath << folder_name << "/NEoSBQS_CE_deltafCoeff.dat";
    ifstream NEoS_table(filename.str().c_str());
    if (!NEoS_table) {
        messager_ << "Can not found file: " << filename.str();
        messager_.flush("error");
        exit(1);
    }

    // define table size
    deltaf_coeff_NEOSBQS_table_length_e_ = 200;
    deltaf_coeff_NEOSBQS_table_length_nB_ = 200;

    string dummy;
    // read header
    std::getline(NEoS_table, dummy);

    // load 2D table
    for (int i = 0; i < deltaf_coeff_NEOSBQS_table_length_e_; i++) {
        for (int j = 0; j < deltaf_coeff_NEOSBQS_table_length_nB_; j++) {
            std::vector<double> temp(5, 0);
            for (int k = 0; k < 5; k++) {
                NEoS_table >> temp[k];
            }
            deltaf_coeff_CE_NEOSBQS_tb_.push_back(temp);
        }
    }
    deltaf_coeff_NEOSBQS_table_de_ =
        (deltaf_coeff_CE_NEOSBQS_tb_[200][0]
         - deltaf_coeff_CE_NEOSBQS_tb_[0][0]);
    NEoS_table.close();
}

void FSSW::load_22mom_deltaf_NEOSBQS_table(string filepath) {
    const std::string folder_name = NEoSBQSDeltafFolder();
    std::stringstream filename;
    filename << filepath << folder_name << "/NEoSBQS_22mom_deltafCoeff.dat";
    ifstream NEoS_table(filename.str().c_str());
    if (!NEoS_table) {
        messager_ << "Can not found file: " << filename.str();
        messager_.flush("error");
        exit(1);
    }

    // define table size
    deltaf_coeff_NEOSBQS_table_length_e_ = 200;
    deltaf_coeff_NEOSBQS_table_length_nB_ = 200;

    string dummy;
    // read header
    std::getline(NEoS_table, dummy);

    // load 2D table
    for (int i = 0; i < deltaf_coeff_NEOSBQS_table_length_e_; i++) {
        for (int j = 0; j < deltaf_coeff_NEOSBQS_table_length_nB_; j++) {
            std::vector<double> temp(8, 0);
            for (int k = 0; k < 8; k++) {
                NEoS_table >> temp[k];
            }
            deltaf_coeff_22mom_NEOSBQS_tb_.push_back(temp);
        }
    }
    deltaf_coeff_NEOSBQS_table_de_ =
        (deltaf_coeff_22mom_NEOSBQS_tb_[200][0]
         - deltaf_coeff_22mom_NEOSBQS_tb_[0][0]);
    NEoS_table.close();
}

void FSSW::getbulkvisCoefficients(
    const double Tdec, const double mu_B,
    std::vector<double> &bulkvisCoefficients) {
    bulkvisCoefficients.resize(3, 0.);
    int idx_T = static_cast<int>(
        (Tdec - deltaf_bulk_coeff_14mom_table_T0_)
        / deltaf_bulk_coeff_14mom_table_dT_);
    int idx_mu = static_cast<int>(
        (mu_B - deltaf_bulk_coeff_14mom_table_mu0_)
        / deltaf_bulk_coeff_14mom_table_dmu_);
    double x_fraction =
        ((Tdec - deltaf_bulk_coeff_14mom_table_T0_)
             / deltaf_bulk_coeff_14mom_table_dT_
         - idx_T);
    double y_fraction =
        ((mu_B - deltaf_bulk_coeff_14mom_table_mu0_)
             / deltaf_bulk_coeff_14mom_table_dmu_
         - idx_mu);

    // avoid overflow and underflow
    int idx_T1 = std::max(
        0, std::min(deltaf_bulk_coeff_14mom_table_length_T_ - 1, idx_T));
    int idx_mu1 = std::max(
        0, std::min(deltaf_bulk_coeff_14mom_table_length_mu_ - 1, idx_mu));
    int idx_T2 = std::max(
        0, std::min(deltaf_bulk_coeff_14mom_table_length_T_ - 1, idx_T + 1));
    int idx_mu2 = std::max(
        0, std::min(deltaf_bulk_coeff_14mom_table_length_mu_ - 1, idx_mu + 1));

    double f1 = deltaf_bulk_coeff_14mom_c0_tb_[idx_T1][idx_mu1];
    double f2 = deltaf_bulk_coeff_14mom_c0_tb_[idx_T1][idx_mu2];
    double f3 = deltaf_bulk_coeff_14mom_c0_tb_[idx_T2][idx_mu2];
    double f4 = deltaf_bulk_coeff_14mom_c0_tb_[idx_T2][idx_mu1];
    double c0_T4 =
        (f1 * (1. - x_fraction) * (1. - y_fraction)
         + f2 * (1. - x_fraction) * y_fraction + f3 * x_fraction * y_fraction
         + f4 * x_fraction * (1. - y_fraction));
    f1 = deltaf_bulk_coeff_14mom_c1_tb_[idx_T1][idx_mu1];
    f2 = deltaf_bulk_coeff_14mom_c1_tb_[idx_T1][idx_mu2];
    f3 = deltaf_bulk_coeff_14mom_c1_tb_[idx_T2][idx_mu2];
    f4 = deltaf_bulk_coeff_14mom_c1_tb_[idx_T2][idx_mu1];
    double c1_T3 =
        (f1 * (1. - x_fraction) * (1. - y_fraction)
         + f2 * (1. - x_fraction) * y_fraction + f3 * x_fraction * y_fraction
         + f4 * x_fraction * (1. - y_fraction));
    f1 = deltaf_bulk_coeff_14mom_c2_tb_[idx_T1][idx_mu1];
    f2 = deltaf_bulk_coeff_14mom_c2_tb_[idx_T1][idx_mu2];
    f3 = deltaf_bulk_coeff_14mom_c2_tb_[idx_T2][idx_mu2];
    f4 = deltaf_bulk_coeff_14mom_c2_tb_[idx_T2][idx_mu1];
    double c2_T4 =
        (f1 * (1. - x_fraction) * (1. - y_fraction)
         + f2 * (1. - x_fraction) * y_fraction + f3 * x_fraction * y_fraction
         + f4 * x_fraction * (1. - y_fraction));
    double T3 = Tdec * Tdec * Tdec;
    double T4 = T3 * Tdec;
    bulkvisCoefficients[0] = (c0_T4 - c2_T4) / T4;
    bulkvisCoefficients[1] = c1_T3 / T3;
    bulkvisCoefficients[2] = (4. * c2_T4 - c0_T4) / T4;
}

void FSSW::getCENEOSBQSCoefficients(
    const double Edec, const double nB, std::vector<double> &visCoefficients) {
    visCoefficients.resize(3, 0.);
    int idx_e = static_cast<int>(
        (Edec - deltaf_coeff_CE_NEOSBQS_tb_[0][0])
        / deltaf_coeff_NEOSBQS_table_de_);
    // avoid overflow and underflow
    idx_e =
        std::max(0, std::min(deltaf_coeff_NEOSBQS_table_length_e_ - 2, idx_e));
    int Ne1 = idx_e * deltaf_coeff_NEOSBQS_table_length_e_;
    int Ne2 = (idx_e + 1) * deltaf_coeff_NEOSBQS_table_length_e_;
    double e_frac =
        ((Edec - deltaf_coeff_CE_NEOSBQS_tb_[Ne1][0])
         / deltaf_coeff_NEOSBQS_table_de_);

    double dnB1 = deltaf_coeff_CE_NEOSBQS_tb_[Ne1 + 1][1];
    double dnB2 = deltaf_coeff_CE_NEOSBQS_tb_[Ne2 + 1][1];
    int idx_nB1 = static_cast<int>((nB) / dnB1);
    int idx_nB2 = static_cast<int>((nB) / dnB2);
    // avoid overflow and underflow
    idx_nB1 = std::min(deltaf_coeff_NEOSBQS_table_length_nB_ - 2, idx_nB1);
    idx_nB2 = std::min(deltaf_coeff_NEOSBQS_table_length_nB_ - 2, idx_nB2);
    double nB_frac1 = std::min(
        1., (nB - deltaf_coeff_CE_NEOSBQS_tb_[Ne1 + idx_nB1][1]) / dnB1);
    double nB_frac2 = std::min(
        1., (nB - deltaf_coeff_CE_NEOSBQS_tb_[Ne2 + idx_nB2][1]) / dnB2);

    // check
    // cout << "ed = " << Edec
    //     << ", e0 = " << deltaf_coeff_CE_NEOSBQS_tb_[Ne1][0]
    //     << ", e1 = " << deltaf_coeff_CE_NEOSBQS_tb_[Ne2][0]
    //     << ", efrac = " << e_frac
    //     << ", nB = " << nB
    //     << ", nB1_0 = " << deltaf_coeff_CE_NEOSBQS_tb_[Ne1+idx_nB1][1]
    //     << ", nB1_1 = " << deltaf_coeff_CE_NEOSBQS_tb_[Ne1+idx_nB1+1][1]
    //     << ", nB_frac1 = " << nB_frac1
    //     << ", nB2_0 = " << deltaf_coeff_CE_NEOSBQS_tb_[Ne2+idx_nB2][1]
    //     << ", nB2_1 = " << deltaf_coeff_CE_NEOSBQS_tb_[Ne2+idx_nB2+1][1]
    //     << ", nB_frac2 = " << nB_frac2
    //     << endl;

    std::vector<double> interpCoeff(3, 0);
    for (int i = 2; i < 5; i++) {
        // c2_hat, zeta_hat, eta_hat
        double temp1 =
            (deltaf_coeff_CE_NEOSBQS_tb_[Ne1 + idx_nB1][i] * (1 - nB_frac1)
             + deltaf_coeff_CE_NEOSBQS_tb_[Ne1 + idx_nB1 + 1][i] * nB_frac1);
        double temp2 =
            (deltaf_coeff_CE_NEOSBQS_tb_[Ne2 + idx_nB2][i] * (1 - nB_frac2)
             + deltaf_coeff_CE_NEOSBQS_tb_[Ne2 + idx_nB2 + 1][i] * nB_frac2);

        interpCoeff[i - 2] = temp1 * (1. - e_frac) + temp2 * e_frac;
    }
    convertCECoefficients(interpCoeff);
    visCoefficients = interpCoeff;
}

//! Converts {c2_hat, zeta_hat, eta_hat} from the Chapman-Enskog tables to
//! {1/zeta_hat, 1/3 - c2_hat, eta_hat}, which the delta f formulas use.
void FSSW::convertCECoefficients(std::vector<double> &coefficients) {
    const double c2_hat = coefficients[0];
    const double zeta_hat = coefficients[1];
    coefficients[0] = 1. / zeta_hat;
    coefficients[1] = 1. / 3. - c2_hat;
}

void FSSW::get22momNEOSBQSCoefficients(
    const double Edec, const double nB, std::vector<double> &visCoefficients) {
    visCoefficients.resize(6, 0.);
    const double nB_magnitude = std::abs(nB);
    int idx_e = static_cast<int>(
        (Edec - deltaf_coeff_22mom_NEOSBQS_tb_[0][0])
        / deltaf_coeff_NEOSBQS_table_de_);
    // avoid overflow and underflow
    idx_e =
        std::max(0, std::min(deltaf_coeff_NEOSBQS_table_length_e_ - 2, idx_e));
    int Ne1 = idx_e * deltaf_coeff_NEOSBQS_table_length_e_;
    int Ne2 = (idx_e + 1) * deltaf_coeff_NEOSBQS_table_length_e_;
    double e_frac =
        ((Edec - deltaf_coeff_22mom_NEOSBQS_tb_[Ne1][0])
         / deltaf_coeff_NEOSBQS_table_de_);

    double dnB1 = deltaf_coeff_22mom_NEOSBQS_tb_[Ne1 + 1][1];
    double dnB2 = deltaf_coeff_22mom_NEOSBQS_tb_[Ne2 + 1][1];
    int idx_nB1 = static_cast<int>(nB_magnitude / dnB1);
    int idx_nB2 = static_cast<int>(nB_magnitude / dnB2);
    // avoid overflow and underflow
    idx_nB1 = std::min(deltaf_coeff_NEOSBQS_table_length_nB_ - 2, idx_nB1);
    idx_nB2 = std::min(deltaf_coeff_NEOSBQS_table_length_nB_ - 2, idx_nB2);
    double nB_frac1 = std::min(
        1., (nB_magnitude - deltaf_coeff_22mom_NEOSBQS_tb_[Ne1 + idx_nB1][1])
                / dnB1);
    double nB_frac2 = std::min(
        1., (nB_magnitude - deltaf_coeff_22mom_NEOSBQS_tb_[Ne2 + idx_nB2][1])
                / dnB2);

    // check
    // cout << "ed = " << Edec
    //     << ", e0 = " << deltaf_coeff_22mom_NEOSBQS_tb_[Ne1][0]
    //     << ", e1 = " << deltaf_coeff_22mom_NEOSBQS_tb_[Ne2][0]
    //     << ", efrac = " << e_frac
    //     << ", nB = " << nB
    //     << ", nB1_0 = " << deltaf_coeff_22mom_NEOSBQS_tb_[Ne1+idx_nB1][1]
    //     << ", nB1_1 = " << deltaf_coeff_22mom_NEOSBQS_tb_[Ne1+idx_nB1+1][1]
    //     << ", nB_frac1 = " << nB_frac1
    //     << ", nB2_0 = " << deltaf_coeff_22mom_NEOSBQS_tb_[Ne2+idx_nB2][1]
    //     << ", nB2_1 = " << deltaf_coeff_22mom_NEOSBQS_tb_[Ne2+idx_nB2+1][1]
    //     << ", nB_frac2 = " << nB_frac2
    //     << endl;

    for (int i = 2; i < 8; i++) {
        double temp1 =
            (deltaf_coeff_22mom_NEOSBQS_tb_[Ne1 + idx_nB1][i] * (1 - nB_frac1)
             + deltaf_coeff_22mom_NEOSBQS_tb_[Ne1 + idx_nB1 + 1][i] * nB_frac1);
        double temp2 =
            (deltaf_coeff_22mom_NEOSBQS_tb_[Ne2 + idx_nB2][i] * (1 - nB_frac2)
             + deltaf_coeff_22mom_NEOSBQS_tb_[Ne2 + idx_nB2 + 1][i] * nB_frac2);

        visCoefficients[i - 2] = temp1 * (1. - e_frac) + temp2 * e_frac;
    }

    // The table covers nB >= 0. The coefficients multiplying the particle's
    // B, S and Q are odd under charge conjugation and vanish at nB = 0.
    const double charge_sign = nB == 0. ? 0. : std::copysign(1., nB);
    for (int i = 3; i < 6; i++) {
        visCoefficients[i] *= charge_sign;
    }
}

void FSSW::load_deltaf_qmu_coeff_table(string filename) {
    ifstream table(filename.c_str());
    deltaf_qmu_coeff_table_length_T = 150;
    deltaf_qmu_coeff_table_length_mu = 100;
    delta_qmu_coeff_table_T0 = 0.05;
    delta_qmu_coeff_table_mu0 = 0.0;
    delta_qmu_coeff_table_dT = 0.001;
    delta_qmu_coeff_table_dmu = 0.007892;

    deltaf_qmu_coeff_tb = new double *[deltaf_qmu_coeff_table_length_T];
    for (int i = 0; i < deltaf_qmu_coeff_table_length_T; i++) {
        deltaf_qmu_coeff_tb[i] = new double[deltaf_qmu_coeff_table_length_mu];
    }

    // load 2D table
    double dummy;
    for (int j = 0; j < deltaf_qmu_coeff_table_length_mu; j++) {
        for (int i = 0; i < deltaf_qmu_coeff_table_length_T; i++) {
            table >> dummy >> dummy >> deltaf_qmu_coeff_tb[i][j];
        }
    }
    table.close();
}

double FSSW::get_deltaf_qmu_coeff(double T, double muB) {
    int idx_T = static_cast<int>(
        (T - delta_qmu_coeff_table_T0) / delta_qmu_coeff_table_dT);
    // The diffusion coefficient is charge-even and tabulated for muB >= 0.
    const double mu_position =
        ((std::abs(muB) - delta_qmu_coeff_table_mu0)
         / delta_qmu_coeff_table_dmu);
    int idx_mu = static_cast<int>(mu_position);
    double x_fraction =
        ((T - delta_qmu_coeff_table_T0) / delta_qmu_coeff_table_dT - idx_T);
    double y_fraction = mu_position - idx_mu;

    // avoid overflow
    if (idx_mu > deltaf_qmu_coeff_table_length_mu - 2) {
        return (1e30);
    }
    if (idx_T > deltaf_qmu_coeff_table_length_T - 2) {
        return (1e30);
    }

    // avoid underflow
    if (idx_mu < 0) {
        return (1e30);
    }
    if (idx_T < 0) {
        return (1e30);
    }

    double f1 = deltaf_qmu_coeff_tb[idx_T][idx_mu];
    double f2 = deltaf_qmu_coeff_tb[idx_T][idx_mu + 1];
    double f3 = deltaf_qmu_coeff_tb[idx_T + 1][idx_mu + 1];
    double f4 = deltaf_qmu_coeff_tb[idx_T + 1][idx_mu];
    double coeff =
        (f1 * (1. - x_fraction) * (1. - y_fraction)
         + f2 * (1. - x_fraction) * y_fraction + f3 * x_fraction * y_fraction
         + f4 * x_fraction * (1. - y_fraction));  // 1/fm^3
    return (coeff);
}

void FSSW::initialize_special_function_arrays() {
    messager_.info("Initializing special function arrays ... ");
    sf_x_min = 0.5;
    sf_x_max = 400;
    sf_dx = 0.05;
    sf_inverse_dx_ = 1. / sf_dx;
    sf_tb_length = static_cast<int>((sf_x_max - sf_x_min) / sf_dx) + 1;
    sf_bessel_Kn = new double *[sf_tb_length];
    if (INCLUDE_DIFFUSION_DELTAF) {
        sf_expint_En = new double *[sf_tb_length];
    }
    for (int i = 0; i < sf_tb_length; i++) {
        sf_bessel_Kn[i] = new double[3];

        double sf_x = sf_x_min + i * sf_dx;

        if (INCLUDE_BULK_DELTAF) {
            sf_bessel_Kn[i][0] = gsl_sf_bessel_K1(sf_x);     // store K_1
            sf_bessel_Kn[i][2] = gsl_sf_bessel_Kn(3, sf_x);  // store K_3
        } else {
            sf_bessel_Kn[i][0] = 0.0;
            sf_bessel_Kn[i][2] = 0.0;
        }

        sf_bessel_Kn[i][1] = gsl_sf_bessel_Kn(2, sf_x);  // store K_2

        if (INCLUDE_DIFFUSION_DELTAF) {
            sf_expint_En[i] = new double[sf_expint_truncate_order - 1];
            sf_expint_En[i][0] = gsl_sf_expint_E2(sf_x);  // store E_2
            for (int k = 1; k < sf_expint_truncate_order - 1; k++) {
                sf_expint_En[i][k] = gsl_sf_expint_En(2 * k + 2, sf_x);
            }
        }
    }
}

double FSSW::get_special_function_K3(double arg) {
    double results;
    if (arg < sf_x_min || arg > sf_x_max - sf_dx) {
        if (AMOUNT_OF_OUTPUT > 5) {
            cout << "FSSW::get_special_function_K3: "
                 << "out of the table bound!" << endl;
            cout << "sf_x_min = " << sf_x_min << ", sf_x_max = " << sf_x_max
                 << ", arg = " << arg << endl;
        }
        results = gsl_sf_bessel_Kn(3, arg);
    } else {
        int idx = static_cast<int>((arg - sf_x_min) / sf_dx);
        double fraction = (arg - sf_x_min - idx * sf_dx) / sf_dx;
        results =
            ((1. - fraction) * sf_bessel_Kn[idx][2]
             + fraction * sf_bessel_Kn[idx + 1][2]);
    }
    return (results);
}

double FSSW::get_special_function_K2(double arg) {
    double results;
    if (arg < sf_x_min || arg > sf_x_max - sf_dx) {
        if (AMOUNT_OF_OUTPUT > 5) {
            cout << "FSSW::get_special_function_K2: "
                 << "out of the table bound!" << endl;
            cout << "sf_x_min = " << sf_x_min << ", sf_x_max = " << sf_x_max
                 << ", arg = " << arg << endl;
        }
        results = gsl_sf_bessel_Kn(2, arg);
    } else {
        int idx = static_cast<int>((arg - sf_x_min) / sf_dx);
        double fraction = (arg - sf_x_min - idx * sf_dx) / sf_dx;
        results =
            ((1. - fraction) * sf_bessel_Kn[idx][1]
             + fraction * sf_bessel_Kn[idx + 1][1]);
    }
    return (results);
}

double FSSW::get_special_function_K1(double arg) {
    double results;
    if (arg < sf_x_min || arg > sf_x_max - sf_dx) {
        if (AMOUNT_OF_OUTPUT > 5) {
            cout << "FSSW::get_special_function_K1: "
                 << "out of the table bound!" << endl;
            cout << "sf_x_min = " << sf_x_min << ", sf_x_max = " << sf_x_max
                 << ", arg = " << arg << endl;
        }
        results = gsl_sf_bessel_K1(arg);
    } else {
        int idx = static_cast<int>((arg - sf_x_min) / sf_dx);
        double fraction = (arg - sf_x_min - idx * sf_dx) / sf_dx;
        results =
            ((1. - fraction) * sf_bessel_Kn[idx][0]
             + fraction * sf_bessel_Kn[idx + 1][0]);
    }
    return (results);
}

void FSSW::interpolate_bessel(
    double arg, int first_order, int last_order,
    std::array<double, 3> &results) {
    if (arg < sf_x_min || arg > sf_x_max - sf_dx) {
        results[1] = get_special_function_K2(arg);
        if (first_order == 1) results[0] = get_special_function_K1(arg);
        if (last_order == 3) results[2] = get_special_function_K3(arg);
        return;
    }

    const double position = (arg - sf_x_min) * sf_inverse_dx_;
    const int idx = static_cast<int>(position);
    const double fraction = position - idx;
    const auto *lower = sf_bessel_Kn[idx];
    const auto *upper = sf_bessel_Kn[idx + 1];
    for (int i = first_order - 1; i < last_order; ++i) {
        results[i] = (1. - fraction) * lower[i] + fraction * upper[i];
    }
}

void FSSW::interpolate_bessel_scaled(
    double arg, int first_order, int last_order,
    std::array<double, 3> &results) {
    if (arg < sf_x_min || arg > sf_x_max - sf_dx) {
        results[1] = gsl_sf_bessel_Kn_scaled(2, arg);
        if (first_order == 1) results[0] = gsl_sf_bessel_K1_scaled(arg);
        if (last_order == 3) results[2] = gsl_sf_bessel_Kn_scaled(3, arg);
        return;
    }
    interpolate_bessel(arg, first_order, last_order, results);
    const double scale = exp(arg);
    for (int i = first_order - 1; i < last_order; ++i) results[i] *= scale;
}

void FSSW::fill_expint_scaled(double arg, double *results) {
    if (arg < sf_x_min || arg > sf_x_max - sf_dx) {
        results[0] = gsl_sf_expint_E2_scaled(arg);
        for (int i = 1; i < sf_expint_truncate_order - 1; i++) {
            results[i] = gsl_sf_expint_En_scaled(2 * i + 2, arg);
        }
        return;
    }
    fill_expint(arg, results);
    const double scale = exp(arg);
    for (int i = 0; i < sf_expint_truncate_order - 1; i++) results[i] *= scale;
}

void FSSW::get_special_function_En(double arg, std::vector<double> &results) {
    fill_expint(arg, results.data());
}

void FSSW::fill_expint(double arg, double *results) {
    if (arg < sf_x_min || arg > sf_x_max - sf_dx) {
        if (AMOUNT_OF_OUTPUT > 5) {
            cout << "FSSW::get_special_function_En: "
                 << "out of the table bound!" << endl;
            cout << "sf_x_min = " << sf_x_min << ", sf_x_max = " << sf_x_max
                 << ", arg = " << arg << endl;
        }
        results[0] = gsl_sf_expint_E2(arg);
        for (int i = 1; i < sf_expint_truncate_order - 1; i++) {
            results[i] = gsl_sf_expint_En(2 * i + 2, arg);
        }
    } else {
        int idx = static_cast<int>((arg - sf_x_min) / sf_dx);
        double fraction = (arg - sf_x_min - idx * sf_dx) / sf_dx;
        for (int i = 0; i < sf_expint_truncate_order - 1; i++) {
            results[i] =
                ((1. - fraction) * sf_expint_En[idx][i]
                 + fraction * sf_expint_En[idx + 1][i]);
        }
    }
}

void FSSW::check_samples_in_memory() {
    cout << "check samples in memory ... " << endl;
    cout << "number of events: " << Hadron_list->size() << endl;
    for (unsigned int i = 0; i < Hadron_list->size(); i++) {
        cout << "event " << i
             << ": number of particles = " << (*Hadron_list)[i]->size() << endl;
        for (unsigned int j = 0; j < (*Hadron_list)[i]->size(); j++) {
            cout << "particle " << j << " pid = " << (*(*Hadron_list)[i])[j].pid
                 << " mass = " << (*(*Hadron_list)[i])[j].mass << endl;
        }
    }
}

void FSSW::perform_resonance_feed_down(
    vector<vector<iSS_Hadron> *> *input_particle_list,
    TransportEventStreams *streams) {
    cout << "perform resonance decays... " << endl;
    Stopwatch sw;
    sw.tic();
    // Events decay independently, each with its own random stream keyed
    // from the main generator as in the sampling, so the result does not
    // depend on the number of threads.
    const long nev = static_cast<long>(input_particle_list->size());
    const auto stream_key_hi = streams ? 0 : ran_gen_ptr->rand_uint32();
    const auto stream_key_lo = streams ? 0 : ran_gen_ptr->rand_uint32();
#pragma omp parallel if (nev > 1)
    {
        vector<iSS_Hadron> queue;  // particles still to decay
        vector<iSS_Hadron> daughters;
#pragma omp for schedule(dynamic)
        for (long ievent = 0; ievent < nev; ievent++) {
            const auto key_hi = streams
                                    ? (*streams)[ievent].momentum.rand_uint32()
                                    : stream_key_hi;
            const auto key_lo = streams
                                    ? (*streams)[ievent].momentum.rand_uint32()
                                    : stream_key_lo;
            RandomUtil::Random ran(key_hi, key_lo, streams ? 0 : ievent);
            vector<iSS_Hadron> &event = *(*input_particle_list)[ievent];
            // the event's particles move to the queue; stable ones come back
            // in the same order as before
            queue.clear();
            queue.swap(event);
            event.reserve(2 * queue.size());
            for (std::size_t ipart = 0; ipart < queue.size(); ipart++) {
                daughters.clear();
                decayer_ptr_->perform_decays(&queue[ipart], daughters, ran);
                for (auto &daughter : daughters) {
                    if (decayer_ptr_->check_particle_stable(&daughter) == 1) {
                        event.push_back(daughter);
                    } else {
                        queue.push_back(daughter);
                    }
                }
            }
            event.shrink_to_fit();
        }
    }  // omp parallel
    sw.toc();
    cout << " -- perform_resonance_feed_down finished in " << sw.takeTime()
         << " seconds." << endl;
}

void FSSW::addSpectatorsToHadronList() {
    cout << "Add spectators to the hadron list... " << endl;
    // loop over events
    unsigned int nev = Hadron_list->size();
    for (unsigned int ievent = 0; ievent < nev; ievent++) {
        auto spectatorList = spectators_ptr_->getSpectatorList();
        for (auto ispec : spectatorList) {
            (*Hadron_list)[ievent]->push_back(ispec);
        }
    }
}

double FSSW::bulk_pressure_for_deltaf(double bulk_pressure) const {
    // The fits for kinds 1 through 4 use pressure in fm^-4.
    if (bulk_deltaf_kind_ >= 1 && bulk_deltaf_kind_ <= 4) {
        return bulk_pressure / hbarC;
    }
    return bulk_pressure;  // GeV/fm^3
}

double FSSW::regulate_deltaf(double deltaf) const {
    return deltaf
           * std::min(1., deltaf_max_ratio_ / (std::abs(deltaf) + 1e-16));
}

double FSSW::integrate_bulk_deltaf(
    const particle_info &particle, double mu, double temperature,
    double bulk_pressure, const std::vector<double> &coefficients) {
    if (bulk_pressure == 0. || deltaf_max_ratio_ == 0.) return 0.;

    // In the local rest frame the bulk correction is isotropic. Integrate
    // p^2 dp f0 delta_f_bulk using q = sqrt((E - m)/T), which resolves the
    // threshold at p = 0. The tail above E - m = 40 T is negligible.
    static const auto quadrature = [] {
        std::array<std::array<double, 128>, 2> rule;
        GaussLegendre_getWeight(
            rule[0].size(), rule[0].data(), rule[1].data(), 0., std::sqrt(40.),
            1);
        return rule;
    }();

    const double mass = particle.mass;
    const double gap_over_T = (mass - std::min(mu, mass)) / temperature;
    double integral = 0.;
    for (std::size_t i = 0; i < quadrature[0].size(); ++i) {
        const double q = quadrature[0][i];
        const double kinetic_energy = temperature * q * q;
        const double energy = mass + kinetic_energy;
        const double momentum = std::sqrt(kinetic_energy * (energy + mass));
        const double exponent = q * q + gap_over_T;
        const double f0 = particle.sign == -1
                              ? 1. / std::expm1(exponent)
                              : 1. / (std::exp(exponent) + particle.sign);
        const double deltaf = get_deltaf_bulk(
            mass, energy, bulk_pressure, temperature, particle.sign,
            particle.baryon, particle.strange, particle.charge, f0,
            coefficients);
        const double measure = 2. * temperature * q * energy * momentum;
        // Apply the cap to bulk here. The diffusion yield is added separately.
        integral += quadrature[1][i] * measure * f0 * regulate_deltaf(deltaf);
    }
    return integral;
}

double FSSW::get_deltaf_bulk(
    const double mass, const double pdotu, const double bulkPi,
    const double Tdec, const int sign, const int baryon, const int strange,
    const int charge, const double f0,
    const std::vector<double> &bulkvisCoefficients) {
    if (!INCLUDE_BULK_DELTAF) return (0.0);
    double delta_f_bulk = 0.0;
    if (bulk_deltaf_kind_ == 0) {
        delta_f_bulk =
            (-(1. - sign * f0) * bulkPi
             * (bulkvisCoefficients[0] * mass * mass
                + bulkvisCoefficients[1] * pdotu
                + bulkvisCoefficients[2] * pdotu * pdotu));
    } else if (bulk_deltaf_kind_ == 1) {
        double E_over_T = pdotu / Tdec;
        double mass_over_T = mass / Tdec;
        delta_f_bulk =
            (-1.0 * (1. - sign * f0) * bulkvisCoefficients[0]
             * (mass_over_T * mass_over_T / (3. * E_over_T)
                - bulkvisCoefficients[1] * E_over_T)
             * bulkPi);
    } else if (bulk_deltaf_kind_ == 2) {
        double E_over_T = pdotu / Tdec;
        delta_f_bulk =
            (-1. * (1. - sign * f0) * bulkPi
             * (-bulkvisCoefficients[0] + bulkvisCoefficients[1] * E_over_T));
    } else if (bulk_deltaf_kind_ == 3) {
        double E_over_T = pdotu / Tdec;
        delta_f_bulk =
            (-1. * (1. - sign * f0) * bulkPi / sqrt(E_over_T)
             * (-bulkvisCoefficients[0] + bulkvisCoefficients[1] * E_over_T));
    } else if (bulk_deltaf_kind_ == 4) {
        double E_over_T = pdotu / Tdec;
        delta_f_bulk =
            (-1. * (1. - sign * f0) * bulkPi
             * (bulkvisCoefficients[0] - bulkvisCoefficients[1] / E_over_T));
    } else if (bulk_deltaf_kind_ == 11) {
        // OSU 14-moment
        delta_f_bulk =
            ((1. - sign * f0) * bulkPi
             * (bulkvisCoefficients[0] * mass * mass
                + bulkvisCoefficients[1] * baryon * pdotu
                + bulkvisCoefficients[2] * pdotu * pdotu));
    } else if (bulk_deltaf_kind_ == 20) {
        // WSU 22-moment NEoS BQS
        delta_f_bulk =
            ((1. - sign * f0) * bulkPi
             * (mass * mass * bulkvisCoefficients[2]
                + pdotu
                      * (baryon * bulkvisCoefficients[3]
                         + strange * bulkvisCoefficients[4]
                         + charge * bulkvisCoefficients[5])
                + pdotu * pdotu
                      * (bulkvisCoefficients[1] - bulkvisCoefficients[2])));
    } else if (bulk_deltaf_kind_ == 21) {
        // WSU Chapman-Enskog NEoS BQS
        double E_over_T = pdotu / Tdec;
        double mass_over_T = mass / Tdec;
        delta_f_bulk =
            (-1.0 * (1. - sign * f0) * bulkvisCoefficients[0]
             * (mass_over_T * mass_over_T / (3. * E_over_T)
                - bulkvisCoefficients[1] * E_over_T)
             * bulkPi);
    }
    return (delta_f_bulk);
}

int FSSW::sample_momemtum_from_a_fluid_cell(
    MomentumSamplerShell &sampler, RandomUtil::Random &ran, const double mass,
    const int sign, const int baryon, const int strange, const int charge,
    const FO_surf_LRF *surf, const std::vector<double> &visCoefficients,
    const double deltaf_qmu_coeff, double &pT, double &phi,
    double &y_minus_eta_s, double mu_PCE) {
    const double Tdec = surf->Tdec;
    const double mu = std::min(
        mass,
        mu_PCE + baryon * surf->muB + strange * surf->muS + charge * surf->muQ);
    const double deltaf_prefactor =
        (1.0 / (2.0 * Tdec * Tdec * (surf->Edec + surf->Pdec)));
    const double prefactor_qmu = surf->Bn / (surf->Edec + surf->Pdec);

    // Cooper-Frye weight p^mu dsigma_mu/p^0 = a + v b cos(theta) with
    // a = dsigma^0, b = |dsigma^i| in the LRF and v = |p|/p^0; negative
    // fluxes are cut. Its average over directions is
    //   h(v) = a                       if v b <= a,
    //   h(v) = (a + v b)^2/(4 v b)     otherwise,
    // which grows with v up to h_max = h(1). Sample |p| from f0, keep it
    // with probability h(v)/h_max (always for an LRF timelike cell), then
    // draw the direction against the bound a + v b. This samples the cut
    // Cooper-Frye weight exactly without redrawing |p| for each rejected
    // direction.
    const double dsig0 = surf->da_mu_LRF[0];
    const double dsig_vec = sqrt(
        surf->da_mu_LRF[1] * surf->da_mu_LRF[1]
        + surf->da_mu_LRF[2] * surf->da_mu_LRF[2]
        + surf->da_mu_LRF[3] * surf->da_mu_LRF[3]);
    if (!(dsig0 + dsig_vec > 0.)) return (0);
    const double h_max =
        (dsig_vec > dsig0
             ? (dsig0 + dsig_vec) * (dsig0 + dsig_vec) / (4. * dsig_vec)
             : dsig0);

    int tries = 1;
    const int maximum_impatience = 5000;
    while (tries < maximum_impatience) {
        // refer to calculate_dNArrays function to see how
        // the rate is calculated
        // Basically it is "just Cooper-Frye"

        const double p_mag =
            sampler.Sample_a_momentum(mass, Tdec, mu, sign, ran);
        if (!(p_mag >= 0.)) {
            // rounding can make sqrt(E^2 - m^2) NaN; the direction loop
            // below would never accept it
            tries++;
            continue;
        }
        const double p0 = sqrt(mass * mass + p_mag * p_mag);
        const double v_p = p_mag / p0;
        const double flux_average =
            (dsig_vec * v_p > dsig0
                 ? (dsig0 + v_p * dsig_vec) * (dsig0 + v_p * dsig_vec)
                       / (4. * v_p * dsig_vec)
                 : dsig0);
        if (flux_average < h_max
            && !(ran.rand_uniform() * h_max < flux_average)) {
            tries++;
            continue;
        }

        const double flux_bound = dsig0 + v_p * dsig_vec;
        double px, py, pz, flux;
        do {
            const double phi_candidate = 2 * M_PI * ran.rand_uniform();
            const double cos_theta = 2. * ran.rand_uniform() - 1.;
            const double pT_candidate =
                p_mag * sqrt(1. - cos_theta * cos_theta);
            px = pT_candidate * cos(phi_candidate);
            py = pT_candidate * sin(phi_candidate);
            pz = p_mag * cos_theta;
            flux = (p0 * surf->da_mu_LRF[0] + px * surf->da_mu_LRF[1]
                    + py * surf->da_mu_LRF[2] + pz * surf->da_mu_LRF[3])
                   / p0;
        } while (!(ran.rand_uniform() * flux_bound < flux));

        double f0 = 1. / (exp((p0 - mu) / Tdec) + sign);

        // delta f for shear viscosity
        double delta_f_shear = 0.;
        if (INCLUDE_SHEAR_DELTAF) {
            double Wfactor =
                (px * px * surf->piLRF_xx + 2. * px * py * surf->piLRF_xy
                 + 2. * px * pz * surf->piLRF_xz + py * py * surf->piLRF_yy
                 + 2. * py * pz * surf->piLRF_yz
                 + pz * pz * (-surf->piLRF_xx - surf->piLRF_yy));
            if (NEoS_deltaf_kind_ == 1) {
                delta_f_shear =
                    ((1. - sign * f0) * Wfactor / (2. * visCoefficients[2])
                     / (p0 * Tdec));
            } else if (NEoS_deltaf_kind_ == 0) {
                delta_f_shear = (1. - sign * f0) * Wfactor * visCoefficients[0];
            } else {
                delta_f_shear = (1. - sign * f0) * Wfactor * deltaf_prefactor;
            }
        }

        // delta f for bulk viscosity
        double delta_f_bulk = 0.;
        if (INCLUDE_BULK_DELTAF) {
            const double bulkPi = bulk_pressure_for_deltaf(surf->bulkPi);
            delta_f_bulk = get_deltaf_bulk(
                mass, p0, bulkPi, Tdec, sign, baryon, strange, charge, f0,
                visCoefficients);
        }

        // delta f for diffusion
        double delta_f_qmu = 0.0;
        if (INCLUDE_DIFFUSION_DELTAF) {
            double qmufactor =
                (-px * surf->qmuLRF_x - py * surf->qmuLRF_y
                 - pz * surf->qmuLRF_z);
            delta_f_qmu =
                ((1. - sign * f0) * (prefactor_qmu - baryon / p0) * qmufactor
                 / deltaf_qmu_coeff);
        }

        double deltaf_total = delta_f_shear + delta_f_bulk + delta_f_qmu;
        double deltaf_regulated = regulate_deltaf(deltaf_total);

        const double accept_prob = std::max(
            0., std::min(1., (1. + deltaf_regulated) / deltaf_envelope_));

        if (accept_prob >= 1. || ran.rand_uniform() < accept_prob) {
            // accept the sample
            // now we need to boost the momentum to the lab frame
            VecD4 pLRF = {p0, px, py, pz};
            VecD4 umu = {
                surf->u_tz[0], surf->u_tz[1], surf->u_tz[2], surf->u_tz[3]};
            VecD4 pLab = {0., 0., 0., 0.};
            boost_vector_back_to_lab_frame(pLRF, pLab, umu);

            // assigned to the return variables
            // if E and p^z are too close, resample one
            pT = sqrt(pLab[1] * pLab[1] + pLab[2] * pLab[2]);
            phi = atan2(pLab[2], pLab[1]);
            double mT = sqrt(mass * mass + pT * pT);
            double y = asinh(pLab[3] / mT);
            if (!std::isnan(y) && !std::isinf(y)) {
                y_minus_eta_s = y - surf->eta;
                return (1);
            }
        }
        tries++;
    }
    return (0);
}

void FSSW::add_one_sampled_particle(
    const int repeated_sampling_idx, const FO_surf_LRF *surf,
    const int particle_monval, const double mass, const double pT,
    const double phi, const double y_minus_eta_s, const double eta_s) {
    double rapidity_y = y_minus_eta_s + eta_s;

    const double px = pT * cos(phi);
    const double py = pT * sin(phi);
    const double mT = sqrt(mass * mass + pT * pT);
    const double p_z = mT * sinh(rapidity_y);
    const double E = mT * cosh(rapidity_y);
    const double z = surf->tau * sinh(eta_s);
    const double t = surf->tau * cosh(eta_s);

    iSS_Hadron particle;
    particle.pid = particle_monval;
    particle.mass = mass;
    particle.E = E;
    particle.px = px;
    particle.py = py;
    particle.pz = p_z;
    particle.t = t;
    particle.x = surf->xpt;
    particle.y = surf->ypt;
    particle.z = z;
    (*Hadron_list)[repeated_sampling_idx - 1]->push_back(particle);
}

// this function boost a 4-vector from the fluid local rest frame to
// the lab frame. The fluid velocity is u^\mu.
void FSSW::boost_vector_back_to_lab_frame(
    VecD4 &p_LRF, VecD4 &p_lab, VecD4 &umu) const {
    double p_dot_u = 0.;
    for (int i = 1; i < 4; i++) p_dot_u += p_LRF[i] * umu[i];

    p_lab[0] = p_LRF[0] * umu[0] + p_dot_u;
    for (int i = 1; i < 4; i++)
        p_lab[i] = p_LRF[i] + (p_dot_u / (umu[0] + 1) + p_LRF[0]) * umu[i];
}

double FSSW::bilinearInterp(
    std::vector<std::vector<double>> &mat, int idx_e1, int idx_e2, int idx_nB1,
    int idx_nB2, double x_fraction, double y_fraction) {
    double f1 = mat[idx_e1][idx_nB1];
    double f2 = mat[idx_e1][idx_nB2];
    double f3 = mat[idx_e2][idx_nB2];
    double f4 = mat[idx_e2][idx_nB1];
    double f =
        (f1 * (1. - x_fraction) * (1. - y_fraction)
         + f2 * (1. - x_fraction) * y_fraction + f3 * x_fraction * y_fraction
         + f4 * x_fraction * (1. - y_fraction));
    return (f);
}

void FSSW::accumulate_event_totals(
    const std::vector<iSS_Hadron> &event, EventTotals &totals) const {
    // Four-momentum followed by baryon number, charge and strangeness.
    std::array<double, 7> sums = {};
    for (const auto &particle : event) {
        sums[0] += particle.E;
        sums[1] += particle.px;
        sums[2] += particle.py;
        sums[3] += particle.pz;
        const int idx = getParticleInfo(particle.pid);
        if (idx < 0) {
            ++totals.unknown;
            continue;
        }
        sums[4] += particles[idx].baryon;
        sums[5] += particles[idx].charge;
        sums[6] += particles[idx].strange;
    }
    for (std::size_t i = 0; i < sums.size(); ++i) {
        totals.sum[i] += sums[i];
        totals.sum_squared[i] += sums[i] * sums[i];
    }
    ++totals.count;
}

void FSSW::print_event_totals(const EventTotals &totals) {
    if (totals.unknown > 0) {
        messager_ << totals.unknown
                  << " sampled particles are not in the particle "
                  << "table and were left out of the net charges";
        messager_.flush("warning");
    }
    if (totals.count == 0) return;
    const auto print = [&](std::size_t start, std::size_t end, const char *name,
                           const char *unit) {
        for (std::size_t i = start; i < end; ++i) {
            const double mean = totals.sum[i] / totals.count;
            const double variance =
                totals.sum_squared[i] / totals.count - mean * mean;
            const double error = sqrt(std::max(0., variance) / totals.count);
            messager_ << "<" << name << "[" << (i - start) << "]> = " << mean
                      << " +/- " << error << unit;
            messager_.flush("info");
        }
    };
    messager_.info("Averaged total energy and momentum:");
    print(0, 4, "P", " GeV.");
    messager_.info("Averaged total conserved charges:");
    print(4, 7, "nQ", ".");
}

void FSSW::computeAvgTotalEnergyMomentum() {
    EventTotals totals;
    for (const auto *event : *Hadron_list)
        accumulate_event_totals(*event, totals);
    print_event_totals(totals);
}

int FSSW::getParticleInfo(const int monval) const {
    const auto it = particleIndex_.find(monval);
    return it == particleIndex_.end() ? -1 : it->second;
}
