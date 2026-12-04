// Copyright @ 2020 Chun Shen
// The Fastest Spectra Sampler in the West

#ifndef SRC_FSSW_H_
#define SRC_FSSW_H_

#include <gsl/gsl_randist.h>
#include <gsl/gsl_rng.h>

#include <array>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "MomentumSamplerShell.h"
#include "ParameterReader.h"
#include "Random.h"
#include "Spectators.h"
#include "Table.h"
#include "TableFunction.h"
#include "data_struct.h"
#include "particle_decay.h"
#include "pretty_ostream.h"
#include "transport_sample_batch.h"

class FSSW {
  private:
    void interpolate_bessel(
        double arg, int first_order, int last_order,
        std::array<double, 3> &results);
    void fill_expint(double arg, double *results);
    // the same functions times exp(arg), which do not underflow
    void interpolate_bessel_scaled(
        double arg, int first_order, int last_order,
        std::array<double, 3> &results);
    void fill_expint_scaled(double arg, double *results);

    int hydro_mode;  // switch for (2+1)-d or (3+1)-d hypersurface
    int flag_PCE_;

    pretty_ostream messager_;

    const std::string path_;
    const std::string table_path_;
    const AfterburnerType afterburner_type_;

    std::shared_ptr<RandomUtil::Random> ran_gen_ptr;
    //! one per OpenMP thread
    std::vector<std::unique_ptr<MomentumSamplerShell>> momentum_samplers_;

    int number_of_repeated_sampling;
    int maximumSamplingEvents_;
    int local_charge_conservation;

    ParameterReader *paraRdr;  // used to pass-in parameters
    bool use_urqmd_format_;
    int USE_OSCAR_FORMAT;
    int USE_OSCAR2013;
    int USE_GZIP_FORMAT;
    int USE_BINARY_FORMAT;
    bool INCLUDE_SHEAR_DELTAF, INCLUDE_BULK_DELTAF, INCLUDE_DIFFUSION_DELTAF;
    int NEoS_deltaf_kind_;  // 0: 14-mom, 1: CE
    int bulk_deltaf_kind_;
    int iEoS_MUSIC_;

    double deltaf_max_ratio_;
    double deltaf_envelope_;  // 1 + deltaf_max_ratio_, or 1 without delta f
    double bulk_pressure_for_deltaf(double bulk_pressure) const;
    double regulate_deltaf(double deltaf) const;
    double integrate_bulk_deltaf(
        const particle_info &particle, double mu, double temperature,
        double bulk_pressure, const std::vector<double> &coefficients);

    // dN/(dxt dy) for one particle species
    std::vector<double> dN_dxtdy_for_one_particle_species;

    int number_of_chosen_particles;

    // store particle index;
    // the sampling process follows the order specified by this table
    std::vector<int> chosen_particles_sampling_table;

    // list for information for all particles
    std::vector<particle_info> particles;
    std::unordered_map<int, int> particleIndex_;

    // list for information for all fluid cells
    long FO_length;
    const std::vector<FO_surf_LRF> &FOsurf_ptr;

    struct CellFactors {
        std::vector<double> visCoefficients;
        double diffusionCoefficient = 1.;
    };
    std::vector<CellFactors> cellFactors_;

    //! the per-cell inputs of calculate_dN_dxtdy_for_one_particle_species
    struct YieldCell {
        float Tdec, muB, muS, muQ, dsigma0, bulkPi;
        double beta;                         // 1/Tdec, shared by all species
        std::array<double, 6> coefficients;  // visCoefficients, zero padded
    };
    std::vector<YieldCell> yieldCells_;

    struct EventTotals;
    void accumulate_event_totals(
        const std::vector<iSS_Hadron> &event, EventTotals &totals) const;
    void print_event_totals(const EventTotals &totals);

    int sampling_event_count();
    void sample_events(
        int event_count, TransportEventStreams *streams = nullptr);
    void finish_sampled_events(TransportEventStreams *streams = nullptr);

    inline long determine_number_to_sample(
        double dN, int model, double para1, RandomUtil::Random &ran,
        gsl_rng *multiplicity);

    const gsl_rng_type *gsl_type_random_number;
    gsl_rng *gsl_random_r;

    bool particles_are_the_same(int, int);

    // array for bulk delta f coefficients
    std::unique_ptr<Table> bulkdf_coeff_;

    // table parameter for diffusion deltaf coefficient
    int deltaf_qmu_coeff_table_length_T;
    int deltaf_qmu_coeff_table_length_mu;
    double delta_qmu_coeff_table_T0, delta_qmu_coeff_table_mu0;
    double delta_qmu_coeff_table_dT, delta_qmu_coeff_table_dmu;
    double **deltaf_qmu_coeff_tb;  // kappa_B [1/fm^3]

    // table parameter for bulk deltaf coefficient 14 moments
    int deltaf_bulk_coeff_14mom_table_length_T_;
    int deltaf_bulk_coeff_14mom_table_length_mu_;
    double deltaf_bulk_coeff_14mom_table_T0_;
    double deltaf_bulk_coeff_14mom_table_mu0_;
    double deltaf_bulk_coeff_14mom_table_dT_;
    double deltaf_bulk_coeff_14mom_table_dmu_;
    double **deltaf_bulk_coeff_14mom_c0_tb_;
    double **deltaf_bulk_coeff_14mom_c1_tb_;
    double **deltaf_bulk_coeff_14mom_c2_tb_;

    // table parameter for bulk deltaf coefficient CE for NEOS BQS
    int deltaf_coeff_NEOSBQS_table_length_e_;
    int deltaf_coeff_NEOSBQS_table_length_nB_;
    double deltaf_coeff_NEOSBQS_table_de_;
    std::vector<std::vector<double>> deltaf_coeff_22mom_NEOSBQS_tb_;
    std::vector<std::vector<double>> deltaf_coeff_CE_NEOSBQS_tb_;

    // arrays to speed up computing particle yield
    double sf_dx, sf_x_min, sf_x_max;
    int sf_tb_length;
    static constexpr int sf_expint_truncate_order = 10;
    double **sf_bessel_Kn;
    double sf_inverse_dx_ = 0.;  // 1/sf_dx
    double **sf_expint_En;

    int flag_output_samples_into_files;
    int flag_store_samples_in_memory;

    //! particle decay
    bool flag_perform_decays_;
    std::unique_ptr<particle_decay> decayer_ptr_;

    //! spectators
    bool flag_spectators_;
    std::unique_ptr<Spectators> spectators_ptr_;

    std::vector<std::vector<iSS_Hadron> *> *Hadron_list;

    std::string OSCAR_header_filename_, OSCAR_output_filename_;

  public:
    FSSW(
        std::shared_ptr<RandomUtil::Random> ran_gen, Table *chosen_particles_in,
        std::vector<particle_info> particles_in,
        const std::vector<FO_surf_LRF> &FOsurf_ptr_in, int flag_PCE,
        ParameterReader *paraRdr_in, string path, string table_path,
        AfterburnerType afterburner_type);
    ~FSSW();

    void initialize_special_function_arrays();
    double get_special_function_K1(double arg);
    double get_special_function_K2(double arg);
    double get_special_function_K3(double arg);
    void get_special_function_En(double arg, std::vector<double> &results);

    void shell(const SampleEventSink &consume = {});  // it all starts here...

    void combine_samples_to_OSCAR();
    void combine_samples_to_OSCAR2013();
    void combine_samples_to_gzip_file();
    void combine_samples_to_binary_file();

    //! beta = 1/Temperature, which the caller keeps per cell
    void calculate_dN_analytic(
        const particle_info *particle, double mu, double Temperature,
        double beta, std::array<double, 6> &results);

    // the following variables need to be set first in order to
    // call this function
    void calculate_dN_dxtdy_for_one_particle_species(const int particle_idx);
    void sample_using_dN_dxtdy_4all_particles_conventional();

    void getbulkvisCoefficients(
        const double Tdec, std::vector<double> &bulkvisCoefficients);
    void getbulkvisCoefficients(
        const double Tdec, const double mu_B,
        std::vector<double> &bulkvisCoefficients);
    static void convertCECoefficients(std::vector<double> &coefficients);
    void getCENEOSBQSCoefficients(
        const double Edec, const double nB,
        std::vector<double> &visCoefficients);
    void get22momNEOSBQSCoefficients(
        const double Edec, const double nB,
        std::vector<double> &visCoefficients);

    void load_bulk_deltaf_14mom_table(string filepath);
    std::string NEoSBQSDeltafFolder() const;
    void load_CE_deltaf_NEOSBQS_table(string filepath);
    void load_22mom_deltaf_NEOSBQS_table(string filepath);
    void load_deltaf_qmu_coeff_table(std::string filename);
    double get_deltaf_qmu_coeff(double T, double muB);

    void check_samples_in_memory();
    int get_number_of_sampled_events() { return (Hadron_list->size()); };
    int get_number_of_particles(int iev) {
        return ((*Hadron_list)[iev]->size());
    };

    iSS_Hadron get_hadron(int iev, int ipart) {
        return ((*(*Hadron_list)[iev])[ipart]);
    };

    std::vector<iSS_Hadron> *get_hadron_list_iev(const int iev) {
        return (Hadron_list->at(iev));
    }

    void addSpectatorsToHadronList();

    void computeAvgTotalEnergyMomentum();

    void perform_resonance_feed_down(
        std::vector<std::vector<iSS_Hadron> *> *input_particle_list,
        TransportEventStreams *streams = nullptr);
    int compute_number_of_sampling_needed(double number_of_particles_needed);
    double get_deltaf_bulk(
        const double mass, const double pdotu, const double bulkPi,
        const double Tdec, const int sign, const int baryon, const int strange,
        const int charge, const double f0,
        const std::vector<double> &bulkvisCoefficients);
    //! sampler and ran must not be used by another thread at the same time
    int sample_momemtum_from_a_fluid_cell(
        MomentumSamplerShell &sampler, RandomUtil::Random &ran,
        const double mass, const int sign, const int baryon, const int strange,
        const int charge, const FO_surf_LRF *surf,
        const std::vector<double> &visCoefficients,
        const double deltaf_qmu_coeff, double &pT, double &phi,
        double &y_minus_eta_s, double mu_PCE = 0.);
    void add_one_sampled_particle(
        const int repeated_sampling_idx, const FO_surf_LRF *surf,
        const int particle_monval, const double mass, const double pT,
        const double phi, const double y_minus_eta_s, const double eta_s);
    void boost_vector_back_to_lab_frame(
        iSS_data::VecD4 &p_LRF, iSS_data::VecD4 &p_lab,
        iSS_data::VecD4 &umu) const;
    double bilinearInterp(
        std::vector<std::vector<double>> &mat, int idx_e1, int idx_e2,
        int idx_nB1, int idx_nB2, double x_fraction, double y_fraction);
    int getParticleInfo(const int monval) const;
};

#endif  // SRC_FSSW_H_
