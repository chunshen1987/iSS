#ifndef ISS_H
#define ISS_H

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "FSSW.h"
#include "ParameterReader.h"
#include "Random.h"
#include "data_struct.h"
#include "emissionfunction.h"
#include "pretty_ostream.h"
#include "readindata.h"
#include "sample_event_sink.h"
#include "spin_polarization.h"

class iSS {
  private:
    const std::string path_;
    const std::string table_path_;
    const std::string particle_table_path_;
    const std::string surface_filename_;

    std::vector<FO_surf> FOsurf_array_;
    std::vector<FO_surf_LRF> FOsurf_LRF_array_;
    std::vector<double> FOsurf_Tmunu_;
    std::vector<double> FOsurf_Q_;
    double FOsurf_volume_ = 0.;
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr_;

    int flag_PCE_;
    AfterburnerType afterburner_type_;

    long randomSeed_;

    std::vector<particle_info> particle_;

    std::unique_ptr<EmissionFunctionArray> efa_;
    std::unique_ptr<FSSW> spectra_sampler_;
    std::vector<std::vector<iSS_Hadron>> transported_events_;
    std::vector<std::vector<iSS_Hadron>> microcanonical_events_;

    std::unique_ptr<SpinPolarization> polarizor;

    pretty_ostream messager;

    bool has_samples_for_checks();
    void sample_microcanonical(Table &chosen, const SampleEventSink &consume);
    std::string chosen_particle_table() const;
    void stream_transport_events(
        const char *name,
        const std::function<std::vector<iSS_Hadron>(
            const std::vector<iSS_Hadron> &, std::vector<iSS_data::Vec4> *)>
            &evolve,
        const long long *collision_attempts, Table &chosen);
    struct SampleChecks;
    void write_sample_reconstruction(const SampleChecks &checks);

  public:
    iSS(std::string path, std::string table_path = "iSS_tables",
        std::string particle_table_path = "iSS_tables",
        std::string inputfile = "iSS_parameters.dat",
        std::string surface_filename = "surface.dat");
    ~iSS();

    ParameterReader *paraRdr_ptr;

    void set_random_seed();
    void set_random_seed(int randomSeed_in);

    void perform_checks();
    void construct_Tmunu_from_particle_samples();

    int shell();
    int read_in_FO_surface();
    int generate_samples();
    void compute_spin_polarization();

    int get_number_of_sampled_events() {
        if (!transported_events_.empty()) return transported_events_.size();
        if (paraRdr_ptr->getVal("MC_sampling") == 5) {
            return microcanonical_events_.size();
        }
        if (paraRdr_ptr->getVal("MC_sampling") == 4) {
            return spectra_sampler_->get_number_of_sampled_events();
        }
        return efa_->get_number_of_sampled_events();
    }

    int get_number_of_particles(int iev) {
        return get_hadron_list_iev(iev)->size();
    }

    iSS_Hadron get_hadron(int iev, int ipart) {
        return (*get_hadron_list_iev(iev))[ipart];
    }

    std::vector<iSS_Hadron> *get_hadron_list_iev(int iev) {
        if (!transported_events_.empty()) return &transported_events_.at(iev);
        if (paraRdr_ptr->getVal("MC_sampling") == 5) {
            return &microcanonical_events_.at(iev);
        }
        if (paraRdr_ptr->getVal("MC_sampling") == 4) {
            return spectra_sampler_->get_hadron_list_iev(iev);
        }
        return efa_->get_hadron_list_iev(iev);
    }

    void clear();

    // this function transform all the variables to local rest frame of the
    // fluid cell and trasform them to the t-z coordinate
    void transform_to_local_rest_frame(
        std::vector<FO_surf> &FOsurf_ptr,
        std::vector<FO_surf_LRF> &FOsurf_LRF_ptr);
    void computeFOSurfTmunu(std::vector<FO_surf> &FOsurf_ptr);
    void getParticleQuantumNumbers(long monval, std::array<int, 3> &Qarr);
};

#endif  // ISS_H
