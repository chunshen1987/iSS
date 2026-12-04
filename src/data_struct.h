#ifndef DATA_STRUCT_H_
#define DATA_STRUCT_H_

#include <array>
#include <string>
#include <vector>

namespace iSS_data {
const double hbarC = 0.197327053;  // GeV*fm

typedef std::array<float, 4> Vec4;
typedef std::array<double, 4> VecD4;
typedef std::array<double, 10> ViscousVec;

const int NUMBER_OF_LINES_TO_WRITE = 100000;

// Terms of the quantum-statistics (Bose/Fermi) series for the particle
// yields, as in HadronResonanceGas, which makes the HRG EoS tables
// (kHRGSeriesTerms). The series stops early once its terms are negligible,
// and keeps one term for a fermion with |mu| > m, where it diverges.
const int QUANTUM_SERIES_TERMS = 20;
const int AMOUNT_OF_OUTPUT = 0;
}  // namespace iSS_data

enum class AfterburnerType {
    UrQMD,
    SMASH,
    JAM,
    PDG_Decay,
};

typedef struct {
    int decay_Npart;
    double branching_ratio;
    int decay_part[5];
} decay_channel_info;

typedef struct {
    int monval;  // Monte Carlo number according PDG
    std::string name;
    double mass;
    double width;
    int gspin;  // spin degeneracy
    int baryon;
    int strange;
    int charm;
    int bottom;
    int gisospin;  // isospin degeneracy
    int charge;
    int decays;  // amount of decays listed for this resonance
    int stable;  // defines whether this particle is considered as stable
    std::vector<decay_channel_info *> decay_channels;
    int sign;  // Bose-Einstein or Dirac-Fermi statistics
} particle_info;

typedef struct {
    float tau, xpt, ypt, eta;
    float cosh_eta, sinh_eta;
    float da0, da1, da2, da3;
    float u0, u1, u2, u3;
    float Edec, Tdec, Pdec;
    float Bn, Qn, Sn, muB, muS, muQ;
    float pi00, pi01, pi02, pi03, pi11, pi12, pi13, pi22, pi23, pi33;
    float bulkPi;
    float qmu0, qmu1, qmu2, qmu3;
    std::vector<float> particle_mu_PCE;
    std::vector<float> vorticity_arr;
    std::vector<double> visCoeffs;
} FO_surf;

namespace iSS_data {
inline double surface_flux(const FO_surf &cell) {
    return cell.tau
               * (cell.u0 * cell.da0 + cell.u1 * cell.da1 + cell.u2 * cell.da2)
           + cell.u3 * cell.da3;
}
}  // namespace iSS_data

typedef struct {
    float tau, xpt, ypt, eta;
    iSS_data::Vec4 da_mu_LRF;
    iSS_data::Vec4 u_tz;
    float Edec, Tdec, Pdec;
    float Bn, Qn, Sn, muB, muS, muQ;
    float bulkPi;
    float piLRF_xx, piLRF_xy, piLRF_xz, piLRF_yy, piLRF_yz;
    float qmuLRF_x, qmuLRF_y, qmuLRF_z;
    std::vector<float> particle_mu_PCE;
    std::vector<double> visCoeffs;
} FO_surf_LRF;

struct iSS_Hadron {
    int pid;
    float mass;
    double E, px, py, pz;
    float t, x, y, z;
};

#endif  // DATA_STRUCT_H_
