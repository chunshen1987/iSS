// Copyright 2018 @ Chun Shen

#ifndef SRC_EOS_4D_H_
#define SRC_EOS_4D_H_

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "pretty_ostream.h"

//! The 4D hadron resonance gas EoS (EOS_to_use = 20): T, P and
//! (muB, muQ, muS) as functions of (e, nB, nQ, nS), interpolated from the
//! HRG4D tables made by HadronResonanceGas (invertSystemEOS4D).
//!
//! A table file holds, all in float32: a 16-value header
//!   {version = 3, m_N [GeV], Nx, number of blocks,
//!    x0, zB0, zQ0, zS0, dx, dzB, dzQ, dzS, Nx, NzB, NzQ, NzS},
//! then Nx 3x3 matrices G (row-major, one per x node), then the blocks,
//! one value per grid node. The grid is uniform in x = ln(e/(GeV/fm^3))
//! and in z_b = sum_a y_a G_ab(x), with y = m_N (nB, nQ, nS)/e and G(x)
//! linear in x between the nodes. G maps the densities of the
//! chemical-potential box the table was made for onto about [-1, 1]^3.
//! zB varies fastest and x slowest. The EoS table
//! (EOS_tables/HRG4D-<list>.bin) holds {T [GeV], P/e, muB, muQ, muS [GeV]}.
//! The delta f tables (deltaf_tables/<folder>/HRG4D_{CE,22mom}_deltafCoeff.bin)
//! hold 3 or 6 coefficients on the same grid.
//!
//! Lookups interpolate with local cubics (Catmull-Rom) on the 4^4 nodes
//! around a point, using the cubic through the 4 nodes nearest the edge in
//! the edge cells; each axis needs at least 4 points. Where any EoS
//! quantity of the cubic leaves the range of the 16 corners of its cell
//! (at kinks, mostly at the edge of the reachable region), the lookup uses
//! linear interpolation in that cell instead, for every quantity. This keeps
//! the chemical potentials within those of the nodes, which stay below the
//! boson masses. Points outside the
//! grid take the values at its edge, except that P is (P/e) times the
//! actual e.
class EOS_4D {
  private:
    enum { kHeaderSize = 16 };
    using Header = std::array<float, kHeaderSize>;

    Header header_ {};
    std::array<double, 4> origin_ {};
    std::array<double, 4> spacing_ {};
    std::array<int, 4> count_ {};  // (x, zB, zQ, zS)
    double nucleon_mass_ = 0.;
    std::vector<float> charge_map_;  // G, 9 per x node
    std::size_t grid_size_ = 0;

    std::vector<std::vector<float>> eos_;  // T, P/e, muB, muQ, muS
    std::vector<std::vector<float>> dfCoeffs_;

    enum { kStencil = 256 };  // 4 nodes per axis

    //! the interpolation stencil around a point: nodes and weights, and
    //! the stencil entries of the 16 corners of the cell
    struct Cell {
        std::array<std::size_t, kStencil> index;
        std::array<double, kStencil> weight;
        std::array<int, 16> corner;
    };

    std::vector<std::vector<float>> read_table(
        const std::string &filepath, std::size_t blocks, bool set_grid);
    [[noreturn]] void invalid_table(
        const std::string &filepath, const std::string &reason);

    void locate(
        double e, double rhob, double rhoq, double rhos, Cell &cell) const;
    static double interpolate(const std::vector<float> &data, const Cell &cell);
    void thermal_variables(
        const Cell &cell, double e, std::vector<float> &thermalVec) const;
    void deltaf_coefficients(
        const Cell &cell, std::vector<double> &deltafVec) const;

    pretty_ostream messenger;

  public:
    EOS_4D();
    ~EOS_4D();

    //! reads table_path/EOS_tables/HRG4D-<list_name>.bin
    void initialize_eos(
        const std::string &table_path, const std::string &list_name);
    //! reads table_path/deltaf_tables/<folder>/HRG4D_22mom_deltafCoeff.bin
    //! (dfType 0) or HRG4D_CE_deltafCoeff.bin (dfType 1). Call
    //! initialize_eos first: the grids must agree.
    void initialize_dfCoeffs(
        const std::string &table_path, const std::string &folder,
        const int dfType);

    // e in GeV/fm^3 and the densities in 1/fm^3. T and mu are returned in
    // GeV and P in GeV/fm^3.
    double get_temperature(
        double e, double rhob, double rhoq = 0.0, double rhos = 0.0) const;
    double get_muB(
        double e, double rhob, double rhoq = 0.0, double rhos = 0.0) const;
    double get_muS(
        double e, double rhob, double rhoq = 0.0, double rhos = 0.0) const;
    double get_muQ(
        double e, double rhob, double rhoq = 0.0, double rhos = 0.0) const;
    double get_pressure(
        double e, double rhob, double rhoq = 0.0, double rhos = 0.0) const;

    //! thermalVec = {P, T, muB, muS, muQ}
    void getThermalVariables(
        const double epsilon, const double rhob, const double rhoq,
        const double rhos, std::vector<float> &thermalVec) const;
    void getDeltafCoeffs(
        const double epsilon, const double rhob, const double rhoq,
        const double rhos, std::vector<double> &deltafVec) const;

    //! getThermalVariables and getDeltafCoeffs in one lookup. deltafVec is
    //! left empty when no delta f coefficients were read. Thread safe.
    void getThermalVariablesAndDeltafCoeffs(
        const double epsilon, const double rhob, const double rhoq,
        const double rhos, std::vector<float> &thermalVec,
        std::vector<double> &deltafVec) const;
};

#endif  // SRC_EOS_4D_H_
