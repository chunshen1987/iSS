// Copyright 2018 @ Chun Shen

#include "eos_4D.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>

namespace {

const float kTableVersion = 3.f;

//! Weights of the nodes base, ..., base + 3 at s, the position relative to
//! node base + 1: the Catmull-Rom cubic for s in [0, 1], and in the edge
//! cells (s in [-1, 0) or (1, 2]) the cubic through the 4 nodes.
void cubic_weights(double s, double w[4]) {
    if (s >= 0. && s <= 1.) {
        const double s2 = s * s;
        const double s3 = s2 * s;
        w[0] = -0.5 * s3 + s2 - 0.5 * s;
        w[1] = 1.5 * s3 - 2.5 * s2 + 1.;
        w[2] = -1.5 * s3 + 2. * s2 + 0.5 * s;
        w[3] = 0.5 * s3 - 0.5 * s2;
    } else {
        const double x = s + 1.;
        w[0] = -(x - 1.) * (x - 2.) * (x - 3.) / 6.;
        w[1] = x * (x - 2.) * (x - 3.) / 2.;
        w[2] = -x * (x - 1.) * (x - 3.) / 2.;
        w[3] = x * (x - 1.) * (x - 2.) / 6.;
    }
}

}  // namespace

EOS_4D::EOS_4D() {}

EOS_4D::~EOS_4D() {}

void EOS_4D::invalid_table(
    const std::string &filepath, const std::string &reason) {
    messenger << "Invalid 4D table " << filepath << ": " << reason;
    messenger.flush("error");
    std::exit(1);
}

//! Reads a table with the given number of blocks. With set_grid, its
//! header defines the grid; otherwise the header must match the grid
//! (apart from the number of blocks).
std::vector<std::vector<float>> EOS_4D::read_table(
    const std::string &filepath, std::size_t blocks, bool set_grid) {
    std::ifstream input(filepath, std::ios::binary);
    if (!input.is_open()) invalid_table(filepath, "cannot open file");

    Header header;
    if (!input.read(
            reinterpret_cast<char *>(header.data()),
            header.size() * sizeof(float))) {
        invalid_table(filepath, "truncated header");
    }
    if (header[0] != kTableVersion) {
        invalid_table(
            filepath, "not an HRG4D table of version 3 (regenerate it with "
                      "HadronResonanceGas)");
    }
    if (header[3] != static_cast<float>(blocks)) {
        invalid_table(
            filepath, "expected " + std::to_string(blocks) + " blocks");
    }

    if (set_grid) {
        if (!std::isfinite(header[1]) || header[1] <= 0.f) {
            invalid_table(filepath, "invalid nucleon mass");
        }
        std::size_t size = 1;
        for (int axis = 0; axis < 4; ++axis) {
            const float origin = header[4 + axis];
            const float spacing = header[8 + axis];
            const double count = header[12 + axis];
            if (!std::isfinite(origin) || !std::isfinite(spacing)
                || spacing <= 0. || !std::isfinite(count) || count < 4.
                || count > std::numeric_limits<int>::max()
                || count != std::floor(count)) {
                invalid_table(
                    filepath, "invalid grid origin, spacing or dimension");
            }
            const auto dimension = static_cast<std::size_t>(count);
            if (size > std::numeric_limits<int>::max() / dimension) {
                invalid_table(filepath, "grid is too large to index");
            }
            size *= dimension;
            origin_[axis] = origin;
            spacing_[axis] = spacing;
            count_[axis] = static_cast<int>(count);
        }
        if (header[2] != header[12]) {
            invalid_table(filepath, "charge maps do not match the e grid");
        }
        header_ = header;
        nucleon_mass_ = header[1];
        grid_size_ = size;
    } else {
        Header expected = header_;
        expected[3] = header[3];
        if (header != expected) {
            invalid_table(filepath, "grid differs from the EoS table");
        }
    }

    std::vector<float> charge_map(9 * static_cast<std::size_t>(count_[0]));
    if (!input.read(
            reinterpret_cast<char *>(charge_map.data()),
            charge_map.size() * sizeof(float))) {
        invalid_table(filepath, "truncated charge maps");
    }
    for (const float g : charge_map) {
        if (!std::isfinite(g)) invalid_table(filepath, "invalid charge map");
    }
    if (set_grid) {
        charge_map_ = charge_map;
    } else if (charge_map != charge_map_) {
        invalid_table(filepath, "grid differs from the EoS table");
    }

    const std::streamoff start = input.tellg();
    input.seekg(0, std::ios::end);
    const std::streamoff end = input.tellg();
    const auto expected_bytes =
        static_cast<std::uintmax_t>(grid_size_) * blocks * sizeof(float);
    if (start < 0 || end < start) {
        invalid_table(filepath, "cannot determine payload size");
    }
    const auto actual_bytes = static_cast<std::uintmax_t>(end - start);
    if (actual_bytes != expected_bytes) {
        invalid_table(
            filepath, "expected " + std::to_string(expected_bytes)
                          + " payload bytes, found "
                          + std::to_string(actual_bytes));
    }
    input.seekg(start);

    std::vector<std::vector<float>> data(
        blocks, std::vector<float>(grid_size_));
    for (auto &block : data) {
        if (!input.read(
                reinterpret_cast<char *>(block.data()),
                block.size() * sizeof(float))) {
            invalid_table(filepath, "cannot read payload");
        }
    }
    return data;
}

void EOS_4D::initialize_eos(
    const std::string &table_path, const std::string &list_name) {
    const std::string filepath =
        table_path + "/EOS_tables/HRG4D-" + list_name + ".bin";
    messenger << "Read in 4D EOS from " << filepath;
    messenger.flush("info");
    eos_ = read_table(filepath, 5, true);
    dfCoeffs_.clear();
    messenger.info("Done reading EOS.");
}

void EOS_4D::initialize_dfCoeffs(
    const std::string &table_path, const std::string &folder,
    const int dfType) {
    if (grid_size_ == 0) {
        messenger.error("initialize_dfCoeffs needs the 4D EoS table first");
        std::exit(1);
    }
    const std::string filepath =
        table_path + "/deltaf_tables/" + folder
        + (dfType == 1 ? "/HRG4D_CE_deltafCoeff.bin"
                       : "/HRG4D_22mom_deltafCoeff.bin");
    messenger << "Read in deltaf Coeffs for EoS 4D from " << filepath;
    messenger.flush("info");
    dfCoeffs_ = read_table(filepath, dfType == 1 ? 3 : 6, false);
    messenger.info("Done reading deltaf Coeffs.");
}

void EOS_4D::locate(
    double e, double rhob, double rhoq, double rhos, Cell &cell) const {
    // the grid variables; a non-positive e maps to the lowest e
    const double e_pos = std::max(e, 1e-30);
    const double x = std::log(e_pos);
    // G at x, linear between the e nodes and constant beyond them
    double x_position = (x - origin_[0]) / spacing_[0];
    if (!(x_position > 0.)) x_position = 0.;
    if (x_position > count_[0] - 1) x_position = count_[0] - 1;
    const int ix = std::min(static_cast<int>(x_position), count_[0] - 2);
    const double t = x_position - ix;
    const float *g0 = &charge_map_[9 * static_cast<std::size_t>(ix)];
    const float *g1 = g0 + 9;
    const double scale = nucleon_mass_ / e_pos;
    const double y[3] = {scale * rhob, scale * rhoq, scale * rhos};
    double u[4] = {x, 0., 0., 0.};
    for (int b = 0; b < 3; ++b) {
        for (int a = 0; a < 3; ++a) {
            u[1 + b] += y[a] * ((1. - t) * g0[3 * a + b] + t * g1[3 * a + b]);
        }
    }

    // the 4 nodes around the point on each axis, their cubic weights, the
    // linear weights and the stencil positions of the cell's 2 nodes
    int base[4];
    int inner[4];
    double w[4][4];
    double wl[4][4] = {};
    for (int axis = 0; axis < 4; ++axis) {
        double position = (u[axis] - origin_[axis]) / spacing_[axis];
        // clamp to the table, also catching NaN, before the cast
        if (!(position > 0.)) position = 0.;
        const double last = count_[axis] - 1;
        if (position > last) position = last;
        const int lower =
            std::min(static_cast<int>(position), count_[axis] - 2);
        base[axis] = std::max(0, std::min(lower - 1, count_[axis] - 4));
        cubic_weights(position - base[axis] - 1, w[axis]);
        inner[axis] = lower - base[axis];
        wl[axis][inner[axis]] = 1. - (position - lower);
        wl[axis][inner[axis] + 1] = position - lower;
    }

    // index = ((ix*NzS + iS)*NzQ + iQ)*NzB + iB; the stencil entry
    // n = ((a0*4 + a3)*4 + a2)*4 + a1
    int n = 0;
    for (int a0 = 0; a0 < 4; ++a0) {
        for (int a3 = 0; a3 < 4; ++a3) {
            const double w03 = w[0][a0] * w[3][a3];
            const std::size_t row03 =
                static_cast<std::size_t>(base[0] + a0) * count_[3]
                + base[3] + a3;
            for (int a2 = 0; a2 < 4; ++a2) {
                const double w023 = w03 * w[2][a2];
                const std::size_t row =
                    (row03 * count_[2] + base[2] + a2) * count_[1] + base[1];
                for (int a1 = 0; a1 < 4; ++a1, ++n) {
                    cell.index[n] = row + a1;
                    cell.weight[n] = w023 * w[1][a1];
                }
            }
        }
    }
    for (int corner = 0; corner < 16; ++corner) {
        const int a0 = inner[0] + (corner & 1);
        const int a1 = inner[1] + ((corner >> 1) & 1);
        const int a2 = inner[2] + ((corner >> 2) & 1);
        const int a3 = inner[3] + ((corner >> 3) & 1);
        cell.corner[corner] = ((a0 * 4 + a3) * 4 + a2) * 4 + a1;
    }

    // fall back to linear weights where the cubic overshoots
    for (const auto &block : eos_) {
        const double value = interpolate(block, cell);
        float low = block[cell.index[cell.corner[0]]];
        float high = low;
        for (int corner = 1; corner < 16; ++corner) {
            const float node = block[cell.index[cell.corner[corner]]];
            low = std::min(low, node);
            high = std::max(high, node);
        }
        if (value < low || value > high) {
            n = 0;
            for (int a0 = 0; a0 < 4; ++a0) {
                for (int a3 = 0; a3 < 4; ++a3) {
                    for (int a2 = 0; a2 < 4; ++a2) {
                        for (int a1 = 0; a1 < 4; ++a1, ++n) {
                            cell.weight[n] = wl[0][a0] * wl[3][a3]
                                             * wl[2][a2] * wl[1][a1];
                        }
                    }
                }
            }
            break;
        }
    }
}

double EOS_4D::interpolate(const std::vector<float> &data, const Cell &cell) {
    double value = 0.;
    for (int n = 0; n < kStencil; ++n) {
        value += cell.weight[n] * data[cell.index[n]];
    }
    return value;
}

void EOS_4D::thermal_variables(
    const Cell &cell, double e, std::vector<float> &thermalVec) const {
    // {P, T, muB, muS, muQ}; the table holds {T, P/e, muB, muQ, muS}
    thermalVec.resize(5);
    thermalVec[0] = static_cast<float>(
        std::max(1e-15, interpolate(eos_[1], cell) * e));
    thermalVec[1] =
        static_cast<float>(std::max(1e-15, interpolate(eos_[0], cell)));
    thermalVec[2] = interpolate(eos_[2], cell);
    thermalVec[3] = interpolate(eos_[4], cell);
    thermalVec[4] = interpolate(eos_[3], cell);
}

void EOS_4D::deltaf_coefficients(
    const Cell &cell, std::vector<double> &deltafVec) const {
    deltafVec.resize(dfCoeffs_.size());
    for (std::size_t i = 0; i < dfCoeffs_.size(); ++i) {
        deltafVec[i] = interpolate(dfCoeffs_[i], cell);
    }
}

double EOS_4D::get_temperature(
    double e, double rhob, double rhoq, double rhos) const {
    Cell cell;
    locate(e, rhob, rhoq, rhos, cell);
    return std::max(1e-15, interpolate(eos_[0], cell));
}

double EOS_4D::get_pressure(
    double e, double rhob, double rhoq, double rhos) const {
    Cell cell;
    locate(e, rhob, rhoq, rhos, cell);
    return std::max(1e-15, interpolate(eos_[1], cell) * e);
}

double EOS_4D::get_muB(double e, double rhob, double rhoq, double rhos) const {
    Cell cell;
    locate(e, rhob, rhoq, rhos, cell);
    return interpolate(eos_[2], cell);
}

double EOS_4D::get_muQ(double e, double rhob, double rhoq, double rhos) const {
    Cell cell;
    locate(e, rhob, rhoq, rhos, cell);
    return interpolate(eos_[3], cell);
}

double EOS_4D::get_muS(double e, double rhob, double rhoq, double rhos) const {
    Cell cell;
    locate(e, rhob, rhoq, rhos, cell);
    return interpolate(eos_[4], cell);
}

void EOS_4D::getThermalVariables(
    const double epsilon, const double rhob, const double rhoq,
    const double rhos, std::vector<float> &thermalVec) const {
    Cell cell;
    locate(epsilon, rhob, rhoq, rhos, cell);
    thermal_variables(cell, epsilon, thermalVec);
}

void EOS_4D::getDeltafCoeffs(
    const double epsilon, const double rhob, const double rhoq,
    const double rhos, std::vector<double> &deltafVec) const {
    Cell cell;
    locate(epsilon, rhob, rhoq, rhos, cell);
    deltaf_coefficients(cell, deltafVec);
}

void EOS_4D::getThermalVariablesAndDeltafCoeffs(
    const double epsilon, const double rhob, const double rhoq,
    const double rhos, std::vector<float> &thermalVec,
    std::vector<double> &deltafVec) const {
    Cell cell;
    locate(epsilon, rhob, rhoq, rhos, cell);
    thermal_variables(cell, epsilon, thermalVec);
    deltaf_coefficients(cell, deltafVec);
}
