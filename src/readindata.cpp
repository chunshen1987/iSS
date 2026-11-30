// Copyright @ 2012 Chun Shen and Zhi Qiu
#include "readindata.h"

#include <stdlib.h>

#include <array>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "ParameterReader.h"
#include "Table.h"
#include "arsenal.h"
#include "data_struct.h"

using iSS_data::hbarC;
using iSS_data::Vec4;
using std::cout;
using std::endl;
using std::ostringstream;
using std::string;

namespace {
constexpr int legacy_music_cell_columns = 34;
constexpr int music_cell_columns = 36;
constexpr int music_vorticity_columns = 38;
}  // namespace

read_FOdata::read_FOdata(
    ParameterReader *paraRdr_in, string path, string table_path,
    string particle_table_path)
    : path_(path),
      table_path_(table_path),
      particle_table_path_(particle_table_path) {
    paraRdr = paraRdr_in;

    mode = paraRdr->getVal("hydro_mode");
    const double sampling_mode =
        paraRdr->exist("MC_sampling") ? paraRdr->getVal("MC_sampling") : 0.;
    keep_negative_flux_ = sampling_mode != 4
                          && (sampling_mode == 3
                              || (paraRdr->exist("calculate_vn")
                                  && paraRdr->getVal("calculate_vn") == 1));
    turn_on_bulk = paraRdr->getVal("turn_on_bulk");
    turn_on_rhob = paraRdr->getVal("turn_on_rhob");
    turn_on_diff = paraRdr->getVal("turn_on_diff");
    surface_in_binary_ = true;
    include_vorticity_ = false;

    if (paraRdr->getVal("quantum_statistics") == 1) {
        quantum_statistics_ = true;
    } else {
        quantum_statistics_ = false;
    }

    iEOS_MUSIC_ = 0;
    if (mode == 1 || mode == 2) {
        // determine read in format in surface.dat from MUSIC simulation
        messager.info("read in hyper-surface from MUSIC simulations ...");
        ostringstream config_file;
        config_file << path_ << "/music_input";
        std::ifstream configuration(config_file.str().c_str());
        if (!configuration.is_open()) {
            messager << "read_FOdata::read_FOdata: "
                     << "can not find configuration file " << config_file.str();
            messager.flush("error");
            exit(1);
        }
        string line;
        while (std::getline(configuration, line)) {
            std::stringstream ss(line);
            string temp_name;
            if (!(ss >> temp_name)) continue;
            if (temp_name == "Include_Bulk_Visc_Yes_1_No_0") {
                ss >> turn_on_bulk;
            }
            if (temp_name == "Include_Rhob_Yes_1_No_0") {
                ss >> turn_on_rhob;
            }
            if (temp_name == "turn_on_baryon_diffusion") {
                ss >> turn_on_diff;
            }
            if (temp_name == "freeze_surface_in_binary") {
                int flag;
                if (ss >> flag) surface_in_binary_ = flag == 1;
            }
            if (temp_name == "output_vorticity") {
                int flag;
                if (ss >> flag) include_vorticity_ = flag == 1;
            }
            if (temp_name == "EOS_to_use") {
                ss >> iEOS_MUSIC_;
            }
        }
        configuration.close();
        if (surface_in_binary_)
            messager.info("the hyper-surface surface is in the binary format.");
        if (turn_on_bulk == 1)
            messager.info("the hyper-surface includes bulk viscosity.");
        if (turn_on_rhob == 1)
            messager.info("the hyper-surface includes net baryon density.");
        if (turn_on_diff == 1)
            messager.info("the hyper-surface includes baryon diffusion.");
        if (include_vorticity_ && !surface_in_binary_) {
            // only the binary readers fill vorticity_arr
            messager.warning(
                "vorticity arrays are only read from binary "
                "hyper-surfaces; ignoring output_vorticity.");
            include_vorticity_ = false;
        }
        if (include_vorticity_)
            messager.info("the hyper-surface includes vorticity arrays.");
    }
    paraRdr->setVal("iEOS_MUSIC", iEOS_MUSIC_);

    if (paraRdr->getVal("calculate_polarization", 0) == 1
        && !include_vorticity_) {
        messager.error("The surface does not contains vorticity arrays!");
        messager.error("Can not compute the spin polarization!");
        paraRdr->setVal("calculate_polarization", 0);
    }

    fluid_cell_size = music_cell_columns;
    if (include_vorticity_) fluid_cell_size += music_vorticity_columns;

    n_eta_skip = 0;
    const int afterburner_id = paraRdr->getVal("afterburner_type");
    if (afterburner_id == 1) {
        afterburner_type_ = AfterburnerType::UrQMD;
    } else if (afterburner_id == 2) {
        afterburner_type_ = AfterburnerType::SMASH;
    } else if (afterburner_id == 3) {
        afterburner_type_ = AfterburnerType::JAM;
    } else {
        afterburner_type_ = AfterburnerType::PDG_Decay;
    }
    const bool using_jam = afterburner_type_ == AfterburnerType::JAM;
    if ((iEOS_MUSIC_ == 9 && afterburner_type_ != AfterburnerType::UrQMD)
        || (iEOS_MUSIC_ == 91 && afterburner_type_ != AfterburnerType::SMASH)) {
        messager << "EOS_to_use = " << iEOS_MUSIC_ << " uses the "
                 << (iEOS_MUSIC_ == 9 ? "UrQMD" : "SMASH")
                 << " hadron gas. Keeping afterburner_type = " << afterburner_id;
        if (using_jam) {
            messager << ".";
        } else {
            messager << " and enabling regulateEOS = 1.";
            paraRdr->setVal("regulateEOS", 1);
        }
        messager.flush("warning");
    }
    if (using_jam) {
        if (paraRdr->getVal("regulateEOS", 0) != 0) {
            messager.warning(
                "JAM HRG EOS tables are unavailable. Using regulateEOS = 0.");
        }
        paraRdr->setVal("regulateEOS", 0);
    }

    // only these EoS have a matching HRG table to regulate T and mu with:
    // 9, 91 (mu = 0), 12 (NEoS-B), 14 (NEoS-BQS) and 20 (4D NEoS)
    const bool eos_has_HRG_table =
        (iEOS_MUSIC_ == 9 || iEOS_MUSIC_ == 91 || iEOS_MUSIC_ == 12
         || iEOS_MUSIC_ == 14 || iEOS_MUSIC_ == 20);
    if (paraRdr->getVal("regulateEOS", 0) == 1 && !eos_has_HRG_table) {
        messager << "regulateEOS = 1 is not supported for EOS_to_use = "
                 << iEOS_MUSIC_ << "; the surface is used as it is.";
        messager.flush("warning");
    }
    if (paraRdr->getVal("regulateEOS", 0) == 1 && eos_has_HRG_table) {
        regulateEOS_ = true;
        if (iEOS_MUSIC_ == 20) {
            if (afterburner_type_ != AfterburnerType::UrQMD) {
                messager << "EOS_to_use = 20 with regulateEOS = 1 has only "
                         << "UrQMD tables. Set afterburner_type = 1 or "
                         << "regulateEOS = 0.";
                messager.flush("error");
                exit(1);
            }
            eos_4d_.initialize_eos(table_path_);
            if (paraRdr->exist("MC_sampling")
                && paraRdr->getVal("MC_sampling") == 4
                && paraRdr->getVal("deltaf_max_ratio", 1.) > 0.
                && (paraRdr->getVal("include_deltaf_shear", 1) != 0
                    || paraRdr->getVal("include_deltaf_bulk", 1) != 0)) {
                const int deltaf_kind = paraRdr->getVal("bulk_deltaf_kind", 20);
                if (deltaf_kind == 21) {
                    eos_4d_.initialize_dfCoeffs(table_path_, 1);
                } else if (deltaf_kind == 20) {
                    eos_4d_.initialize_dfCoeffs(table_path_, 0);
                }
            }
        } else {
            read_in_HRG_EOS();
        }
    } else {
        regulateEOS_ = false;
    }
}

int read_FOdata::get_number_of_freezeout_cells(std::string surfaceFilename) {
    int number_of_cells = 0;
    if (mode == 0) {  // outputs from VISH2+1
        ostringstream decdatfile;
        decdatfile << path_ << "/decdat2.dat";
        Table block_file(decdatfile.str().c_str());
        number_of_cells = block_file.getNumberOfRows();
    } else if (mode == 1) {  // outputs from MUSIC boost-invariant
        ostringstream surface_file;
        surface_file << path_ << "/" << surfaceFilename;
        if (surface_in_binary_) {
            number_of_cells =
                get_number_of_lines_of_binary_surface_file(surface_file.str());
            n_eta_skip = 1;
        } else {
            // Count cells on the first eta slice without assuming every row
            // has the same width. The text reader validates the full records.
            std::ifstream surface(surface_file.str());
            string line;
            double eta_target = 0.;
            int number_of_rows = 0;
            while (std::getline(surface, line)) {
                std::istringstream row(line);
                double tau, x, y, eta;
                if (!(row >> tau >> x >> y >> eta)) continue;
                if (number_of_rows == 0) eta_target = eta;
                if (eta == eta_target) number_of_cells++;
                number_of_rows++;
            }
            if (number_of_cells > 0) {
                n_eta_skip = number_of_rows / number_of_cells;
            }
        }
    } else if (mode == 2) {  // outputs from MUSIC full (3+1)-d
        int number_of_lines = 0;
        ostringstream surface_filename;
        surface_filename << path_ << "/" << surfaceFilename;
        if (surface_in_binary_) {
            number_of_cells = get_number_of_lines_of_binary_surface_file(
                surface_filename.str());
        } else {
            std::string temp_line;
            std::ifstream surface_file(surface_filename.str().c_str());
            while (std::getline(surface_file, temp_line)) {
                ++number_of_lines;
            }
            surface_file.close();
            number_of_cells = number_of_lines;
        }
    } else if (mode == 10) {  // outputs from hydro analysis
        ostringstream surface_file;
        surface_file << path_ << "/hyper_surface_2+1d.dat";
        Table block_file(surface_file.str().c_str());
        number_of_cells = block_file.getNumberOfRows();
    }
    return (number_of_cells);
}

int read_FOdata::get_number_of_lines_of_binary_surface_file(string filename) {
    const double declared_columns =
        paraRdr->exist("music_binary_surface_columns")
            ? paraRdr->getVal("music_binary_surface_columns")
            : 0;
    if (declared_columns != 0 && declared_columns != music_cell_columns) {
        messager << "music_binary_surface_columns must be 0 (automatic) or "
                 << music_cell_columns << " (includes nQ and nS)";
        messager.flush("error");
        exit(1);
    }

    std::ifstream surface_file(filename, std::ios::binary | std::ios::ate);
    const std::streamoff size = surface_file.tellg();
    if (size < 0) {
        messager << "Cannot determine the size of MUSIC binary surface "
                 << filename;
        messager.flush("error");
        exit(1);
    }

    const std::streamoff record_bytes = fluid_cell_size * sizeof(float);
    const int legacy_columns =
        legacy_music_cell_columns
        + (include_vorticity_ ? music_vorticity_columns : 0);
    const std::streamoff legacy_record_bytes = legacy_columns * sizeof(float);
    const bool fits_legacy = size > 0 && size % legacy_record_bytes == 0;
    if (size == 0 || size % record_bytes != 0) {
        if (fits_legacy) {
            messager
                << "MUSIC binary surface " << filename << " matches the legacy "
                << legacy_columns
                << "-float record size. Use a surface written with nQ and nS.";
        } else {
            messager << "Invalid MUSIC binary surface " << filename << ": "
                     << size << " bytes, expected whole " << record_bytes
                     << "-byte records (" << fluid_cell_size << " floats)";
        }
        messager.flush("error");
        exit(1);
    }
    if (fits_legacy && declared_columns == 0) {
        messager << "Ambiguous MUSIC binary surface " << filename << ": "
                 << size << " bytes fit both " << legacy_columns << "- and "
                 << fluid_cell_size << "-float records. Set "
                 << "music_binary_surface_columns = " << music_cell_columns
                 << " only if the surface was written with nQ and nS.";
        messager.flush("error");
        exit(1);
    }
    const std::streamoff number_of_cells = size / record_bytes;
    if (number_of_cells > std::numeric_limits<int>::max()) {
        messager << "Too many cells in MUSIC binary surface " << filename
                 << ": " << number_of_cells;
        messager.flush("error");
        exit(1);
    }
    return static_cast<int>(number_of_cells);
}

void read_FOdata::read_in_freeze_out_data(
    std::vector<FO_surf> &surf_ptr, std::string surface_filename) {
    int ncells = get_number_of_freezeout_cells(surface_filename);
    messager << "total number of cells: " << ncells;
    messager.flush("info");
    if (mode == 0)  // VISH2+1 outputs
        read_FOsurfdat_VISH2p1(surf_ptr);
    else if (mode == 1)  // MUSIC boost invariant outputs
        read_FOsurfdat_MUSIC_boost_invariant(surf_ptr, surface_filename);
    else if (mode == 2)  // MUSIC full (3+1)-d outputs
        read_FOsurfdat_MUSIC(surf_ptr, surface_filename);
    else if (mode == 10)  // MUSIC boost invariant outputs
        read_FOsurfdat_hydro_analysis_boost_invariant(surf_ptr);
    regulate_surface_cells(surf_ptr);
}

void read_FOdata::read_in_chemical_potentials(
    std::vector<FO_surf> &surf_ptr, std::vector<particle_info> &particle_ptr) {
    int Nparticle = 0;
    int N_stableparticle = 0;
    Table mu_table;
    if (mode == 0) {  // VISH2+1 output
        std::ifstream particletable(table_path_ + "/EOS_particletable.dat");
        particletable >> N_stableparticle;
        particletable.close();
    } else if (mode == 1 || mode == 2) {  // music output
        // determine the type of the EOS
        ostringstream config_file;
        config_file << path_ << "/music_input";
        std::ifstream configuration(config_file.str().c_str());
        string temp1;
        string temp_name;
        while (!configuration.eof()) {
            getline(configuration, temp1);
            std::stringstream ss(temp1);
            ss >> temp_name;
            if (temp_name == "EOS_to_use") {
                ss >> iEOS_MUSIC_;
                break;
            }
        }
        configuration.close();
        std::ifstream particletable;
        if (iEOS_MUSIC_ <= 2) {  // ideal-gas, EOS-Q, and s95p-v1
            N_stableparticle = 0;
        } else if (iEOS_MUSIC_ == 3) {  // s95p-v1-PCE150
            particletable.open(
                table_path_
                + "/EOS_tables/s95p-v1-PCE150/EOS_particletable.dat");
            particletable >> N_stableparticle;
            particletable.close();
        } else if (iEOS_MUSIC_ == 4) {  // s95p-v1-PCE155
            particletable.open(
                table_path_
                + "/EOS_tables/s95p-v1-PCE155/EOS_particletable.dat");
            particletable >> N_stableparticle;
            particletable.close();
        } else if (iEOS_MUSIC_ == 5) {  // s95p-v1-PCE160
            particletable.open(
                table_path_
                + "/EOS_tables/s95p-v1-PCE160/EOS_particletable.dat");
            particletable >> N_stableparticle;
            particletable.close();
        } else if (iEOS_MUSIC_ == 6) {  // s95p-v0-PCE165
            particletable.open(
                table_path_
                + "/EOS_tables/s95p-v0-PCE165/EOS_particletable.dat");
            particletable >> N_stableparticle;
            particletable.close();
        } else if (iEOS_MUSIC_ == 7) {  // s95p-v1.2 for UrQMD
            N_stableparticle = 0;
        } else if (iEOS_MUSIC_ == 8) {  // WB
            N_stableparticle = 0;
        } else if (iEOS_MUSIC_ == 9) {  // hotQCD + HRG(UrQMD)
            N_stableparticle = 0;
        } else if (iEOS_MUSIC_ == 91) {  // hotQCD + HRG(SMASH)
            N_stableparticle = 0;
        } else if (iEOS_MUSIC_ >= 10 && iEOS_MUSIC_ <= 15) {  // NEoS
            N_stableparticle = 0;
        } else if (iEOS_MUSIC_ == 17) {  // BEST
            N_stableparticle = 0;
        } else if (iEOS_MUSIC_ == 20) {  // 4D NEoS (HRG4D)
            N_stableparticle = 0;
        } else if (iEOS_MUSIC_ == 42) {  // EoS Generator
            N_stableparticle = 0;
        } else {
            messager << "invalid iEOS_MUSIC_: " << iEOS_MUSIC_;
            messager.flush("error");
            exit(-1);
        }
    } else if (mode == 10) {  // hydro_analysis output
        std::ifstream particletable(table_path_ + "/EOS_particletable.dat");
        particletable >> N_stableparticle;
        particletable.close();
    }

    // read particle resonance decay table
    Nparticle = read_resonances_list(particle_ptr);
    messager << "total number of particle species: " << Nparticle;
    messager.flush("info");

    if (N_stableparticle > 0) {
        messager.info(" -- EOS is partially chemical equilibrium ");
        flag_PCE_ = 1;
        int FO_length = surf_ptr.size();
        double **particle_mu = new double *[N_stableparticle];
        for (int i = 0; i < N_stableparticle; i++)
            particle_mu[i] = new double[FO_length];

        if (mode == 0) {
            read_decdat_mu(FO_length, N_stableparticle, particle_mu);
        } else if (mode == 1 || mode == 2) {
            read_chemical_potentials_music(
                FO_length, surf_ptr, N_stableparticle, particle_mu);
        }

        calculate_particle_mu_PCE(
            Nparticle, surf_ptr, FO_length, particle_ptr, particle_mu);
        for (int i = 0; i < N_stableparticle; i++) delete[] particle_mu[i];
        delete[] particle_mu;
    } else {
        messager.info(" -- EOS is chemical equilibrium. ");
        flag_PCE_ = 0;
    }
}

void read_FOdata::read_decdat(std::vector<FO_surf> &surf_ptr) {
    double temp, temp_vx, temp_vy;
    cout << " -- Read in information on freeze out surface...";
    ostringstream decdat_stream;
    decdat_stream << path_ << "/decdat2.dat";
    std::ifstream decdat(decdat_stream.str().c_str());
    string input;
    getline(decdat, input, '\n');
    while (!decdat.eof()) {
        std::stringstream ss(input);

        FO_surf surf_elem;

        ss >> surf_elem.tau;
        surf_elem.eta = 0.0;
        surf_elem.cosh_eta = 1.0;
        surf_elem.sinh_eta = 0.0;

        ss >> surf_elem.da0;
        ss >> surf_elem.da1;
        ss >> surf_elem.da2;
        surf_elem.da3 = 0.0;

        ss >> temp_vx;
        ss >> temp_vy;
        surf_elem.u0 = 1. / sqrt(1. - temp_vx * temp_vx - temp_vy * temp_vy);
        surf_elem.u1 = surf_elem.u0 * temp_vx;
        surf_elem.u2 = surf_elem.u0 * temp_vy;
        surf_elem.u3 = 0.0;

        ss >> surf_elem.Edec;
        ss >> surf_elem.Bn;
        surf_elem.Qn = 0.;
        surf_elem.Sn = 0.;
        ss >> surf_elem.Tdec;
        ss >> surf_elem.muB;
        ss >> surf_elem.muS;
        surf_elem.muQ = 0.;
        ss >> surf_elem.Pdec;

        ss >> surf_elem.pi33;
        ss >> surf_elem.pi00;
        ss >> surf_elem.pi01;
        ss >> surf_elem.pi02;
        surf_elem.pi03 = 0.0;
        ss >> surf_elem.pi11;
        ss >> surf_elem.pi12;
        surf_elem.pi13 = 0.0;
        ss >> surf_elem.pi22;
        surf_elem.pi23 = 0.0;

        ss >> temp;
        if (turn_on_bulk == 1)
            surf_elem.bulkPi = temp;
        else
            surf_elem.bulkPi = 0.0;

        surf_elem.qmu0 = 0.0e0;
        surf_elem.qmu1 = 0.0e0;
        surf_elem.qmu2 = 0.0e0;
        surf_elem.qmu3 = 0.0e0;

        surf_ptr.push_back(surf_elem);
        getline(decdat, input, '\n');
    }
    decdat.close();
    cout << "done" << endl;
}

void read_FOdata::read_surfdat(std::vector<FO_surf> &surf_ptr) {
    cout << " -- Read spatial positions of freeze out surface...";
    ostringstream surfdat_stream;
    double dummy;
    char rest_dummy[512];
    surfdat_stream << path_ << "/surface.dat";
    std::ifstream surfdat(surfdat_stream.str().c_str());
    for (auto &surf_i : surf_ptr) {
        surfdat >> dummy >> dummy;
        surfdat >> surf_i.xpt;
        surfdat >> surf_i.ypt;
        surfdat.getline(rest_dummy, 512);
    }
    surfdat.close();
    cout << "done" << endl;
}

void read_FOdata::read_FOsurfdat_VISH2p1(std::vector<FO_surf> &surf_ptr) {
    cout << " -- Loading the decoupling data from VISH2+1 ...." << endl;
    // read the data arrays for the decoupling information
    read_decdat(surf_ptr);
    // read the positions of the freeze out surface
    read_surfdat(surf_ptr);
}

bool read_FOdata::read_MUSIC_text_cell(
    std::istream &surface, const string &filename, long &line_number,
    FO_surf &cell) {
    const bool has_bulk = turn_on_bulk == 1;
    const bool has_baryon = turn_on_rhob == 1;
    const bool has_charges = has_baryon && iEOS_MUSIC_ == 20;
    const bool has_diffusion = turn_on_diff == 1;
    const int expected_columns =
        (28 + has_bulk + has_baryon + 2 * has_charges + 4 * has_diffusion);

    string line;
    while (std::getline(surface, line)) {
        ++line_number;
        if (line.find_first_not_of(" \t\r\n\f\v") == string::npos) continue;

        std::istringstream row(line);
        std::array<double, 36> values;
        int column = 0;
        for (; column < expected_columns; ++column) {
            if (!(row >> values[column])) break;
            const int next = row.peek();
            if (next != std::char_traits<char>::eof() && !std::isspace(next))
                break;
        }
        // A value ending at EOF is valid, including when the file has no
        // newline after the last cell.
        if (!row.eof()) row >> std::ws;
        if (column != expected_columns || !row.eof()) {
            messager << "Invalid MUSIC text surface " << filename << " at line "
                     << line_number << ": expected " << expected_columns
                     << " numeric columns";
            if (has_charges) {
                messager << " (EOS_to_use = 20 requires nQ and nS after nB)";
            }
            messager.flush("error");
            exit(1);
        }

        cell.tau = values[0];
        cell.xpt = values[1];
        cell.ypt = values[2];
        cell.eta = values[3];
        cell.cosh_eta = cosh(cell.eta);
        cell.sinh_eta = sinh(cell.eta);
        cell.da0 = values[4];
        cell.da1 = values[5];
        cell.da2 = values[6];
        cell.da3 = values[7];
        cell.u0 = values[8];
        cell.u1 = values[9];
        cell.u2 = values[10];
        cell.u3 = values[11];

        cell.Edec = values[12] * hbarC;
        cell.Tdec = values[13] * hbarC;
        cell.muB = values[14] * hbarC;
        cell.muS = values[15] * hbarC;
        cell.muQ = values[16] * hbarC;
        cell.Pdec = values[17] * cell.Tdec - cell.Edec;

        cell.pi00 = values[18] * hbarC;
        cell.pi01 = values[19] * hbarC;
        cell.pi02 = values[20] * hbarC;
        cell.pi03 = values[21] * hbarC;
        cell.pi11 = values[22] * hbarC;
        cell.pi12 = values[23] * hbarC;
        cell.pi13 = values[24] * hbarC;
        cell.pi22 = values[25] * hbarC;
        cell.pi23 = values[26] * hbarC;
        cell.pi33 = values[27] * hbarC;

        column = 28;
        cell.bulkPi = has_bulk ? values[column++] * hbarC : 0.;
        cell.Bn = has_baryon ? values[column++] : 0.;
        cell.Qn = has_charges ? values[column++] : 0.;
        cell.Sn = has_charges ? values[column++] : 0.;
        cell.qmu0 = has_diffusion ? values[column++] : 0.;
        cell.qmu1 = has_diffusion ? values[column++] : 0.;
        cell.qmu2 = has_diffusion ? values[column++] : 0.;
        cell.qmu3 = has_diffusion ? values[column] : 0.;
        return true;
    }
    if (!surface.eof()) {
        messager << "Error reading MUSIC text surface " << filename
                 << " after line " << line_number;
        messager.flush("error");
        exit(1);
    }
    return false;
}

void read_FOdata::read_FOsurfdat_MUSIC_boost_invariant(
    std::vector<FO_surf> &surf_ptr, std::string surface_filename) {
    cout << " -- Read spatial positions of freeze out surface from MUSIC "
         << "(boost-invariant) ...";
    ostringstream surfdat_stream;
    surfdat_stream << path_ << "/" << surface_filename;
    const string filename = surfdat_stream.str();
    std::ifstream surfdat;
    if (surface_in_binary_) {
        surfdat.open(filename, std::ios::binary);
    } else {
        surfdat.open(filename);
    }
    if (!surfdat.good()) {
        cout << "[Error] Surface file is not found! " << filename << endl;
        exit(1);
    }
    long n_negative_flux = 0;
    double flux_total = 0., flux_negative = 0.;
    long line_number = 0;
    std::vector<float> array_loc(surface_in_binary_ ? fluid_cell_size : 0);
    while (true) {
        FO_surf surf_elem;
        if (surface_in_binary_) {
            if (!surfdat.read(
                    reinterpret_cast<char *>(array_loc.data()),
                    array_loc.size() * sizeof(float)))
                break;
            surf_elem.tau = array_loc[0];
            surf_elem.xpt = array_loc[1];
            surf_elem.ypt = array_loc[2];
            surf_elem.eta = 0.0;
            surf_elem.cosh_eta = 1.0;
            surf_elem.sinh_eta = 0.0;
            surf_elem.da0 = array_loc[4];
            surf_elem.da1 = array_loc[5];
            surf_elem.da2 = array_loc[6];
            surf_elem.da3 = 0.0;
            surf_elem.u0 = array_loc[8];
            surf_elem.u1 = array_loc[9];
            surf_elem.u2 = array_loc[10];
            surf_elem.u3 = array_loc[11];

            surf_elem.Edec = array_loc[12] * hbarC;
            surf_elem.Tdec = array_loc[13] * hbarC;
            surf_elem.muB = array_loc[14] * hbarC;
            surf_elem.muS = array_loc[15] * hbarC;
            surf_elem.muQ = array_loc[16] * hbarC;
            surf_elem.Pdec = array_loc[17] * surf_elem.Tdec - surf_elem.Edec;

            surf_elem.pi00 = array_loc[18] * hbarC;  // GeV/fm^3
            surf_elem.pi01 = array_loc[19] * hbarC;  // GeV/fm^3
            surf_elem.pi02 = array_loc[20] * hbarC;  // GeV/fm^3
            surf_elem.pi03 = array_loc[21] * hbarC;  // GeV/fm^3
            surf_elem.pi11 = array_loc[22] * hbarC;  // GeV/fm^3
            surf_elem.pi12 = array_loc[23] * hbarC;  // GeV/fm^3
            surf_elem.pi13 = array_loc[24] * hbarC;  // GeV/fm^3
            surf_elem.pi22 = array_loc[25] * hbarC;  // GeV/fm^3
            surf_elem.pi23 = array_loc[26] * hbarC;  // GeV/fm^3
            surf_elem.pi33 = array_loc[27] * hbarC;  // GeV/fm^3

            surf_elem.bulkPi = array_loc[28] * hbarC;  // GeV/fm^3

            surf_elem.Bn = array_loc[29];  // 1/fm^3
            surf_elem.Qn = array_loc[30];  // 1/fm^3
            surf_elem.Sn = array_loc[31];  // 1/fm^3
            surf_elem.qmu0 = array_loc[32];
            surf_elem.qmu1 = array_loc[33];
            surf_elem.qmu2 = array_loc[34];
            surf_elem.qmu3 = array_loc[35];
            if (include_vorticity_) {
                for (int ii = 0; ii < 38; ii++)
                    surf_elem.vorticity_arr.push_back(array_loc[36 + ii]);
            }
        } else {
            if (!read_MUSIC_text_cell(
                    surfdat, filename, line_number, surf_elem))
                break;
            surf_elem.eta = 0.;
            surf_elem.cosh_eta = 1.;
            surf_elem.sinh_eta = 0.;
            surf_elem.da3 = 0.;
        }

        const double u_dot_dsigma = iSS_data::surface_flux(surf_elem);
        flux_total += std::abs(u_dot_dsigma);
        if (!keep_negative_flux_ && u_dot_dsigma < 0.) {
            // A sampler cannot draw a negative number of particles.
            n_negative_flux++;
            flux_negative += std::abs(u_dot_dsigma);
            continue;
        }

        if (surf_elem.Tdec > 0.01) {
            surf_ptr.push_back(surf_elem);
        } else {
            cout << "Discard surf elem: T = " << surf_elem.Tdec << " GeV, "
                 << "Edec = " << surf_elem.Edec << " GeV/fm^3, "
                 << "rhoB = " << surf_elem.Bn << " 1/fm^3, "
                 << "muB = " << surf_elem.muB << " GeV. " << endl;
        }
    }
    surfdat.close();
    cout << "done" << endl;
    if (n_negative_flux > 0) {
        messager << "dropped " << n_negative_flux << " cells with u.dsigma < 0 "
                 << "(" << 100. * flux_negative / flux_total
                 << "% of the total |u.dsigma|)";
        messager.flush("warning");
    }
}

void read_FOdata::read_FOsurfdat_hydro_analysis_boost_invariant(
    std::vector<FO_surf> &surf_ptr) {
    cout << " -- Read spatial positions of freeze out surface from "
         << "hydro_analysis (boost-invariant) ...";
    ostringstream surfdat_stream;
    string input;
    double temp_tau, temp_xpt, temp_ypt;
    double temp_vx, temp_vy;
    surfdat_stream << path_ << "/hyper_surface_2+1d.dat";
    std::ifstream surfdat(surfdat_stream.str().c_str());
    getline(surfdat, input, '\n');
    while (!surfdat.eof()) {
        std::stringstream ss(input);
        ss >> temp_tau >> temp_xpt >> temp_ypt;

        FO_surf surf_elem;

        // freeze out position
        surf_elem.tau = temp_tau;
        surf_elem.xpt = temp_xpt;
        surf_elem.ypt = temp_ypt;
        surf_elem.eta = 0.0;
        surf_elem.cosh_eta = 1.0;
        surf_elem.sinh_eta = 0.0;

        // freeze out normal vectors
        ss >> surf_elem.da0;
        ss >> surf_elem.da1;
        ss >> surf_elem.da2;
        surf_elem.da3 = 0.0;

        // thermodynamic quantities at freeze out
        ss >> surf_elem.Tdec;

        // flow velocity
        ss >> temp_vx >> temp_vy;

        surf_elem.u0 = 1. / sqrt(1. - temp_vx * temp_vx - temp_vy * temp_vy);
        surf_elem.u1 = surf_elem.u0 * temp_vx;
        surf_elem.u2 = surf_elem.u0 * temp_vy;
        surf_elem.u3 = 0.0;

        surf_elem.Edec = 0.0;
        surf_elem.muB = 0.0;
        surf_elem.Pdec = 0.0;
        surf_elem.muS = 0.0;
        surf_elem.muQ = 0.0;

        // dissipative quantities at freeze out
        surf_elem.pi00 = 0.0;  // GeV/fm^3
        surf_elem.pi01 = 0.0;
        surf_elem.pi02 = 0.0;
        surf_elem.pi03 = 0.0;
        surf_elem.pi11 = 0.0;
        surf_elem.pi12 = 0.0;
        surf_elem.pi13 = 0.0;
        surf_elem.pi22 = 0.0;
        surf_elem.pi23 = 0.0;
        surf_elem.pi33 = 0.0;

        surf_elem.bulkPi = 0.0;
        surf_elem.Bn = 0.0;
        surf_elem.Qn = 0.0;
        surf_elem.Sn = 0.0;

        surf_elem.qmu0 = 0.0e0;
        surf_elem.qmu1 = 0.0e0;
        surf_elem.qmu2 = 0.0e0;
        surf_elem.qmu3 = 0.0e0;

        surf_ptr.push_back(surf_elem);

        getline(surfdat, input, '\n');
    }
    surfdat.close();

    cout << "done" << endl;
}

void read_FOdata::read_FOsurfdat_MUSIC(
    std::vector<FO_surf> &surf_ptr, std::string surface_filename) {
    cout << " -- Read spatial positions of freeze out surface from MUSIC...";
    ostringstream surfdat_stream;
    surfdat_stream << path_ << "/" << surface_filename;
    const string filename = surfdat_stream.str();
    std::ifstream surfdat;
    if (surface_in_binary_) {
        surfdat.open(filename, std::ios::binary);
    } else {
        surfdat.open(filename);
    }
    if (!surfdat.good()) {
        cout << "[Error] Surface file is not found! " << filename << endl;
        exit(1);
    }
    long n_negative_flux = 0;
    double flux_total = 0., flux_negative = 0.;
    long line_number = 0;
    std::vector<float> array_loc(surface_in_binary_ ? fluid_cell_size : 0);
    while (true) {
        FO_surf surf_elem;
        if (surface_in_binary_) {
            if (!surfdat.read(
                    reinterpret_cast<char *>(array_loc.data()),
                    array_loc.size() * sizeof(float)))
                break;
            surf_elem.tau = array_loc[0];
            surf_elem.xpt = array_loc[1];
            surf_elem.ypt = array_loc[2];
            surf_elem.eta = array_loc[3];
            surf_elem.cosh_eta = cosh(surf_elem.eta);
            surf_elem.sinh_eta = sinh(surf_elem.eta);
            surf_elem.da0 = array_loc[4];
            surf_elem.da1 = array_loc[5];
            surf_elem.da2 = array_loc[6];
            surf_elem.da3 = array_loc[7];
            surf_elem.u0 = array_loc[8];
            surf_elem.u1 = array_loc[9];
            surf_elem.u2 = array_loc[10];
            surf_elem.u3 = array_loc[11];

            surf_elem.Edec = array_loc[12] * hbarC;
            surf_elem.Tdec = array_loc[13] * hbarC;
            surf_elem.muB = array_loc[14] * hbarC;
            surf_elem.muS = array_loc[15] * hbarC;
            surf_elem.muQ = array_loc[16] * hbarC;
            surf_elem.Pdec = array_loc[17] * surf_elem.Tdec - surf_elem.Edec;

            surf_elem.pi00 = array_loc[18] * hbarC;  // GeV/fm^3
            surf_elem.pi01 = array_loc[19] * hbarC;  // GeV/fm^3
            surf_elem.pi02 = array_loc[20] * hbarC;  // GeV/fm^3
            surf_elem.pi03 = array_loc[21] * hbarC;  // GeV/fm^3
            surf_elem.pi11 = array_loc[22] * hbarC;  // GeV/fm^3
            surf_elem.pi12 = array_loc[23] * hbarC;  // GeV/fm^3
            surf_elem.pi13 = array_loc[24] * hbarC;  // GeV/fm^3
            surf_elem.pi22 = array_loc[25] * hbarC;  // GeV/fm^3
            surf_elem.pi23 = array_loc[26] * hbarC;  // GeV/fm^3
            surf_elem.pi33 = array_loc[27] * hbarC;  // GeV/fm^3

            surf_elem.bulkPi = array_loc[28] * hbarC;  // GeV/fm^3

            surf_elem.Bn = array_loc[29];  // 1/fm^3
            surf_elem.Qn = array_loc[30];  // 1/fm^3
            surf_elem.Sn = array_loc[31];  // 1/fm^3
            surf_elem.qmu0 = array_loc[32];
            surf_elem.qmu1 = array_loc[33];
            surf_elem.qmu2 = array_loc[34];
            surf_elem.qmu3 = array_loc[35];
            if (include_vorticity_) {
                for (int ii = 0; ii < 38; ii++)
                    surf_elem.vorticity_arr.push_back(array_loc[36 + ii]);
            }
        } else {
            if (!read_MUSIC_text_cell(
                    surfdat, filename, line_number, surf_elem))
                break;
        }

        const double u_dot_dsigma = iSS_data::surface_flux(surf_elem);
        flux_total += std::abs(u_dot_dsigma);
        if (!keep_negative_flux_ && u_dot_dsigma < 0.) {
            // A sampler cannot draw a negative number of particles.
            n_negative_flux++;
            flux_negative += std::abs(u_dot_dsigma);
            continue;
        }

        if (surf_elem.Tdec > 0.01) {
            surf_ptr.push_back(surf_elem);
        } else {
            cout << "Discard surf elem: T = " << surf_elem.Tdec << " GeV, "
                 << "Edec = " << surf_elem.Edec << " GeV/fm^3, "
                 << "rhoB = " << surf_elem.Bn << " 1/fm^3, "
                 << "muB = " << surf_elem.muB << " GeV. " << endl;
        }
    }
    surfdat.close();
    cout << "done" << endl;
    if (n_negative_flux > 0) {
        messager << "dropped " << n_negative_flux << " cells with u.dsigma < 0 "
                 << "(" << 100. * flux_negative / flux_total
                 << "% of the total |u.dsigma|)";
        messager.flush("warning");
    }
}

void read_FOdata::regulate_surface_cells(std::vector<FO_surf> &surf_ptr) {
    if (regulateEOS_) {
        messager.info("Regulate local temperature with pure HRG EoS.");
    }

    // The cells are independent. The EoS lookups only read the tables,
    // and the warnings are printed after the loop, in cell order.
    const long number_of_cells = static_cast<long>(surf_ptr.size());
    std::vector<char> out_of_range(surf_ptr.size(), 0);
#pragma omp parallel for schedule(static)
    for (long icell = 0; icell < number_of_cells; icell++) {
        auto &surf_i = surf_ptr[icell];
        double pi_init[4][4];
        double pi_reg[4][4];
        double u_flow[4];
        if (regulateEOS_) {
            std::vector<float> eosVar;  // {P, T, muB, muS, muQ}
            std::vector<double> visCoefficients;
            int status = -1;
            if (iEOS_MUSIC_ == 20) {
                eos_4d_.getThermalVariablesAndDeltafCoeffs(
                    surf_i.Edec, surf_i.Bn, surf_i.Qn, surf_i.Sn, eosVar,
                    visCoefficients);
                status = 0;
            } else {
                status = getValuesFromHRGEOS(
                    surf_i.Edec, std::abs(surf_i.Bn), eosVar);
                if (status != 0) out_of_range[icell] = 1;
                if (surf_i.Bn < 0.) {
                    eosVar[2] = -eosVar[2];
                    eosVar[3] = -eosVar[3];
                    eosVar[4] = -eosVar[4];
                }
            }
            if (status == 0) {  // success
                // cout << "check: Tdec = " << surf_i.Tdec << " GeV, "
                //      << eosVar[1] << " GeV, muB = " << surf_i.muB << " GeV, "
                //      << eosVar[2] << " GeV, muS = " << surf_i.muS << " GeV, "
                //      << eosVar[3] << " GeV, muQ = " << surf_i.muQ << " GeV, "
                //      << eosVar[4] << " GeV" << endl;
                // cout << "check: P = " << surf_i.Pdec << " GeV/fm^3, "
                //      << eosVar[0] << " GeV/fm^3." << endl;
                surf_i.Tdec = eosVar[1];
                surf_i.muB = eosVar[2];
                surf_i.muS = eosVar[3];
                surf_i.muQ = eosVar[4];
                // I don't want to introduce artificial bulk Pi to ensure
                // the trace of Tmunu is continuious here.
                // surf_i.bulkPi = surf_i.bulkPi + surf_i.Pdec - eosVar[0];
                surf_i.Pdec = eosVar[0];
                surf_i.visCoeffs = visCoefficients;
            }
        }
        surf_i.u0 = sqrt(
            1. + surf_i.u1 * surf_i.u1 + surf_i.u2 * surf_i.u2
            + surf_i.u3 * surf_i.u3);
        surf_i.qmu0 =
            ((surf_i.u1 * surf_i.qmu1 + surf_i.u2 * surf_i.qmu2
              + surf_i.u3 * surf_i.qmu3)
             / surf_i.u0);
        u_flow[0] = surf_i.u0;
        u_flow[1] = surf_i.u1;
        u_flow[2] = surf_i.u2;
        u_flow[3] = surf_i.u3;
        pi_init[0][0] = surf_i.pi00;
        pi_init[0][1] = surf_i.pi01;
        pi_init[0][2] = surf_i.pi02;
        pi_init[0][3] = surf_i.pi03;
        pi_init[1][0] = surf_i.pi01;
        pi_init[1][1] = surf_i.pi11;
        pi_init[1][2] = surf_i.pi12;
        pi_init[1][3] = surf_i.pi13;
        pi_init[2][0] = surf_i.pi02;
        pi_init[2][1] = surf_i.pi12;
        pi_init[2][2] = surf_i.pi22;
        pi_init[2][3] = surf_i.pi23;
        pi_init[3][0] = surf_i.pi03;
        pi_init[3][1] = surf_i.pi13;
        pi_init[3][2] = surf_i.pi23;
        pi_init[3][3] = surf_i.pi33;

        regulate_Wmunu(u_flow, pi_init, pi_reg);

        surf_i.pi00 = pi_reg[0][0];
        surf_i.pi01 = pi_reg[0][1];
        surf_i.pi02 = pi_reg[0][2];
        surf_i.pi03 = pi_reg[0][3];
        surf_i.pi11 = pi_reg[1][1];
        surf_i.pi12 = pi_reg[1][2];
        surf_i.pi13 = pi_reg[1][3];
        surf_i.pi22 = pi_reg[2][2];
        surf_i.pi23 = pi_reg[2][3];
        surf_i.pi33 = pi_reg[3][3];

        if (include_vorticity_) {
            // sigma^{\mu\nu} is in Cartesian Coordinates
            double cosh_eta = cosh(surf_i.eta);
            double sinh_eta = sinh(surf_i.eta);
            u_flow[0] = surf_i.u0 * cosh_eta + surf_i.u3 * sinh_eta;
            u_flow[1] = surf_i.u1;
            u_flow[2] = surf_i.u2;
            u_flow[3] = surf_i.u3 * cosh_eta + surf_i.u0 * sinh_eta;
            pi_init[0][0] = surf_i.vorticity_arr[24];
            pi_init[0][1] = surf_i.vorticity_arr[25];
            pi_init[0][2] = surf_i.vorticity_arr[26];
            pi_init[0][3] = surf_i.vorticity_arr[27];
            pi_init[1][0] = surf_i.vorticity_arr[25];
            pi_init[1][1] = surf_i.vorticity_arr[28];
            pi_init[1][2] = surf_i.vorticity_arr[29];
            pi_init[1][3] = surf_i.vorticity_arr[30];
            pi_init[2][0] = surf_i.vorticity_arr[26];
            pi_init[2][1] = surf_i.vorticity_arr[29];
            pi_init[2][2] = surf_i.vorticity_arr[31];
            pi_init[2][3] = surf_i.vorticity_arr[32];
            pi_init[3][0] = surf_i.vorticity_arr[27];
            pi_init[3][1] = surf_i.vorticity_arr[30];
            pi_init[3][2] = surf_i.vorticity_arr[32];
            pi_init[3][3] = surf_i.vorticity_arr[33];

            regulate_Wmunu(u_flow, pi_init, pi_reg);
            surf_i.vorticity_arr[24] = pi_reg[0][0];
            surf_i.vorticity_arr[25] = pi_reg[0][1];
            surf_i.vorticity_arr[26] = pi_reg[0][2];
            surf_i.vorticity_arr[27] = pi_reg[0][3];
            surf_i.vorticity_arr[28] = pi_reg[1][1];
            surf_i.vorticity_arr[29] = pi_reg[1][2];
            surf_i.vorticity_arr[30] = pi_reg[1][3];
            surf_i.vorticity_arr[31] = pi_reg[2][2];
            surf_i.vorticity_arr[32] = pi_reg[2][3];
            surf_i.vorticity_arr[33] = pi_reg[3][3];
        }
    }

    for (std::size_t icell = 0; icell < surf_ptr.size(); icell++) {
        if (!out_of_range[icell]) continue;
        messager << "ed is out of range: ed = " << surf_ptr[icell].Edec
                 << " GeV/fm^3. Can not regulate this fluid cell!";
        messager.flush("warning");
    }
}

void read_FOdata::read_decdat_mu(
    int FO_length, int N_stable, double **particle_mu) {
    cout << " -- Read chemical potential for stable particles...";
    ostringstream decdat_mu_stream;
    double dummy;
    decdat_mu_stream << path_ << "/decdat_mu.dat";
    std::ifstream decdat_mu(decdat_mu_stream.str().c_str());

    // For backward compatibility: decdat_mu.dat can be one line or FO_length
    // lines
    for (int j = 0; j < FO_length; j++) {
        decdat_mu >> dummy;  // not used in the code plz ignore it

        if (decdat_mu.eof()) {
            for (int k = j; k < FO_length; k++)
                for (int i = 0; i < N_stable; i++)
                    particle_mu[i][k] = particle_mu[i][j - 1];
            break;
        }

        for (int i = 0; i < N_stable; i++) {
            decdat_mu >> particle_mu[i][j];
        }
    }

    cout << "done" << endl;
    return;
}

void read_FOdata::read_chemical_potentials_music(
    int FO_length, std::vector<FO_surf> &FOsurf_ptr, int N_stable,
    double **particle_mu) {
    cout << " -- Interpolating chemical potentials for stable particles "
         << "(MUSIC IEOS = " << iEOS_MUSIC_ << ") ...";

    Table mu_table;
    if (iEOS_MUSIC_ == 3) {
        mu_table.loadTableFromFile(
            table_path_ + "/EOS_tables/s95p-v1-PCE150/EOS_Mu.dat");
    } else if (iEOS_MUSIC_ == 4) {
        mu_table.loadTableFromFile(
            table_path_ + "/EOS_tables/s95p-v1-PCE155/EOS_Mu.dat");
    } else if (iEOS_MUSIC_ == 5) {
        mu_table.loadTableFromFile(
            table_path_ + "/EOS_tables/s95p-v1-PCE160/EOS_Mu.dat");
    } else if (iEOS_MUSIC_ == 6) {
        mu_table.loadTableFromFile(
            table_path_ + "/EOS_tables/s95p-v1-PCE165/EOS_Mu.dat");
    }

    double edec_pre = 0.0e0;
    for (int j = 0; j < FO_length; j++) {
        double edec = FOsurf_ptr[j].Edec;
        if (std::abs(edec - edec_pre) > 1e-15) {
            edec_pre = edec;
            for (int i = 0; i < N_stable; i++) {
                particle_mu[i][j] = mu_table.interp(1, i + 2, edec);
            }
        } else {
            for (int i = 0; i < N_stable; i++)
                particle_mu[i][j] = particle_mu[i][j - 1];
        }
    }

    cout << "done" << endl;
}

void read_FOdata::read_in_HRG_EOS() {
    cout << " -- Read in pure HRG EoS table...";
    std::string eos_filename = table_path_ + "/EOS_tables/";
    if (iEOS_MUSIC_ == 12) {
        eos_filename += "HRGNEOS_B-";
    } else if (iEOS_MUSIC_ == 14) {
        eos_filename += "HRGNEOS_BQS-";
    } else {
        eos_filename += "HRGEOS_PST-";
    }

    if (afterburner_type_ == AfterburnerType::SMASH) {
        eos_filename += "SMASH.dat";
    } else if (afterburner_type_ == AfterburnerType::UrQMD) {
        eos_filename += "urqmd_v3.3+.dat";
    } else {
        eos_filename += "s95pv1.dat";
    }

    std::ifstream eosFile(eos_filename.c_str());
    if (!eosFile.good()) {
        cout << "[Error] Can not found EOS file: " << eos_filename << endl;
        exit(1);
    }
    const int columns = iEOS_MUSIC_ == 14 ? 7 : (iEOS_MUSIC_ == 12 ? 5 : 4);
    const int densities_per_energy = columns == 4 ? 1 : 200;
    const auto invalid_table = [&](const std::string &reason) {
        messager << "Invalid 2D HRG table " << eos_filename << ": " << reason;
        messager.flush("error");
        exit(1);
    };
    HRGEOS_.clear();
    std::string line;
    std::getline(eosFile, line);  // Table header.
    long line_number = 1;
    while (std::getline(eosFile, line)) {
        ++line_number;
        std::istringstream row(line);
        row >> std::ws;
        if (row.eof() || row.peek() == '#') continue;
        std::vector<float> values(7, 0.);
        for (int column = 0; column < columns; ++column) {
            if (!(row >> values[column]) || !std::isfinite(values[column])) {
                invalid_table(
                    "invalid numeric row at line "
                    + std::to_string(line_number));
            }
        }
        if (densities_per_energy == 1) {
            // At zero chemical potential the file stores e, P, s, T.
            values[2] = values[1];
            values[1] = 0.;
        }
        HRGEOS_.push_back(std::move(values));
    }
    if (eosFile.bad()) invalid_table("read failed");
    if (HRGEOS_.size() < 2 * static_cast<std::size_t>(densities_per_energy)
        || HRGEOS_.size() % densities_per_energy != 0) {
        invalid_table("expected at least two complete energy slices");
    }

    const double first_energy = HRGEOS_.front()[0];
    const double energy_step = HRGEOS_[densities_per_energy][0] - first_energy;
    if (energy_step <= 0.) invalid_table("energy spacing must be positive");
    const auto matches_grid = [](double value, double expected, double step) {
        // Allow for decimal rounding in the shipped text tables.
        return std::abs(value - expected)
               <= 1e-5 * std::max(std::abs(expected), step);
    };
    for (std::size_t start = 0; start < HRGEOS_.size();
         start += densities_per_energy) {
        const double energy =
            first_energy + (start / densities_per_energy) * energy_step;
        const double density_step =
            densities_per_energy > 1 ? HRGEOS_[start + 1][1] : 1.;
        if (density_step <= 0.)
            invalid_table("baryon density spacing must be positive");
        for (int i = 0; i < densities_per_energy; ++i) {
            const auto &values = HRGEOS_[start + i];
            if (!matches_grid(values[0], energy, energy_step)
                || !matches_grid(values[1], i * density_step, density_step)) {
                invalid_table(
                    "inconsistent grid at data row "
                    + std::to_string(start + i + 1));
            }
        }
    }
    cout << "done." << endl;
}

void read_FOdata::read_in_HRG_EOS_binary() {
    cout << " -- Read in pure HRG EoS table...";
    std::string eos_filename = table_path_ + "/EOS_tables/";
    eos_filename += "NEOS3D_StrangNeutral-";

    if (afterburner_type_ == AfterburnerType::SMASH) {
        eos_filename += "SMASH.bin";
    } else if (afterburner_type_ == AfterburnerType::UrQMD) {
        eos_filename += "urqmd_v3.3+.bin";
    } else {
        eos_filename += "s95pv1.bin";
    }

    std::ifstream eosFile(eos_filename.c_str(), std::ios::binary);
    if (!eosFile.good()) {
        cout << "[Error] Can not found EOS file: " << eos_filename << endl;
        exit(1);
    }

    while (!eosFile.eof()) {
        std::vector<float> item(8, 0);  // {ed, nB, nQ, P, T, muB, muS, muQ}
        for (int ii = 0; ii < 8; ii++) {
            float temp = 0.;
            eosFile.read(reinterpret_cast<char *>(&temp), sizeof(float));
            item[ii] = temp;
        }
        HRGEOS_.push_back(item);
    }
    eosFile.close();
    cout << "done." << endl;
}

int read_FOdata::read_resonances_list(std::vector<particle_info> &particle) {
    double eps = 1e-15;
    cout << " -- Read in particle resonance decay table...";
    std::string reso_filename;
    if (afterburner_type_ == AfterburnerType::SMASH) {
        reso_filename = particle_table_path_ + "/pdg-SMASH.dat";
    } else if (afterburner_type_ == AfterburnerType::UrQMD) {
        reso_filename = particle_table_path_ + "/pdg-urqmd_v3.3+.dat";
    } else if (afterburner_type_ == AfterburnerType::JAM) {
        reso_filename = particle_table_path_ + "/pdg-JAM.dat";
    } else {
        reso_filename = particle_table_path_ + "/pdg-s95pv1.dat";
    }
    std::ifstream resofile(reso_filename.c_str());
    if (!resofile.good()) {
        cout << "[Error] Can not found pdg file: " << reso_filename << endl;
        exit(1);
    }

    int local_i = 0;
    int dummy_int;
    while (!resofile.eof()) {
        particle_info particle_i;

        resofile >> particle_i.monval;
        resofile >> particle_i.name;
        resofile >> particle_i.mass;
        resofile >> particle_i.width;
        resofile >> particle_i.gspin;  // spin degeneracy
        resofile >> particle_i.baryon;
        resofile >> particle_i.strange;
        resofile >> particle_i.charm;
        resofile >> particle_i.bottom;
        resofile >> particle_i.gisospin;  // isospin degeneracy
        resofile >> particle_i.charge;
        resofile >> particle_i.decays;
        for (int j = 0; j < particle_i.decays; j++) {
            decay_channel_info *temp_decay_channel = new decay_channel_info;
            resofile >> dummy_int;
            resofile >> temp_decay_channel->decay_Npart;
            resofile >> temp_decay_channel->branching_ratio;
            resofile >> temp_decay_channel->decay_part[0];
            resofile >> temp_decay_channel->decay_part[1];
            resofile >> temp_decay_channel->decay_part[2];
            resofile >> temp_decay_channel->decay_part[3];
            resofile >> temp_decay_channel->decay_part[4];
            std::string rest_of_line;
            std::getline(resofile, rest_of_line);
            particle_i.decay_channels.push_back(temp_decay_channel);
        }

        // decide whether particle is stable under strong interactions
        if (particle_i.decay_channels[0]->decay_Npart == 1) {
            particle_i.stable = 1;
        } else {
            particle_i.stable = 0;
        }

        if (!resofile.eof()) {
            particle.push_back(particle_i);
        } else {
            particle_i.baryon = 0;
        }

        // add anti-particle entry
        if (particle_i.baryon > 0) {
            local_i++;
            particle_info particle_j;
            particle_j.monval = -particle_i.monval;
            ostringstream antiname;
            antiname << "Anti-" << particle_i.name;
            particle_j.name = antiname.str();
            particle_j.mass = particle_i.mass;
            particle_j.width = particle_i.width;
            particle_j.gspin = particle_i.gspin;
            particle_j.baryon = -particle_i.baryon;
            particle_j.strange = -particle_i.strange;
            particle_j.charm = -particle_i.charm;
            particle_j.bottom = -particle_i.bottom;
            particle_j.gisospin = particle_i.gisospin;
            particle_j.charge = -particle_i.charge;
            particle_j.decays = particle_i.decays;
            particle_j.stable = particle_i.stable;
            for (int j = 0; j < particle_j.decays; j++) {
                decay_channel_info *temp_anti_decay_channel =
                    (new decay_channel_info);
                temp_anti_decay_channel->decay_Npart =
                    (particle_i.decay_channels[j]->decay_Npart);
                temp_anti_decay_channel->branching_ratio =
                    particle_i.decay_channels[j]->branching_ratio;
                for (int k = 0; k < 5; k++) {
                    int decay_part_monval =
                        (particle_i.decay_channels[j]->decay_part[k]);
                    if (decay_part_monval == 0) {
                        // a null entry
                        temp_anti_decay_channel->decay_part[k] = 0;
                    } else {
                        // find the index for decay particle in the
                        // current resonance table
                        int idx;
                        for (idx = 0; idx < local_i; idx++) {
                            if (particle[idx].monval == decay_part_monval) {
                                break;
                            }
                        }
                        double temp_br =
                            (particle_i.decay_channels[j]->branching_ratio);
                        if (idx == local_i && particle_i.stable == 0
                            && temp_br > eps) {
                            messager << "Can not find decay particle index for "
                                     << "anti-baryon!";
                            messager.flush("error");
                            messager << "particle monval : "
                                     << decay_part_monval;
                            messager.flush("error");
                            exit(1);
                        }
                        if (particle[idx].baryon == 0
                            && particle[idx].charge == 0
                            && particle[idx].strange == 0) {
                            temp_anti_decay_channel->decay_part[k] =
                                (particle_i.decay_channels[j]->decay_part[k]);
                        } else {
                            temp_anti_decay_channel->decay_part[k] =
                                (-particle_i.decay_channels[j]->decay_part[k]);
                        }
                    }
                }
                particle_j.decay_channels.push_back(temp_anti_decay_channel);
            }
            particle.push_back(particle_j);
        }
        local_i++;  // Add one to the counting variable "i" for the meson/baryon
    }
    for (auto &particle_i : particle) {
        if (quantum_statistics_) {
            if (particle_i.baryon == 0) {
                particle_i.sign = -1;
            } else {
                particle_i.sign = 1;
            }
        } else {
            particle_i.sign = 0;
        }
    }
    cout << "done." << endl;
    return (particle.size());
}

void read_FOdata::calculate_particle_mu_PCE(
    int Nparticle, std::vector<FO_surf> &FOsurf_ptr, int FO_length,
    std::vector<particle_info> &particle, double **particle_mu) {
    int Nstable_particle;
    int Idummy;
    char cdummy[256];
    cout << " -- Read particle table and calculating chemical potential "
         << "for particles..." << endl;
    std::ifstream particletable;
    if (mode == 0) {
        particletable.open(table_path_ + "/EOS_particletable.dat");
    } else if (mode == 1 || mode == 2) {
        if (iEOS_MUSIC_ == 3) {
            particletable.open(
                table_path_
                + "/EOS_tables/s95p-v1-PCE150/EOS_particletable.dat");
        } else if (iEOS_MUSIC_ == 4) {
            particletable.open(
                table_path_
                + "/EOS_tables/s95p-v1-PCE155/EOS_particletable.dat");
        } else if (iEOS_MUSIC_ == 5) {
            particletable.open(
                table_path_
                + "/EOS_tables/s95p-v1-PCE160/EOS_particletable.dat");
        } else if (iEOS_MUSIC_ == 6) {
            particletable.open(
                table_path_
                + "/EOS_tables/s95p-v1-PCE165/EOS_particletable.dat");
        } else {
            messager << "invalid EOS option for MUSIC: " << iEOS_MUSIC_;
            messager.flush("error");
            exit(-1);
        }
    } else {
        messager << "invalid hydro mode: " << mode;
        messager.flush("error");
        exit(-1);
    }

    particletable >> Nstable_particle;
    std::vector<int> stable_particle_monval(Nstable_particle, 0);
    for (int i = 0; i < Nstable_particle; i++) {
        particletable >> Idummy >> stable_particle_monval[i];
        particletable.getline(cdummy, 256);
    }
    particletable.close();

    for (int k = 0; k < FO_length; k++) {
        FOsurf_ptr[k].particle_mu_PCE.resize(Nparticle, 0.0);
    }

    // assign chemical potentials for stable particles
    for (int i = 0; i < Nstable_particle; i++) {
        for (int j = 0; j < Nparticle; j++) {
            if (particle[j].monval == stable_particle_monval[i]) {
                particle[j].stable = 1;
                for (int k = 0; k < FO_length; k++)
                    FOsurf_ptr[k].particle_mu_PCE[j] = particle_mu[i][k];
                break;
            }
        }
    }

    // calculating chemical potentials for unstable resonances
    print_progressbar(-1);
    for (int i = 0; i < Nparticle; i++) {
        if (particle[i].stable == 0) {
            for (int j = 0; j < particle[i].decays; j++) {
                for (int k = 0;
                     k < std::abs(particle[i].decay_channels[j]->decay_Npart);
                     k++) {
                    for (int l = 0; l < Nparticle; l++) {
                        if (particle[i].decay_channels[j]->decay_part[k]
                            == particle[l].monval) {
                            for (int m = 0; m < FO_length; m++)
                                FOsurf_ptr[m].particle_mu_PCE[i] +=
                                    (particle[i]
                                         .decay_channels[j]
                                         ->branching_ratio
                                     * FOsurf_ptr[m].particle_mu_PCE[l]);
                            break;
                        }
                        if (l == Nparticle - 1) {
                            messager << "warning: can not find particle"
                                     << particle[i].name;
                            messager.flush("error");
                        }
                    }
                }
            }
        }
        print_progressbar(static_cast<double>(i) / Nparticle);
    }
    print_progressbar(1);
}

void read_FOdata::regulate_Wmunu(
    double u[4], double Wmunu[4][4], double Wmunu_regulated[4][4]) {
    double gmunu[4][4] = {
        {-1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
    double u_dot_pi[4];
    double u_mu[4];
    for (int i = 0; i < 4; i++) {
        u_dot_pi[i] =
            (-u[0] * Wmunu[0][i] + u[1] * Wmunu[1][i] + u[2] * Wmunu[2][i]
             + u[3] * Wmunu[3][i]);
        u_mu[i] = gmunu[i][i] * u[i];
    }
    double tr_pi = -Wmunu[0][0] + Wmunu[1][1] + Wmunu[2][2] + Wmunu[3][3];
    double u_dot_pi_dot_u = 0.0;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            u_dot_pi_dot_u += u_mu[i] * Wmunu[i][j] * u_mu[j];
        }
    }
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            Wmunu_regulated[i][j] =
                (Wmunu[i][j] + u[i] * u_dot_pi[j] + u[j] * u_dot_pi[i]
                 + u[i] * u[j] * u_dot_pi_dot_u
                 - 1. / 3. * (gmunu[i][j] + u[i] * u[j])
                       * (tr_pi + u_dot_pi_dot_u));
        }
    }
}

int read_FOdata::getValuesFromHRGEOS(
    const double ed, const double nB, std::vector<float> &eosVar) {
    eosVar.resize(5, 0);  // {P, T, muB, muS, muQ}
    const int nBlen = (iEOS_MUSIC_ == 12 || iEOS_MUSIC_ == 14) ? 200 : 1;
    if (HRGEOS_.size() / nBlen < 2) return -1;
    const double HRGEOS_e0 = HRGEOS_.front()[0];
    const double HRGEOS_de = HRGEOS_[nBlen][0] - HRGEOS_e0;
    // the caller reports cells out of range (this runs in parallel)
    if (!std::isfinite(ed) || !std::isfinite(nB) || ed < HRGEOS_e0
        || ed > HRGEOS_.back()[0]) {
        return (-1);
    }
    const double last_interval = HRGEOS_.size() / nBlen - 2;
    const auto e_idx = static_cast<std::size_t>(
        std::min(last_interval, (ed - HRGEOS_e0) / HRGEOS_de));
    const std::size_t e_idx1 = e_idx * nBlen;
    const std::size_t e_idx2 = (e_idx + 1) * nBlen;
    // cout << "HRG size = " << HRGEOS_.size()
    //      << ", dim = " << HRGEOS_[0].size()
    //      << ", eidx1 = " << e_idx1 << ", eidx2 = " << e_idx2 << endl;
    const double e_frac = std::max(
        0., std::min(
                1., (ed - HRGEOS_[e_idx1][0])
                        / (HRGEOS_[e_idx2][0] - HRGEOS_[e_idx1][0])));

    double nB_frac1 = 0;
    double nB_frac2 = 0;
    int nB_idx1 = 0;
    int nB_idx2 = 0;
    if (nBlen > 1) {
        double dnB1 = HRGEOS_[e_idx1 + 1][1];
        double dnB2 = HRGEOS_[e_idx2 + 1][1];
        const double density = std::abs(nB);
        nB_idx1 = static_cast<int>(std::min<double>(nBlen - 2, density / dnB1));
        nB_idx2 = static_cast<int>(std::min<double>(nBlen - 2, density / dnB2));
        nB_frac1 =
            std::min(1., (density - HRGEOS_[e_idx1 + nB_idx1][1]) / dnB1);
        nB_frac2 =
            std::min(1., (density - HRGEOS_[e_idx2 + nB_idx2][1]) / dnB2);
        // cout << "HRG size = " << HRGEOS_.size() << ", nB_idx1 = " << nB_idx1
        //      << ", nB_idx2 = " << nB_idx2
        //      << ", dnB1 = " << dnB1 << ", dnB2 = " << dnB2
        //      << endl;
    }

    // The zero-chemical-potential tables have only one row per energy.
    const int nB_step = (nBlen > 1 ? 1 : 0);
    double Pdec1 =
        (HRGEOS_[e_idx1 + nB_idx1][2] * (1. - nB_frac1)
         + HRGEOS_[e_idx1 + nB_idx1 + nB_step][2] * nB_frac1);
    double Pdec2 =
        (HRGEOS_[e_idx2 + nB_idx2][2] * (1. - nB_frac2)
         + HRGEOS_[e_idx2 + nB_idx2 + nB_step][2] * nB_frac2);
    double Tdec1 =
        (HRGEOS_[e_idx1 + nB_idx1][3] * (1. - nB_frac1)
         + HRGEOS_[e_idx1 + nB_idx1 + nB_step][3] * nB_frac1);
    double Tdec2 =
        (HRGEOS_[e_idx2 + nB_idx2][3] * (1. - nB_frac2)
         + HRGEOS_[e_idx2 + nB_idx2 + nB_step][3] * nB_frac2);

    eosVar[0] = Pdec1 * (1 - e_frac) + Pdec2 * e_frac;  // interpolate P
    eosVar[1] = Tdec1 * (1 - e_frac) + Tdec2 * e_frac;  // interpolate T
    if (nBlen > 1) {
        for (int muCol = 4; muCol < 7; muCol++) {
            double mu1 =
                (HRGEOS_[e_idx1 + nB_idx1][muCol] * (1. - nB_frac1)
                 + HRGEOS_[e_idx1 + nB_idx1 + 1][muCol] * nB_frac1);
            double mu2 =
                (HRGEOS_[e_idx2 + nB_idx2][muCol] * (1. - nB_frac2)
                 + HRGEOS_[e_idx2 + nB_idx2 + 1][muCol] * nB_frac2);
            eosVar[muCol - 2] = mu1 * (1 - e_frac) + mu2 * e_frac;
        }
    }
    return (0);
}

int read_FOdata::getValuesFromHRGEOS3D(
    const double ed, const double nB, const double nQ,
    std::vector<float> &eosVar) {
    eosVar.resize(5, 0);  // {P, T, muB, muS, muQ}
    const int nBlen = 40;
    const int nQlen = 40;

    const float HRGEOS_de = HRGEOS_[nBlen * nQlen][0] - HRGEOS_[0][0];
    const float HRGEOS_e0 = HRGEOS_[0][0];
    int e_idx = static_cast<int>((ed - HRGEOS_e0) / HRGEOS_de);
    if (e_idx < 0
        || e_idx > static_cast<int>(HRGEOS_.size() / (nBlen * nQlen)) - 2) {
        messager << "ed is out of range: ed = " << ed << " GeV/fm^3. ";
        messager << "Can not regulate this fluid cell!";
        messager.flush("warning");
        return (-1);
    }

    const int e_idx1 = e_idx * nBlen * nQlen;
    const int e_idx2 = (e_idx + 1) * nBlen * nQlen;
    double e_frac = (ed - HRGEOS_[e_idx1][0]) / HRGEOS_de;

    float dnB1 = HRGEOS_[e_idx1 + nQlen][1];
    float dnB2 = HRGEOS_[e_idx2 + nQlen][1];
    int nB_idx1 = std::min(nBlen - 2, static_cast<int>(nB / dnB1));
    int nB_idx2 = std::min(nBlen - 2, static_cast<int>(nB / dnB2));
    double nB_frac1 = (nB - HRGEOS_[e_idx1 + nB_idx1 * nQlen][1]) / dnB1;
    nB_frac1 = std::max(0., std::min(1., nB_frac1));
    double nB_frac2 = (nB - HRGEOS_[e_idx2 + nB_idx2 * nQlen][1]) / dnB2;
    nB_frac2 = std::max(0., std::min(1., nB_frac2));

    float nQ011 = HRGEOS_[e_idx1 + nB_idx1 * nQlen][2];
    float dnQ11 = HRGEOS_[e_idx1 + nB_idx1 * nQlen + 1][2] - nQ011;
    float nQ012 = HRGEOS_[e_idx1 + (nB_idx1 + 1) * nQlen][2];
    float dnQ12 = HRGEOS_[e_idx1 + (nB_idx1 + 1) * nQlen + 1][2] - nQ012;
    float nQ021 = HRGEOS_[e_idx2 + nB_idx2 * nQlen][2];
    float dnQ21 = HRGEOS_[e_idx2 + nB_idx2 * nQlen + 1][2] - nQ021;
    float nQ022 = HRGEOS_[e_idx2 + (nB_idx2 + 1) * nQlen][2];
    float dnQ22 = HRGEOS_[e_idx2 + (nB_idx2 + 1) * nQlen + 1][2] - nQ022;
    // cout << "Q0_11 = " << nQ011 << ", dQ_11 = " << dnQ11
    //      << ", Q0_12 = " << nQ012 << ", dQ_11 = " << dnQ12
    //      << ", Q0_21 = " << nQ021 << ", dQ_21 = " << dnQ21
    //      << ", Q0_22 = " << nQ022 << ", dQ_11 = " << dnQ22 << endl;

    int nQ_idx11 = static_cast<int>((nQ - nQ011) / dnQ11);
    nQ_idx11 = std::max(0, std::min(nQlen - 2, nQ_idx11));
    int nQ_idx12 = static_cast<int>((nQ - nQ012) / dnQ12);
    nQ_idx12 = std::max(0, std::min(nQlen - 2, nQ_idx12));
    int nQ_idx21 = static_cast<int>((nQ - nQ021) / dnQ21);
    nQ_idx21 = std::max(0, std::min(nQlen - 2, nQ_idx21));
    int nQ_idx22 = static_cast<int>((nQ - nQ022) / dnQ22);
    nQ_idx22 = std::max(0, std::min(nQlen - 2, nQ_idx22));
    // cout << "nQ = " << nQ << ", idx11 = " << nQ_idx11
    //      << ", idx12 = " << nQ_idx12
    //      << ", idx21 = " << nQ_idx21
    //      << ", idx22 = " << nQ_idx22 << endl;
    nQ_idx11 = e_idx1 + nB_idx1 * nQlen + nQ_idx11;
    nQ_idx12 = e_idx1 + (nB_idx1 + 1) * nQlen + nQ_idx12;
    nQ_idx21 = e_idx2 + nB_idx2 * nQlen + nQ_idx21;
    nQ_idx22 = e_idx2 + (nB_idx2 + 1) * nQlen + nQ_idx22;

    double nQ_frac11 = (nQ - HRGEOS_[nQ_idx11][2]) / dnQ11;
    nQ_frac11 = std::max(0., std::min(1., nQ_frac11));
    double nQ_frac12 = (nQ - HRGEOS_[nQ_idx12][2]) / dnQ12;
    nQ_frac12 = std::max(0., std::min(1., nQ_frac12));
    double nQ_frac21 = (nQ - HRGEOS_[nQ_idx21][2]) / dnQ21;
    nQ_frac21 = std::max(0., std::min(1., nQ_frac21));
    double nQ_frac22 = (nQ - HRGEOS_[nQ_idx22][2]) / dnQ22;
    nQ_frac22 = std::max(0., std::min(1., nQ_frac22));
    // cout << "frac11 = " << nQ_frac11 << ", frac12 = " << nQ_frac12
    //      << ", frac21 = " << nQ_frac21 << ", frac22 = " << nQ_frac22 << endl;
    // exit(1);

    for (int mCol = 3; mCol < 8; mCol++) {
        // the order is mCol = {P, T, muB, muS, muQ}
        float var11 =
            (HRGEOS_[nQ_idx11][mCol] * (1. - nQ_frac11)
             + HRGEOS_[nQ_idx11 + 1][mCol] * nQ_frac11);
        float var12 =
            (HRGEOS_[nQ_idx12][mCol] * (1. - nQ_frac12)
             + HRGEOS_[nQ_idx12 + 1][mCol] * nQ_frac12);
        float var21 =
            (HRGEOS_[nQ_idx21][mCol] * (1. - nQ_frac21)
             + HRGEOS_[nQ_idx21 + 1][mCol] * nQ_frac21);
        float var22 =
            (HRGEOS_[nQ_idx22][mCol] * (1. - nQ_frac22)
             + HRGEOS_[nQ_idx22 + 1][mCol] * nQ_frac22);
        float var1 = var11 * (1. - nB_frac1) + var12 * nB_frac1;
        float var2 = var21 * (1. - nB_frac2) + var22 * nB_frac2;
        eosVar[mCol - 3] = var1 * (1 - e_frac) + var2 * e_frac;
    }
    return (0);
}
