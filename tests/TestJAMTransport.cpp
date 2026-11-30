#include <cmath>
#include <iostream>
#include <stdexcept>

#include "jam_transport.h"

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
}  // namespace

int main() {
    try {
        JamTransport transport(20., 5., 4242);
        std::vector<iSS_data::Vec4> points;
        const float mass = .938f;
        const double energy = std::hypot(mass, .35);
        const std::vector<iSS_Hadron> input {
            {2212, mass, energy, .35, 0, 0, 2, 3, 7, 13}};
        const auto free = transport.evolve(input, &points);
        require(
            free.size() == 1 && free[0].pid == 2212 && free[0].E == energy
                && free[0].t == 20.f && points.size() == 1
                && points[0] == iSS_data::Vec4 {2, 3, 7, 13}
                && std::abs(free[0].x - (3. + 18. * .35 / energy)) < 1e-6,
            "JAM free streaming lost the particle or its production point");

        const auto early_pair = transport.evolve(
            {{2212, mass, energy, .35, 0, 0, 10, 2, .15f, 0},
             {2212, mass, energy, -.35, 0, 0, 10, -2, -.15f, 0}},
            &points);
        require(
            early_pair.size() == 2 && points.size() == 2 && points[0][0] == 10.f
                && points[1][0] == 10.f,
            "JAM interacted with a hadron before its emission time");

        const auto scattered = transport.evolve(
            {{2212, mass, energy, .35, 0, 0, 1, -2, .15f, 0},
             {2212, mass, energy, -.35, 0, 0, 1, 2, -.15f, 0}},
            &points);
        require(
            scattered.size() == 2 && points.size() == 2,
            "JAM lost the scattering pair");
        require(
            std::abs(scattered[0].E + scattered[1].E - 2. * energy) < 1e-8,
            "JAM scatter changed the total energy");
        for (const auto& point : points) {
            require(
                std::abs(point[0] - (1. + 2. * energy / .35)) < 1e-5
                    && std::abs(point[1]) < 1e-6,
                "JAM lost the elastic collision coordinates");
        }

        const auto daughters = transport.evolve(
            {{213, .775f, .775f, 0, 0, 0, 1, 3, 4, 5}}, &points);
        require(
            daughters.size() >= 2 && points.size() == daughters.size(),
            "JAM did not export the charged rho daughters");
        double total_energy = 0.;
        for (const auto& particle : daughters) total_energy += particle.E;
        require(
            std::abs(total_energy - .775f) < 1e-6,
            "JAM rho decay did not conserve energy");

        require(
            transport.evolve({}, &points).empty() && points.empty(),
            "JAM empty event retained previous particles");
        require(
            !transport.supports_particle(999999999),
            "JAM accepted an unknown PDG ID");
        const auto again = transport.evolve(input);
        require(
            again.size() == 1 && again[0].x == free[0].x,
            "JAM retained state from a previous event");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
