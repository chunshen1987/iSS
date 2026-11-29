#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "urqmd_transport.h"

namespace {

void require(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}

}  // namespace

int main() {
    try {
        require(UrqmdTransport::available(), "UrQMD support is unavailable");
        UrqmdTransport transport(15., 5., 4242);
        std::vector<iSS_data::Vec4> points;

        // At rest, the charged rho should decay into pi+ and pi0.
        const std::vector<iSS_Hadron> rho {
            {213, .775f, .775f, 0, 0, 0, 1, 0, 0, 0}};
        auto decay = transport.evolve(rho, &points);
        require(
            points.size() == 2 && points[0] == points[1] && points[0][0] > 1.f
                && points[0][0] < 15.f && points[0][1] == 0.f
                && points[0][2] == 0.f && points[0][3] == 0.f,
            "rho daughters did not retain their decay vertex");
        auto &daughters = decay.particles;
        std::sort(
            daughters.begin(), daughters.end(),
            [](const iSS_Hadron &a, const iSS_Hadron &b) {
                return a.pid < b.pid;
            });
        require(
            daughters.size() == 2 && daughters[0].pid == 111
                && daughters[1].pid == 211,
            "rho decay products were not exported");
        require(
            std::abs(daughters[0].E + daughters[1].E - rho[0].E) < 1e-6,
            "rho decay did not conserve energy");

        // Approach at low center-of-mass energy with a small impact parameter.
        const float energy = std::hypot(.938f, .35f);
        auto scattered = transport.evolve(
            {{2212, .938f, energy, .35f, 0, 0, 1, -2, .15f, 0},
             {2212, .938f, energy, -.35f, 0, 0, 1, 2, -.15f, 0}},
            &points);
        require(
            scattered.collision_attempts == 1 && scattered.particles.size() == 2
                && points.size() == 2,
            "proton pair did not scatter");
        require(
            std::abs(scattered.particles[0].py) > 1e-5
                || std::abs(scattered.particles[0].pz) > 1e-5,
            "UrQMD did not change the proton momenta");
        for (const auto &point : points) {
            require(
                std::abs(point[0] - (1.f + 2.f * energy / .35f)) < 1e-5
                    && std::abs(point[1]) < 1e-6 && point[3] == 0.f,
                "proton pair did not retain its collision coordinates");
        }

        require(
            transport.evolve({}, &points).particles.empty() && points.empty(),
            "empty sample returned particles");
        auto pion =
            transport.evolve({{-211, .138f, .138f, 0, 0, 0, 1, 3, 7, 13}});
        require(
            pion.particles.size() == 1 && pion.particles[0].pid == -211
                && pion.particles[0].t == 15.f && pion.particles[0].x == 3.f,
            "state from an earlier event leaked into the pion event");

        // The cascade starts at zero even for a particle produced earlier.
        const double pion_energy = std::hypot(.138f, .2);
        const auto early = transport.evolve(
            {{211, .138f, pion_energy, .2, 0, 0, -2, 3, 0, 0}}, &points);
        require(
            points.size() == 1 && points[0] == iSS_data::Vec4 {-2, 3, 0, 0},
            "unscattered pion did not retain its production point");
        require(
            early.particles.size() == 1 && early.particles[0].t == 15.f
                && std::abs(
                       early.particles[0].x - (3. + 17. * .2 / pion_energy))
                       < 1e-6,
            "signed production time was not propagated from the common start");

        const auto late = transport.evolve(
            {{211, .138f, pion_energy, .2, 0, 0, 25, 4, 0, 0}}, &points);
        require(
            late.particles.size() == 1 && late.particles[0].t == 15.f
                && points.size() == 1
                && points[0] == iSS_data::Vec4 {25, 4, 0, 0},
            "late unscattered pion did not retain its production point");

        UrqmdTransport replay(15., 5., 4242);
        auto repeated = replay.evolve(rho).particles;
        std::sort(
            repeated.begin(), repeated.end(),
            [](const iSS_Hadron &a, const iSS_Hadron &b) {
                return a.pid < b.pid;
            });
        require(
            repeated.size() == daughters.size()
                && repeated[0].px == daughters[0].px
                && repeated[0].py == daughters[0].py
                && repeated[0].pz == daughters[0].pz,
            "a new wrapper did not reproduce the first seeded event");
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
