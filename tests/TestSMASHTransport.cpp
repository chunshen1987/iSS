#include <cmath>
#include <iostream>
#include <stdexcept>

#include "smash_transport.h"

namespace {

void require(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}

}  // namespace

int main() {
    try {
        SmashTransport transport(20., 4242);
        std::vector<iSS_data::Vec4> points;
        const double energy = std::hypot(.138, .2);
        const auto free = transport.evolve(
            {{211, .138f, energy, .2, 0, 0, 1, 3, 7, 13},
             {-211, .138f, energy, -.2, 0, 0, 3, -7, -9, 11}},
            &points);
        require(free.size() == 2 && points.size() == 2, "pion pair was lost");
        for (std::size_t i = 0; i < free.size(); ++i) {
            const auto expected = free[i].pid == 211
                                      ? iSS_data::Vec4 {1, 3, 7, 13}
                                      : iSS_data::Vec4 {3, -7, -9, 11};
            require(
                points[i] == expected && free[i].t == 20.f
                    && std::abs(free[i].x - expected[1]) > 1.f,
                "free-streaming pion did not retain its emission point");
        }

        const auto decay = transport.evolve(
            {{213, .775f, .775f, 0, 0, 0, 2, 3, 7, 13}}, &points);
        require(
            decay.size() == 2 && points.size() == 2 && points[0] == points[1]
                && points[0][0] > 2.f && points[0][0] < 20.f
                && points[0][1] == 3.f && points[0][2] == 7.f
                && points[0][3] == 13.f,
            "rho daughters did not retain their decay vertex");

        const auto forced = transport.evolve(
            {{213, .775f, .775f, 0, 0, 0, 19.9999f, 3, 7, 13}}, &points);
        require(
            forced.size() == 2 && points.size() == 2 && points[0] == points[1]
                && points[0] == iSS_data::Vec4 {20, 3, 7, 13},
            "forced decay did not retain the vertex at the end time");

        const double proton_energy = std::hypot(.938, .35);
        const auto scattered = transport.evolve(
            {{2212, .938f, proton_energy, .35, 0, 0, 1, -2, .15f, 0},
             {2212, .938f, proton_energy, -.35, 0, 0, 1, 2, -.15f, 0}},
            &points);
        require(
            scattered.size() == 2 && points.size() == 2,
            "proton pair was lost");
        for (const auto &point : points) {
            require(
                std::abs(point[0] - (1. + 2. * proton_energy / .35)) < 1e-5
                    && std::abs(point[1]) < 1e-6 && std::abs(point[2]) == .15f
                    && point[3] == 0.f,
                "elastic scattering did not retain each proton's interaction "
                "point");
        }

        require(
            transport.evolve({}, &points).empty() && points.empty(),
            "empty event retained earlier interaction points");
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
