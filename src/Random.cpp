// Copyright @ Chun Shen 2018

#include "Random.h"

#include <chrono>

namespace RandomUtil {

Random::Random(long seed_in, double min, double max)
    : rand_uniform_dist(min, max) {
    seed = seed_in;
    if (seed == -1) {
        const auto ticks = std::chrono::system_clock::now().time_since_epoch();
        const auto nanos =
            std::chrono::duration_cast<std::chrono::nanoseconds>(ticks).count();
        // Keep clock seeds positive and within the range accepted by UrQMD.
        seed = 1 + static_cast<std::uint64_t>(nanos) % (1ULL << 30);
    }
    ran_generator = std::unique_ptr<std::mt19937>(new std::mt19937(seed));
}

Random::Random(std::uint32_t key_hi, std::uint32_t key_lo, std::uint32_t stream)
    : seed(static_cast<long>(stream)), rand_uniform_dist(0., 1.) {
    std::seed_seq seq {key_hi, key_lo, stream};
    ran_generator = std::unique_ptr<std::mt19937>(new std::mt19937(seq));
}

long Random::seed_for_call(long base) const {
    if (sampling_calls_ <= 1) return (base);
    std::seed_seq seq {
        static_cast<std::uint32_t>(base),
        static_cast<std::uint32_t>(static_cast<std::uint64_t>(base) >> 32),
        sampling_calls_};
    std::uint32_t derived[1];
    seq.generate(derived, derived + 1);
    // the same range as the clock seeds above
    return (1 + static_cast<long>(derived[0] % (1U << 30)));
}

}  // namespace RandomUtil
