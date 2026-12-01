#ifndef SRC_TRANSPORT_SAMPLE_BATCH_H_
#define SRC_TRANSPORT_SAMPLE_BATCH_H_

#include <gsl/gsl_rng.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <new>
#include <utility>
#include <vector>

#include "Random.h"
#include "pretty_ostream.h"
#include "sample_event_sink.h"

struct TransportEventRandom {
    RandomUtil::Random momentum;
    std::unique_ptr<gsl_rng, decltype(&gsl_rng_free)> multiplicity;

    TransportEventRandom(
        const gsl_rng_type* type, std::uint32_t key_hi, std::uint32_t key_lo,
        std::uint32_t seed)
        : momentum(key_hi, key_lo, 0),
          multiplicity(gsl_rng_alloc(type), gsl_rng_free) {
        if (!multiplicity) throw std::bad_alloc();
        gsl_rng_set(multiplicity.get(), seed);
    }
};

using TransportEventStreams = std::vector<TransportEventRandom>;

// The samplers own their scratch lists. Retain the last consumed event for
// callers that inspect the sampler after streaming to a file.
template <typename Sample>
void sample_transport_batches(
    int count, std::vector<std::vector<iSS_Hadron>*>& scratch,
    RandomUtil::Random& source, const gsl_rng_type* rng_type,
    const SampleEventSink& consume, pretty_ostream& log, const Sample& sample) {
    constexpr std::size_t target_particles = 100000;
    constexpr std::size_t max_pending_events = 10000;
    constexpr int max_sampling_events = 256;
    const auto clear_scratch = [&] {
        for (auto* event : scratch) delete event;
        scratch.clear();
    };
    clear_scratch();
    if (count <= 0) return;

    std::vector<std::vector<iSS_Hadron>> pending;
    std::vector<iSS_Hadron> last_event;
    std::size_t pending_particles = 0;
    int processed = 0;
    const auto drain = [&] {
        log << "Transporting batch of " << pending.size() << " samples with "
            << pending_particles << " sampled particles.";
        log.flush("info");
        for (auto& event : pending) {
            consume(event, processed, count);
            ++processed;
            if (processed == count) last_event = std::move(event);
            std::vector<iSS_Hadron>().swap(event);
        }
        pending.clear();
        pending_particles = 0;
    };

    int next_size = 1;
    for (int sampled = 0; sampled < count;) {
        const int size = std::min(next_size, count - sampled);
        clear_scratch();
        scratch.reserve(size);
        {
            TransportEventStreams streams;
            streams.reserve(size);
            for (int index = 0; index < size; ++index) {
                const auto key_hi = source.rand_uint32();
                const auto key_lo = source.rand_uint32();
                const auto seed = source.rand_uint32();
                streams.emplace_back(rng_type, key_hi, key_lo, seed);
                scratch.push_back(new std::vector<iSS_Hadron>);
            }
            sample(streams, sampled == 0);
        }
        sampled += size;

        std::size_t sampled_particles = 0;
        for (auto* event : scratch) {
            sampled_particles += event->size();
            pending_particles += event->size();
            pending.push_back(std::move(*event));
            // With an empty surface there may never be a particle to count.
            if (pending_particles >= target_particles
                || pending.size() >= max_pending_events)
                drain();
        }
        const double mean =
            std::max(1., static_cast<double>(sampled_particles) / size);
        next_size = std::min(
            max_sampling_events,
            static_cast<int>(
                std::ceil((target_particles - pending_particles) / mean)));
    }
    if (!pending.empty()) drain();
    clear_scratch();
    scratch.push_back(new std::vector<iSS_Hadron>(std::move(last_event)));
}

#endif  // SRC_TRANSPORT_SAMPLE_BATCH_H_
