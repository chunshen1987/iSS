#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "transport_sample_batch.h"

namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void check_batches(
    const std::vector<std::size_t>& multiplicities,
    const std::vector<int>& sampled_when_consumed) {
    std::vector<std::vector<iSS_Hadron>*> scratch;
    const int count = static_cast<int>(multiplicities.size());
    int sampled = 0;
    int consumed = 0;
    RandomUtil::Random random(1);
    pretty_ostream log;
    try {
        sample_transport_batches(
            count, scratch, random, gsl_rng_mt19937,
            [&](std::vector<iSS_Hadron>& event, int index, int total) {
                require(
                    index == consumed && total == count,
                    "event order or count changed");
                require(
                    sampled == sampled_when_consumed[index],
                    "transport started at the wrong batch boundary");
                require(
                    event.size() == multiplicities[index],
                    "event multiplicity changed");
                if (!event.empty())
                    require(
                        event.front().pid == index + 1,
                        "event contents changed");
                event.assign(1, iSS_Hadron {});
                event.front().pid = 211;
                ++consumed;
            },
            log,
            [&](TransportEventStreams& streams, bool first) {
                require(first == (sampled == 0), "first batch flag changed");
                require(
                    streams.size() == scratch.size(),
                    "event stream count changed");
                for (auto* event : scratch) {
                    event->resize(multiplicities[sampled]);
                    if (!event->empty()) event->front().pid = sampled + 1;
                    ++sampled;
                }
            });
        require(consumed == count, "a buffered event was lost");
        if (count > 0) {
            require(
                scratch.size() == 1 && scratch.front()->size() == 1
                    && scratch.front()->front().pid == 211,
                "the last transported event was not retained");
        } else {
            require(
                scratch.empty(),
                "zero requested events left an event in memory");
        }
    } catch (...) {
        for (auto* event : scratch) delete event;
        throw;
    }
    for (auto* event : scratch) delete event;
}

}  // namespace

int main() {
    try {
        check_batches(
            {13000, 12500, 12000, 12500, 60000, 0, 25}, {4, 4, 4, 4, 7, 7, 7});
        check_batches({50000, 60000}, {1, 2});
        check_batches({49999, 2, 1}, {2, 2, 3});
        check_batches({0, 0, 0}, {3, 3, 3});
        std::vector<int> empty_event_batches(10242, 10242);
        std::fill_n(empty_event_batches.begin(), 10000, 10241);
        check_batches(std::vector<std::size_t>(10242, 0), empty_event_batches);
        check_batches({}, {});
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
