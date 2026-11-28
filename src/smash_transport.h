#ifndef SRC_SMASH_TRANSPORT_H_
#define SRC_SMASH_TRANSPORT_H_

#include <memory>
#include <vector>

#include "data_struct.h"

class SmashTransport {
  public:
    static bool available() noexcept;

    // Absolute end time in the sampling frame, in fm/c.
    SmashTransport(double end_time, int seed);
    ~SmashTransport();

    std::vector<iSS_Hadron> evolve(const std::vector<iSS_Hadron> &event);

  private:
    struct State;
    std::unique_ptr<State> state_;
};

#endif  // SRC_SMASH_TRANSPORT_H_
