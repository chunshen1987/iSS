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
    // Optionally collect the (t,x,y,z) last interaction points in result order.
    std::vector<iSS_Hadron> evolve(
        const std::vector<iSS_Hadron> &event,
        std::vector<iSS_data::Vec4> *last_interaction_points);

  private:
    struct State;
    std::unique_ptr<State> state_;
};

#endif  // SRC_SMASH_TRANSPORT_H_
