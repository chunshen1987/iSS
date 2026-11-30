#ifndef SRC_JAM_TRANSPORT_H_
#define SRC_JAM_TRANSPORT_H_

#include <memory>
#include <vector>

#include "data_struct.h"

class JamTransport {
  public:
    static constexpr int max_seed = 900000000;
    static bool available() noexcept;

    // Duration and max_step are in fm/c.
    JamTransport(double duration, double max_step, int seed);
    ~JamTransport();

    bool supports_particle(int pdg_id) const;

    std::vector<iSS_Hadron> evolve(
        const std::vector<iSS_Hadron>& event,
        std::vector<iSS_data::Vec4>* last_interaction_points = nullptr);

  private:
    struct State;
    std::unique_ptr<State> state_;
};

#endif  // SRC_JAM_TRANSPORT_H_
