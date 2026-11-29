#ifndef SRC_MICROCANONICAL_SAMPLER_H_
#define SRC_MICROCANONICAL_SAMPLER_H_

#include "sample_event_sink.h"

class ParameterReader;
class Table;

void sample_microcanonical_events(
    const std::vector<FO_surf>& surface,
    const std::vector<particle_info>& particles, Table& chosen_particles,
    ParameterReader& parameters, int seed, const SampleEventSink& consume);

#endif  // SRC_MICROCANONICAL_SAMPLER_H_
