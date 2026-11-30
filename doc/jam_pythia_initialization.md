# JAM PYTHIA initialization

iSS initializes JAM's PYTHIA at a fixed reference center-of-mass energy
of 200 GeV and removes `jam_beam_energy` from the iSS parameter file.
JAM computes each colliding pair's invariant energy
`sqrt((p1 + p2)^2)` in GeV from the sampled hadron four-momenta, using
natural units. The reference value configures the transport instance at
startup. It keeps the value previously used by default.
[JAM2 pair kinematics](https://github.com/ynara305/jam2.0/blob/a8399018b8028e609b327aaf7fe27b413a7ab097/jam2/interaction/JPythia.cxx#L77)

## Verification

The JAM CLI regression checks that JAM prints the 200 GeV reference
without an iSS beam-energy setting. It also checks fixed-seed replay
with seed 1729, and the direct transport test checks free propagation,
scattering, and decay with seed 4242.
All three JAM-enabled CTest cases passed, as did the syntax check with
JAM disabled. The CLI case completed in 95 seconds with the fixed
reference.

```sh
cmake -S . -B build-jam -DISS_ENABLE_JAM=ON
cmake --build build-jam --parallel 3
OMP_NUM_THREADS=2 ctest --test-dir build-jam --output-on-failure
c++ -std=c++11 -Isrc -fsyntax-only src/jam_transport.cpp
```
