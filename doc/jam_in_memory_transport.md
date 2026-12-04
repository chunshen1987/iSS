# JAM2 in-memory transport

The optional `ISS_ENABLE_JAM` build adds JAM2 2.0097 from
`ynara305/jam2.0` at revision `a8399018b8028e609b327aaf7fe27b413a7ab097`.
CMake builds it with the upstream modified PYTHIA 8.244mod2 archive, pinned
by SHA-256. The wrapper and its dependencies use a separate PYTHIA
namespace so they can coexist with SMASH and PYTHIA 8.316 in one `libiSS`.
The local-source options use build-tree copies of the files that need
adaptation. [JAM2 revision](https://github.com/ynara305/jam2.0/tree/a8399018b8028e609b327aaf7fe27b413a7ab097)

## Event flow and conventions

- Set `afterburner_type=3` and `run_jam_in_memory=1`. JAM consumes the
  same iSS events as the other in-memory transports. iSS passes complete
  events in order and writes the returned particles using its existing
  binary or gzip writer. Event getters also work with JAM.
- JAM's user initial-condition hook imports the sampled PDG IDs, masses,
  and double-precision momenta. The input production point supplies the
  formation time. The wrapper moves the propagation position to the common
  start at zero using `r_start = r_emission − t_emission p/E`, keeping the
  production vertex and suppressing interactions before formation. Energies,
  masses, and momentum components are in GeV, positions in fm, and times
  in fm/c in the sampling frame, with `c = 1`.
- JAM runs the geometric hadron cascade (`Cascade:model=1`) with the
  upstream cascade example's stable-particle choices and final decays.
  Sampler-side resonance decays are left to JAM when the in-memory option
  is enabled. Selecting `afterburner_type=3` uses the JAM sampling and
  resonance tables, and the JAM HRG tables for EOS regulation. The wrapper checks JAM's
  PDG table and collision registry before sampling and reports the
  number of supported chosen species. It uses the input masses without
  resampling them. [JAM2 particle tables](jam_particle_tables.md)
- The disk record uses JAM's last vertex and final momentum. The in-memory
  result uses the final propagated position. Free-streaming hadrons carry
  their emission positions on disk. The binary and gzip layouts are the
  same as with UrQMD and SMASH.
- `jam_duration` is the end time measured from zero. The wrapper uses
  equal steps no larger than `jam_max_step`, subject to JAM's 0.01 fm/c
  minimum step and the requirement of at least two steps. Choose a duration
  later than the latest emission time. iSS initializes JAM's PYTHIA with
  a fixed reference center-of-mass energy of 200 GeV. JAM gets the energy
  of each afterburner collision from the incoming hadron pair.
  `jam_seed=-1`
  inherits iSS's seed, mapped to JAM's positive seed range when necessary.
- JAM builds its cross-section caches `BWintjam2a.dat` and `BWintjam2b.dat`
  in the working directory, or under `ISS_JAM_TABULATIONS` when set. iSS
  publishes newly generated files after successful JAM initialization.

## Verification

```sh
cmake -S . -B build-jam -DISS_ENABLE_JAM=ON \
  -DISS_ENABLE_URQMD=ON -DISS_ENABLE_SMASH=ON -DISS_ENABLE_MICROCANONICAL=ON
cmake --build build-jam --parallel 3
ctest --test-dir build-jam --output-on-failure -j2
```

The direct JAM test uses seed 4242 and runs a stable proton, a pair whose
closest approach predates both emission times, an elastic proton pair,
and a charged rho. It checks production and interaction points, energy
conservation, and event isolation. The CLI fixture takes a MUSIC cell
from `tests/testViscousOneFluidCell3.dat`, uses seed 1729, and checks
the 200 GeV reference, disk output, and fixed-seed replay. It runs modes 1–4
and mode 5 when enabled. A separate 3+1D smoke run used the same cell at
proper time 1 fm/c with normal weight 120, the standard s95p-v1 selection,
seed 1729, and a 50 fm/c cascade. JAM accepted 289 of 319 selected entries
and processed both requested events.

The build was tested with the local JAM checkout and the downloaded
modified PYTHIA source. Configure-time JAM fetching was also tested using
a local Git mirror of the pinned revision. All eight CTest tests passed
with JAM, UrQMD, SMASH, and microcanonical sampling enabled. The combined
tests supplied
`PYTHIA8DATA` for SMASH and used JAM's private XML path in the same build.
The 3+1D smoke run also succeeded with an empty cache directory and
published both cross-section tables.
The default build without JAM produced the expected diagnostic when
`run_jam_in_memory=1` was selected. These tests cover the interface and
small event histories. They provide no production-scale performance
comparison or JAM-specific equation of state.
