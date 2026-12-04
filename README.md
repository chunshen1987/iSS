iSS
===

Monte Carlo sampler for particle distribution from Cooper-Frye freeze-out procedure

Resonance decays (`perform_decays = 1`)
---------------------------------------

A decay channel is drawn with the table's branching ratios, normalised over
the channels the mother can reach at its pole mass. A channel that is closed
at the daughters' pole masses is reached by giving its broad daughters (width
above 0.1 MeV) masses from their Breit-Wigner distributions, each no lower
than the mass at which all of its own channels stay open, so that the
daughter keeps the table's branching ratios; a channel that cannot be reached
that way (e.g. a0(980), f0(980) -> K Kbar in `pdg-s95pv1.dat`) is skipped and
its share goes to the others. A particle that is below all of its channels
is kept in the final state, and the number of such particles is reported at
the end of the run; with the shipped tables this does not happen, because a
daughter is never given a mass at which it cannot decay. A negative number
of daughters (how
`pdg-urqmd_v3.3+.dat` and `pdg-s95pv1.dat` mark closed channels) is read as
its absolute value. Two- and three-body channels use the original routines and
random-number sequence; four- and five-body ones are uniform in phase space
(Raubold-Lynch).

Direct UrQMD output
-------------------

Set `use_UrQMD_format = 1` to write sampled events in UrQMD's restart
format to `fort.14` in the working directory. Pass that file to UrQMD as
`ftn10` in place of the file normally produced by `osc2u`. The option takes
priority over OSCAR, gzip, and binary event output and works with
`MC_sampling = 1` through `4`. It holds sampled events in memory while
writing and omits empty samples.

Use `afterburner_type = 1` to select the UrQMD particle table. The writer
reports an error if a sampled PDG ID has no UrQMD mapping. Update the
third line of `iSS_tables/OSCAR_header.txt` for the projectile, target,
reference frame, and lab kinetic energy per nucleon. The shipped header
describes Au+Au at 100 GeV per nucleon in the equal-speed frame. As in
`osc2u`, the impact parameter is zero and the frame setting describes the
sampled momenta. The writer back-propagates the hadrons to time zero and
records their original hadronization times for UrQMD.

In-memory UrQMD transport
------------------------

Build the optional UrQMD 3.4 interface with GNU Fortran and `patch`.
CMake looks for local sources in `urqmd_code/urqmd/src` by default.
Set `ISS_URQMD_SOURCE_DIR` to the updated checkout's `urqmd/src` directory
to build from local sources. Otherwise CMake fetches the pinned GitHub
revision into `build/_deps/urqmd_afterburner-a70cf21` and reuses it on later
runs. [UrQMD source revision](https://github.com/chunshen1987/urqmd_afterburner/commit/a70cf217576c9f59f19bbc93502eb3499e036b44)

```sh
cmake -S . -B build -DISS_ENABLE_URQMD=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Set `run_urqmd_in_memory = 1` and `afterburner_type = 1` in
`iSS_parameters.dat`. This works with `MC_sampling = 1` through `4`.
The optional microcanonical mode also supports UrQMD in memory.
iSS samples events in groups to reuse per-species calculations. It buffers
whole events until they contain at least 50,000 particles, then runs UrQMD
on each event in order and writes its final particles. The last batch can
be smaller. The run uses `number_of_repeated_sampling`
or the existing adaptive event count in sampling modes 2 and 4. Enabled
sampler checks accumulate statistics from each sample before transport.

The in-memory mode skips OSCAR, file 14, and per-species sample files.
Standalone `use_UrQMD_format = 1` writes extended unit 14 records with the
original iSS production point. The selected in-memory
`use_gzip_format` or `use_binary_format` output contains one record per event,
including empty events. The disk record gives the last interaction point
of each final hadron, or its original emission point if it never interacted.
The iSS event getters return positions at the end of the cascade and expose
only the last transported event at index 0 after a disk-output run. Set both
format switches to `0` to retain all transported events in memory. UrQMD
can still read or create its initialization table cache (`tables.dat`).

`urqmd_duration` and `urqmd_max_step` are in fm/c and default to `8000`.
`urqmd_seed = -1` (the default) uses iSS's resolved `randomSeed` for the
first transport event. When `randomSeed = -1`, both modules use the same
seed taken from the local system clock. Set a positive `urqmd_seed` to
override the transport seed. UrQMD transport accepts seeds from 1 through
2,147,483,398. The linked cascade uses UrQMD's default physics options and
the supplied burner file's `ctp 22 1.0` setting. It evolves particles in the
frame of the input samples.

C++ callers can link the UrQMD-enabled `libiSS` and include the event wrapper
from `src`. The wrapper serializes access to UrQMD's shared Fortran state.

```cpp
#include "urqmd_transport.h"

UrqmdTransport transport(20.0, 5.0, 123987);
auto result = transport.evolve(sample);  // sample is a std::vector<iSS_Hadron>
// result.particles contains the final event.
```

In-memory SMASH transport
------------------------

The optional iSS build requires CMake 3.28 or newer, a C++17 compiler, and
the Eigen3 and GSL development packages. CMake first looks for a usable
SMASH 3.4.2 Core installation and its PYTHIA 8.316 dependency. If that
installation is unavailable, configure runs a script that downloads and
builds SMASH and, when needed, PYTHIA. The fallback uses Git, curl, and
GNU Make. The fallback builds SMASH without `-march=native`, so the library
runs on CPUs other than the build machine's. [SMASH 3.4.2 installation guide](https://github.com/smash-transport/smash/blob/SMASH-3.4.2/INSTALL.md)

```sh
cmake -S . -B build-smash -DISS_ENABLE_SMASH=ON
cmake --build build-smash -j
ctest --test-dir build-smash --output-on-failure
```

Use `CMAKE_PREFIX_PATH` for installations outside CMake's standard search
paths. If only PYTHIA is installed, pass its installation root with
`-DPYTHIA_ROOT_DIR=/path/to/pythia8316`. The fallback builds SMASH and
PYTHIA with one job by default to limit peak memory use. For an existing
build directory, rerun configure with `-DISS_SMASH_BUILD_JOBS=1` to replace
the cached job count. Set a larger value explicitly to build dependencies
in parallel.
The first configure can take several minutes. Later configures reuse the
dependencies in `build-smash/_deps/iss-smash`, including PYTHIA's runtime
XML data and the dependency build logs.

Set `afterburner_type = 2` and `run_smash_in_memory = 1`. Keep
`run_urqmd_in_memory = 0`. Both backends can be compiled into the same iSS
build. SMASH supports sampling modes 1 through 4 and the optional mode 5.
It uses the same event streaming, binary and gzip output, and in-memory getters described
above. iSS hands sampled resonances to SMASH for decay.

`smash_end_time` is the absolute end time in the sampling frame in fm/c
and must be later than every sampled emission time. Its default is `8000`.
SMASH uses its default List-mode collision physics, timestepless evolution,
and final decays. With `smash_seed = -1` the first nonempty event uses the
resolved iSS seed. Set a positive integer to override it. Empty events
leave the transport seed sequence intact.

Set the optional environment variable `ISS_SMASH_TABULATIONS` to a
writable directory to reuse SMASH's cross-section integral cache on later
runs. Otherwise the integrals are calculated in memory once per process.
Pythia's XML data must remain available at the path used to build SMASH.

After `cmake --install build-smash` or `make install` from that build
directory, the root `iSS.e` loads iSS's library from `lib/` and finds SMASH
at the location selected by CMake. Keep the dependency directory available
when using the automatically built SMASH.

C++ callers can link the enabled `libiSS` and include `smash_transport.h`
from `src`. `SmashTransport(end_time, seed).evolve(sample)` returns the
final event as a `std::vector<iSS_Hadron>`.

## In-memory JAM2 transport

```sh
cmake -S . -B build-jam -DISS_ENABLE_JAM=ON
cmake --build build-jam --parallel 3
./build-jam/src/iSS.e iSS_parameters.dat results surface.dat \
  afterburner_type=3 run_jam_in_memory=1
```

CMake can fetch the pinned JAM2 source and its modified PYTHIA 8.244mod2.
Set `ISS_JAM_SOURCE_DIR` and `ISS_JAM_PYTHIA_SOURCE_DIR` to use local source
trees. The JAM2 build uses its own PYTHIA library and XML data alongside
SMASH's. Keep the JAM2 dependency data available after installation or set
`ISS_JAM_PYTHIA8DATA` to the modified PYTHIA `xmldoc` directory.
[JAM2 source and dependency instructions](https://github.com/ynara305/jam2.0)

Enable one in-memory backend per run. Selecting `afterburner_type=3`
uses `chosen_particles_JAM.dat` and `pdg-JAM.dat`. With `regulateEOS=1`,
T and μ are taken from the JAM HRG tables
(`iSS_tables/EOS_tables/*-JAM.dat`). In-memory JAM
checks the selected IDs against its particle registry. It accepts
`MC_sampling=1` through `4` and the optional mode `5`.
The binary and gzip files contain the final particle momenta and last
interaction points, or the original emission points for free-streaming
hadrons. Set both file formats to `0` to retain the transported events in
memory. `jam_duration`, `jam_max_step`, and `jam_seed`
are defined in `iSS_parameters.dat`. JAM2 caches its cross-section tables
in the working directory by default. Set `ISS_JAM_TABULATIONS` to reuse
them across working directories.
[Integration details](doc/jam_in_memory_transport.md)

## Microcanonical Cooper–Frye sampling

Build the optional interface and run iSS with `MC_sampling=5`.

```sh
cmake -S . -B build-microcanonical -DISS_ENABLE_MICROCANONICAL=ON
cmake --build build-microcanonical --parallel 2
./build-microcanonical/src/iSS.e iSS_parameters.dat results surface.dat MC_sampling=5
```

CMake downloads the pinned sampler, which bundles its vector, particle-ID,
and RNG utilities. For a local build, set `ISS_MICROCANONICAL_SOURCE_DIR`
to an updated sampler checkout with the bundled utilities. The SMASH
cascade and PYTHIA are required only when `ISS_ENABLE_SMASH` is enabled.
Enable `ISS_ENABLE_URQMD` or `ISS_ENABLE_SMASH` alongside mode 5 to use the
respective in-memory transport settings above. `ISS_ENABLE_JAM` can also
be combined with the microcanonical sampler.

Mode 5 uses iSS's loaded freeze-out surface and the chosen species for
`afterburner_type`. For boost-invariant input, it integrates over
`eta_s_LB` to `eta_s_RB` using bins no wider than `microcanonical_delta_eta`.
For 3+1D surfaces, it uses the cells' spacetime rapidities directly. The
sampled four-momenta cover the full momentum space. The sampler generates
`number_of_repeated_sampling` events from one Markov chain initialized with
`randomSeed`. `microcanonical_patch_energy` controls the target energy per
patch in GeV. The warmup, interval, and mass cutoff are configurable in
`iSS_parameters.dat`.

Mode 5 uses chemical-equilibrium Boltzmann sampling. It supports the existing
binary and gzip formats, standalone `fort.14` output, and the C++ event
getters. Resonance decays can be handled by the selected afterburner. See
[the integration report](doc/microcanonical_sampling.md) for assumptions,
supported settings, and conservation checks.
