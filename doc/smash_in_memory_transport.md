# SMASH 3.4.2 in-memory transport

iSS can pass a sampled hadron event directly to the linked SMASH Core library.
The bridge uses SMASH's `Experiment` with a List-mode initializer that accepts
particles in memory. The same event sink serves UrQMD and SMASH, including
pre-transport sampler checks, gzip and binary final-state output, and the
in-memory event getters. With both output formats disabled all final events are
retained. With a disk output format enabled the getters expose the last final
event at index 0. Both backends can be compiled into one build and the run
selects one per invocation.

## Build and run

The local test used GNU C++ and Fortran 15.2, CMake 4.2.3, GSL 2.8, and Eigen
3.4.0. I downloaded SMASH tag `SMASH-3.4.2` at commit `d5713070acbd`, Pythia
8.316, and the Ubuntu Eigen development package. SMASH supplies its bundled
YAML and integration libraries. The local dependencies and build trees below
are in `/tmp`. Use a persistent prefix for an installation that must survive
temporary-directory cleanup.

```sh
git -c init.defaultBranch=main init --quiet /tmp/iss-smash-3.4.2
git -C /tmp/iss-smash-3.4.2 fetch --depth 1 --no-tags \
  https://github.com/smash-transport/smash.git \
  d5713070acbd3f124b312ca1fe8056478f5d2cc8 \
  refs/tags/SMASH-3.4.2:refs/tags/SMASH-3.4.2
git -C /tmp/iss-smash-3.4.2 checkout --quiet --detach \
  d5713070acbd3f124b312ca1fe8056478f5d2cc8
curl -fL https://pythia.org/releases/pythia83/pythia8316.tgz \
  -o /tmp/iss-pythia8316.tgz
tar xf /tmp/iss-pythia8316.tgz -C /tmp
(
  cd /tmp/pythia8316
  ./configure --cxx-common='-std=c++17 -march=native -O3 -fPIC -pthread'
  make -j8
)
(
  cd /tmp
  apt-get download libeigen3-dev
  dpkg-deb -x libeigen3-dev_3.4.0-5_all.deb iss-smash-eigen
)
cmake -S /tmp/iss-smash-3.4.2 -B /tmp/iss-smash-upstream-build \
  -DCMAKE_INSTALL_PREFIX=/tmp/iss-smash-install \
  -DCMAKE_PREFIX_PATH=/tmp/iss-smash-eigen/usr \
  -DPythia_CONFIG_EXECUTABLE=/tmp/pythia8316/bin/pythia8-config \
  -DPythia_LIBRARY=/tmp/pythia8316/lib/libpythia8.a \
  -DTRY_USE_ROOT=OFF -DTRY_USE_HEPMC=OFF
cmake --build /tmp/iss-smash-upstream-build --parallel 4
cmake --install /tmp/iss-smash-upstream-build

cmake -S . -B /tmp/iss-smash-coupled \
  -DISS_ENABLE_SMASH=ON -DISS_ENABLE_URQMD=ON \
  -DISS_URQMD_SOURCE_DIR="$PWD/build/_deps/urqmd_afterburner-68bbc9f/urqmd/src" \
  -DPythia_LIBRARY=/tmp/pythia8316/lib/libpythia8.a \
  -DCMAKE_PREFIX_PATH='/tmp/iss-smash-install/smash-3.4.2;/tmp/iss-smash-eigen/usr'
cmake --build /tmp/iss-smash-coupled --parallel 4
ctest --test-dir /tmp/iss-smash-coupled --output-on-failure
```

The UrQMD source path above refers to an existing checkout in this workspace.
For a SMASH-only build, omit the two UrQMD options. Set
`CMAKE_PREFIX_PATH` to the SMASH install prefix and any private dependency
prefixes. On systems with packaged Eigen, CMake can usually find it without a
prefix. Using Eigen's installed CMake config avoids a SMASH 3.4.2 find-module
issue on repeated configurations with cached Eigen 3.x. Keep the Pythia XML
directory available at its configured path at runtime.
[Upstream installation instructions](https://github.com/smash-transport/smash/blob/SMASH-3.4.2/INSTALL.md)

Run from the iSS repository root with an existing freeze-out surface.

```sh
ISS_SMASH_TABULATIONS=/tmp/iss-smash-tabulations \
  /tmp/iss-smash-coupled/src/iSS.e iSS_parameters.dat results surface.dat \
  afterburner_type=2 run_smash_in_memory=1 run_urqmd_in_memory=0 \
  MC_sampling=4 randomSeed=1 smash_seed=-1 smash_end_time=8000
```

The optional cache directory stores SMASH cross-section integrals. A cold start
without a cache took about 27 seconds on the test machine. A warm cache can
also be shared with standalone SMASH using its `-t` option.

## Physics and conventions

- Input positions and times are in fm and fm/c. Momentum, energy and mass are
  in GeV with `c = 1`, using signed decimal PDG IDs and the sampling frame.
- Evolution starts at the earliest emission time. For staggered emission,
  SMASH backpropagates particles to the common start and suppresses their
  interactions until their original formation times. `smash_end_time` is an
  absolute time in that frame. An event is rejected if any particle is
  emitted at or after that time.
- The bridge uses one SMASH ensemble with one test particle per physical
  particle, default vacuum cascade interactions, timestepless evolution, and
  final decays. SMASH's List-mode conversion applies its mass-shell correction
  where needed. iSS passes resonances to SMASH for decay. An unknown input PDG
  code is an error. Output contains SMASH's final positions, four-momenta and
  effective masses in iSS's single-precision records.
- A positive `smash_seed` overrides the resolved iSS seed. SMASH derives
  subsequent nonempty-event seeds with its native RNG sequence. Empty events
  return immediately and occupy one output record when writing to disk.

## Verification

The CLI regression uses the existing one-cell MUSIC surface, sets its volume
component in column 5 to 40, and samples PDGs 211 and 213 at iSS seed 1. It
exercises sampling modes 1 through 4, binary and gzip records, output
precedence, reproducibility of the first event, seed override, and empty
events at an end time of 1000 fm/c. The combined build passed all three CTest
tests, including both existing UrQMD regressions. A SMASH-only build with
`-Dlink_with_lib=OFF` also passed the CLI test. A default build without
SMASH compiled and returned status 1 with a clear diagnostic when the
SMASH runtime flag was requested.

I also ran the one-cell fixture with the full iSS SMASH sampling table, using
mode 4, three repeated samples, iSS and SMASH seed 1 for the initial event,
rapidity bounds −0.5 and 0.5, viscosity corrections and EOS regulation
disabled, and end time 1000 fm/c. The initial multiplicities were 87, 79
and 99. SMASH reported 146, 206 and 181 interactions including decays, and
the binary output contained 111, 112 and 134 final particles. SMASH's
initial and final total energies agreed at the log's 0.001 GeV precision
in each event.

For a direct comparison, I passed the following event to
`SmashTransport(20., 1729)` and to standalone SMASH 3.4.2 List mode at the same
seed. The file rows are in OSCAR2013 order after the header and event marker.

```text
#!OSCAR2013 particle_lists t x y z mass p0 px py pz pdg ID charge
# Units: fm fm fm fm GeV GeV GeV GeV GeV none none e
# iSS validation
# event 0 out 2
1 0 0 0 0.775 0.775 0 0 0 213 0 1
3 50 0 0 0.138 0.17217433 0.1 0 0 -211 1 -1
# event 0 end 0 impact 0 scattering_projectile_target no
```

Save the rows as `initial.oscar` and set the standalone YAML to the following
values. Run SMASH from the directory with that file.

```yaml
General: {Modus: List, Time_Step_Mode: None, End_Time: 20, Randomseed: 1729, Nevents: 1}
Output: {Particles: {Format: [Oscar2013]}}
Modi: {List: {File_Directory: ".", Filename: initial.oscar}}
```

```sh
smash -q -i config.yaml -o standalone -t tabulations
```

For the linked side, construct
`std::vector<iSS_Hadron>{{213, 0.775f, 0.775f, 0, 0, 0, 1, 0, 0, 0}, {-211, 0.138f, 0.17217433f, 0.1f, 0, 0, 3, 50, 0, 0}}`,
pass it to `evolve`, and print the returned particles. Compile the driver
using `-I src -L /tmp/iss-smash-coupled/src -Wl,-rpath,/tmp/iss-smash-coupled/src -liSS`.
In both runs the rho decayed and the later pion propagated freely. The final
PDGs were 111, −211 and 211, with final time 20 fm/c for all three. The
maximum component differences were 2.94 × 10⁻⁵ fm for position
and 1.2 × 10⁻⁸ GeV for mass and four-momentum. The respective
comparison tolerances were 5 × 10⁻⁵ fm and
5 × 10⁻⁸ GeV to allow for OSCAR print precision and iSS float
conversion.

## Remaining limitations

During integration, I compared the then-current iSS sampling table with
`smash -q -i config.yaml -t tabulations -x`, including the implied
antibaryon partners. SMASH 3.4.2 contained all 618 iSS table entries and all
400 selected IDs. Among the selected IDs, 136 resonance pole masses and
142 pole widths differed. The later
[SMASH 3.4.2 table update](smash_342_particle_table.md) imported the release
values. The checks here cover the interface and a small fixed-seed event.
Production-scale performance and observables relative to UrQMD remain
unmeasured.
