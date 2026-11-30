# External microcanonical sampler in iSS

`MC_sampling = 5` wraps Chun Shen’s fork of `microcanonical_cooper_frye`
at revision `da7157da5db9370619b0a4d88601f3d087ca04d7`. Enable it with
`ISS_ENABLE_MICROCANONICAL=ON`. CMake links the upstream library target,
which bundles its own PDG, vector, and RNG utilities. The mode 5 build
fetches the sampler repository alone. A local checkout at this revision
can be provided through `ISS_MICROCANONICAL_SOURCE_DIR`.
[Sampler revision](https://github.com/chunshen1987/microcanonical_cooper_frye/commit/da7157da5db9370619b0a4d88601f3d087ca04d7)

This revision raises the sampler's CMake minimum to 3.15 and replaces a
C-style cast in the binary MUSIC reader with `reinterpret_cast`. The
reader still reads the same 34 floats per cell.

iSS builds the upstream library as a position-independent static library.
The bundled utility symbols remain in a private namespace so the SMASH
cascade can use its own library and RNG in a combined build. The bundled
RNG supports draws with a single possible outcome, which removes the
earlier iSS compatibility patch. Its draw sequence can differ from the
previous integration at the same seed. The Markov-chain code runs serially
because upstream shares mutable state.

## Surface, species, and events

- The wrapper uses the freeze-out cells already read and regulated by iSS.
  It adapts them to the external library’s 34-float MUSIC interface using a
  private temporary directory, which it removes after the upstream reader
  loads the inputs. The reader converts the Milne coordinates, surface
  normals, and flow to Cartesian components. The downstream event uses
  Cartesian spacetime coordinates in fm and four-momenta in GeV with
  `c = 1`, retaining double precision for energy and momentum in memory.
- For 3+1D input the cell normals are already integrated. For boost-invariant
  input the wrapper uses equal-width midpoint bins over `[eta_s_LB, eta_s_RB]`
  and scales each replica’s normal by its bin width. The maximum bin width
  is `microcanonical_delta_eta`, which defaults to 0.4. `y_LB` and `y_RB`
  do not cut the emitted momentum distribution, since a cut would change
  the sample’s conserved quantities.
- The external calculation sets the patch’s target four-momentum and
  rounded baryon number, strangeness, and electric charge from the selected
  equilibrium gas, local temperature, flow, normal, and `muB`, `muS`, and
  `muQ`. These are the equilibrium fluxes of the selected species, which
  can differ from the hydrodynamic flux calculated with another equation
  of state or dissipative terms. The wrapper uses iSS’s chosen species
  for the configured afterburner, subject to the upstream hadron category
  and the pole-mass cutoff `microcanonical_max_mass` (default 2.5 GeV).
  Four legacy UrQMD baryon IDs use upstream aliases internally and are
  translated back before output and transport.
- A run seeds the chains from the resolved `randomSeed`, initializes and
  warms each patch once, and emits `number_of_repeated_sampling` events
  after the configured Markov intervals. Mode 5 passes each complete event
  to the existing transport sink as soon as the chains produce it. It
  supports the same in-memory UrQMD and SMASH switches, binary and gzip
  output, and final-event getters. Without transport, binary, gzip, and
  UrQMD `fort.14` output use the existing writers. The getters retain the
  standalone samples.

## Verification

Build mode 5 on its own to reproduce the sampler regression. Add
`-DISS_ENABLE_URQMD=ON -DISS_ENABLE_SMASH=ON -DISS_ENABLE_JAM=ON` to exercise
the combined transport build.
Existing installations and local checkouts can be selected through the
CMake cache.

```sh
cmake -S . -B build-microcanonical -DISS_ENABLE_MICROCANONICAL=ON
cmake --build build-microcanonical --parallel 3
ctest --test-dir build-microcanonical --output-on-failure -j2
```

The mode 5 regression starts from `tests/testViscousOneFluidCell3.dat` and
`tests/music_input_14`, with modifications specified in
`tests/TestMicrocanonicalSampling.py`. It uses seed 1729, 1,000 warmup
steps, 100 between samples, and three events. For one 3+1D cell at
`eta = 0.7` and for a boost-invariant slab split into patches, it compares
each event’s total four-momentum to a numerical integral of the
equilibrium pion gas. The absolute tolerance is `3 × 10⁻⁵ GeV` per
component after binary serialization. It checks exact total charge,
the mass shell, Cartesian emission coordinates, a zero-normal surface,
and bitwise equality for a repeated 3+1D run with the same seed. A dilute
one-cell case verifies three events through each transport backend.

At `da7157d`, I verified the FetchContent checkout and rebuilt with
UrQMD, SMASH, and JAM enabled. All eight CTest cases passed, including
the mode 5 conservation and reproducibility checks, the mode 5 handoffs
to UrQMD and SMASH, and mode 5 in the JAM CLI regression.

The earlier bundled-utilities revision (`a14d61e`) passed the standalone
mode 5 test using a local checkout and a clean FetchContent build with
`link_with_lib=OFF`. The
FetchContent test allowed Git access only to a local mirror of the pinned
sampler repository and populated just that dependency. The standalone
`libiSS.so` has no SMASH, PYTHIA, or sampler shared-library dependency.
The previous source revision was rejected with an upgrade message before
its CMake project could run. The combined build passed all five CTest
tests with locally installed UrQMD 3.4, SMASH 3.4.2, and PYTHIA 8.316.

During the initial wrapper development, startup smoke tests with the
shipped UrQMD, SMASH, and s95p-v1 species selections generated events at
seed 1729. Standalone gzip and `fort.14` each contained the three requested
events. The default build reported that mode 5 requires the optional CMake
flag.

## Limits

The wrapper uses the upstream executable’s Boltzmann convention. Viscous
corrections, partial chemical equilibrium, adaptive sample counts,
sampler-side decays and spectators, the iSS charge-pairing option, and
standalone OSCAR output are outside mode 5. The patch must have enough
future-timelike momentum and a species list that can initialize the
required quantum numbers and at least two particles. Very small patches
can require a larger patch target. The warmup and interval are workload
dependent. The regression tests verify conservation and the transport
handoff, with no claim about Markov-chain equilibration or real-surface
performance. The transport smoke test uses a low occupancy because all
its particles start at the same spatial point. The initial higher-density
fixture did not finish promptly in UrQMD, while standalone sampling of that
fixture completed.
