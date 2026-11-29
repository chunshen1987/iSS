# UrQMD GitHub integration

`ISS_ENABLE_URQMD=ON` builds the UrQMD 3.4 interface from
`chunshen1987/urqmd_afterburner` at revision
`68bbc9fef0dd659d237728d38b72a23d0e9a4671`. CMake uses
`ISS_URQMD_SOURCE_DIR` if it contains `urqmd.f`. Its default is
`urqmd_code/urqmd/src` in the iSS checkout. Otherwise it shallow-fetches
the pinned revision into `_deps/urqmd_afterburner-68bbc9f` in the build
directory. Later configures reuse that checkout. The new directory name
allows older build trees to retain their Bitbucket checkout while using
the pinned GitHub revision. An explicit local source override should
point at the updated `urqmd/src` directory. [Pinned source](https://github.com/chunshen1987/urqmd_afterburner/commit/68bbc9fef0dd659d237728d38b72a23d0e9a4671)

The event-loop patch retains the upstream guard that evaluates the pair
invariant energy only for two-particle collisions. The linked CMake target
also compiles the updated collision scheduler, decay and density routines,
and compiler fixes. The interface continues to supply its own event seed
and skips the standalone input-deck and event-file logic in memory.
[Upstream physics changes](https://github.com/chunshen1987/urqmd_afterburner/blob/68bbc9fef0dd659d237728d38b72a23d0e9a4671/doc/transport-physics-fixes.md)
[Upstream performance changes](https://github.com/chunshen1987/urqmd_afterburner/blob/68bbc9fef0dd659d237728d38b72a23d0e9a4671/doc/urqmd-performance.md)

## Production positions and restart records

The converter uses the iSS sample's production time as the absolute
formation time in the sampling frame. It propagates every imported
hadron to the common cascade start at zero using
`x_start = x_production − p_x t_production / E`, with the analogous
expressions for `y` and `z`. Coordinates are in fm, times in fm/c, and
the momentum components and energy are in GeV with `c = 1`. This also
covers small and negative production times. The imported resonance decay
clock still starts at formation and uses the converter's pole-width
draw. In-memory events initialize UrQMD's production-coordinate slots
before propagation. The returned `iSS_Hadron` records still report the
final cascade phase-space point.

With `use_UrQMD_format=1`, the unit 14 writer appends the 8-character
input UID placeholder and the four production coordinates in the same
16-character exponential fields as upstream `osc2u`. The prefix is
unchanged in layout. The extended input lets the standalone UrQMD reader
restore the production point for an unscattered hadron in its unit 13
output. [Upstream restart reader and writer](https://github.com/chunshen1987/urqmd_afterburner/blob/68bbc9fef0dd659d237728d38b72a23d0e9a4671/urqmd/src/output.f)

## Verification

```sh
cmake -S . -B build/urqmd-fetch-check -DISS_ENABLE_URQMD=ON \
  -DCMAKE_BUILD_TYPE=Release
cmake --build build/urqmd-fetch-check --parallel 3
ctest --test-dir build/urqmd-fetch-check --output-on-failure
OMP_NUM_THREADS=2 python3 tests/TestUrQMDOutput.py \
  build/urqmd-fetch-check/src/iSS.e
```

The C++ bridge test uses seed 4242 to check resonance decay, elastic
scattering, event reset, and replay. It also checks that a stable pion
produced at −2 fm/c propagates to the same 15 fm/c end time as other
events, with its position following the free-streaming trajectory. The
unit 14 test checks formation time, the extrapolated time-zero coordinates,
and all trailing production fields against iSS's OSCAR samples for
sampling modes 1–4 at seed 1.

I verified the local-source build and exercised the automatic fetch against
a local Git mirror of the GitHub checkout. The fetched `HEAD` matched the
pin. Reconfiguration reused it with Git discovery disabled. The UrQMD-only
build passed all three CTest tests, and the separate unit 14 comparison
passed in all four modes. The combined build with UrQMD, SMASH 3.4.2, and
microcanonical sampling passed all five CTest tests.

For a restart round trip, I wrote one charged pion with mass 0.138 GeV,
momentum `(0.2, 0, 0)` GeV, and production coordinates `(2, 3, 7, 13)`
using `iSS_data::write_urqmd_samples`. I ran the upstream `urqmd.e` built
with GNU Fortran 15.2.0 using `ftn09=deck.in ftn10=fort.14 ftn13=events.f13`,
a private copy of the UrQMD table cache, and the following deck.

```text
tim 15 15
rsd 4242
ctp 22 1.0
f14
f15
f16
f18
f19
f20
f30
xxx
```

Unit 13 reported the final coordinates `(15, 13.700042, 7, 13)` and the
original production coordinates `(2, 3, 7, 13)` in its last-interaction
fields. The final position agreed with free streaming to within 10⁻⁶ fm.

The upstream physics and performance reports describe their own
benchmark workloads. This integration does not benchmark heavy-ion
events or quantify how the revised cascade physics changes ensemble
observables.
