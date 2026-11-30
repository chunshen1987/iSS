# UrQMD collision search update

iSS now fetches UrQMD 3.4 at `a70cf217576c9f59f19bbc93502eb3499e036b44`
when no local source directory is available. The revision-specific build
directory lets CMake fetch the new source alongside older checkouts. For an
offline build, point `ISS_URQMD_SOURCE_DIR` at this revision's `urqmd/src`.
[Upstream commit](https://github.com/chunshen1987/urqmd_afterburner/commit/a70cf217576c9f59f19bbc93502eb3499e036b44)

The upstream optimization caches on-shell energies in GeV and velocities in
units of `c` in the computational frame. For a single image, it rejects
pairs whose closest approach falls outside `0 < t < tmin`, with times in
fm/c. The periodic search still evaluates each image. The refreshed iSS
patch retains the `motion` array, its refresh after scattering, and the new
collision scheduler calls in the in-memory cascade.
[Upstream validation and benchmarks](https://github.com/chunshen1987/urqmd_afterburner/blob/a70cf217576c9f59f19bbc93502eb3499e036b44/doc/urqmd-performance.md)

## Verification

```sh
cmake -S . -B build/urqmd-a70cf21-check -DISS_ENABLE_URQMD=ON \
  -DCMAKE_BUILD_TYPE=Release
git -C build/urqmd-a70cf21-check/_deps/urqmd_afterburner-a70cf21 rev-parse HEAD
cmake --build build/urqmd-a70cf21-check --parallel 6
ctest --test-dir build/urqmd-a70cf21-check --output-on-failure
OMP_NUM_THREADS=2 python3 tests/TestUrQMDOutput.py \
  build/urqmd-a70cf21-check/src/iSS.e
```

The fetched checkout matched the requested SHA. Configuration reused it with
`CMAKE_DISABLE_FIND_PACKAGE_Git=ON`. A separate configure with
`ISS_URQMD_SOURCE_DIR` pointing at the fetched `urqmd/src` also succeeded.

The Release build with GNU Fortran 15.2.0 passed all three CTest tests.
The bridge test uses seed 4242 for resonance decay, proton scattering, event
reset, and replay. The CLI integration uses seed 1 with a one-cell surface
and a 20 fm/c cascade with steps of up to 5 fm/c. It also checks explicit
seed 17 and byte-for-byte replay of a clock-seeded run. The separate unit 14
output comparison against OSCAR samples passed for sampling modes 1–4 with
seed 1.

The iSS checks cover the integration fixtures above. The performance and
prior-revision output comparisons are from the upstream standalone runs.
