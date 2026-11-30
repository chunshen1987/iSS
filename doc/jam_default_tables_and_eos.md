# JAM particle table selection and EOS regulation

Selecting `afterburner_type=3` uses `chosen_particles_JAM.dat` for sampling
and `pdg-JAM.dat` for particle properties and optional iSS resonance decays.
The selected list comes from JAM2's hydrodynamic hadron table, with 326
signed IDs. The resonance table resolves to 333 signed IDs after iSS creates
antibaryon entries. Masses and widths are in GeV.
[JAM table generation and conventions](jam_particle_tables.md)

iSS sets `regulateEOS=0` for JAM before the HRG lookup because JAM HRG tables
are unavailable. The sampler uses the hydrodynamic surface's temperature and
chemical potentials in GeV and pressure in GeV/fm³. For MUSIC EOS 9 and 91,
the hadron-gas mismatch warning still identifies the EOS and the selected
afterburner. JAM takes precedence over the regulation normally enabled by
those mismatches.

The WSU shear and bulk corrections in mode 4 for MUSIC EOS 20 require
per-cell 4D HRG coefficients. With JAM, use `bulk_deltaf_kind=1` for a
correction based on the supplied surface, or set both
`include_deltaf_shear=0` and `include_deltaf_bulk=0`.

## Reproduce the verification

Configure from the iSS checkout with a local copy of the pinned JAM2 and
modified PYTHIA source. The CLI test uses the one-cell MUSIC fixture,
sets EOS 91 and requests `regulateEOS=1`. The full-list run uses sampler
mode 4 and transports three events with seed 1729, surface normal weight
24, and a 100 fm/c end time. Its scratch directory contains only the new
JAM particle tables. The other runs use a pion selection to exercise
each available sampling mode and the rejection of an unsupported ID.
The MUSIC text-surface test also checks
EOS 9, 14, 20, and 91 with both input regulation settings.

```sh
cmake -S . -B build-jam -DISS_ENABLE_JAM=ON \
  -DISS_JAM_SOURCE_DIR=/path/to/jam2.0 \
  -DISS_JAM_PYTHIA_SOURCE_DIR=/path/to/pythia-8.244mod2
cmake --build build-jam --parallel 3
OMP_NUM_THREADS=2 ctest --test-dir build-jam --output-on-failure
OMP_NUM_THREADS=2 python3 tests/TestMusicTextSurface.py build-jam/src/iSS.e
OMP_NUM_THREADS=2 python3 tests/TestMusicBinarySurface.py build-jam/src/iSS.e
```

All three CTest cases and both MUSIC surface regressions passed. The
mode 4 transport run recognized all 326 selected IDs and loaded all
333 resonance-table entries. The text-surface test verified that JAM
uses the supplied thermodynamic fields with either regulation setting
and that the UrQMD, SMASH, and PDG mismatch cases still enable regulation.

The sampler smoke commands in the [particle table report](jam_particle_tables.md#reproduce-the-sampler-smoke-tests)
exercise modes 2 and 4 with iSS decays using the same JAM table directly.
For the control, use the same executable and settings with
`afterburner_type=0 regulateEOS=0` and alias the JAM tables to
`chosen_particles_s95p-v1.dat` and `pdg-s95pv1.dat` in the scratch
directory. With seed 1729, the binary events matched byte for byte for
each mode. Mode 2 produced 374, 420, and 385 particles and mode 4
produced 373, 423, and 378.
