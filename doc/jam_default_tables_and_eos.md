# JAM particle table selection and EOS regulation

Selecting `afterburner_type=3` uses `chosen_particles_JAM.dat` for sampling
and `pdg-JAM.dat` for particle properties and optional iSS resonance decays.
The selected list comes from JAM2's hydrodynamic hadron table, with 326
signed IDs. The resonance table resolves to 333 signed IDs after iSS creates
antibaryon entries. Masses and widths are in GeV.
[JAM table generation and conventions](jam_particle_tables.md)

**Update (2026-12-03):** JAM now has HRG tables:
`HRGEOS_PST-JAM.dat`, `HRGNEOS_B-JAM.dat` and `HRGNEOS_BQS-JAM.dat` in
`iSS_tables/EOS_tables/`. They were generated with the HadronResonanceGas code
from the JAM list filtered to the 326 sampled species (no leptons, and no
K_L or K_S, which duplicate K0 and anti-K0). JAM is now treated like the
other afterburners:

- For MUSIC EOS 9 and 91, the mismatch warning enables `regulateEOS = 1`.
- For EOS 12 and 14, the supplied regulation setting is honored and the
  lookup uses the JAM table.
- EOS 20 has only UrQMD tables, so `regulateEOS = 1` with JAM stops with
  an error, as it does for SMASH.

Checked with the one-cell fixture `tests/testViscousOneFluidCell3.dat`
(`afterburner_type=3`, `regulateEOS=1`, no δf, iSS built without the JAM
backend):

| EOS | T⁰⁰ sampled / surface (GeV/fm³) | nB sampled / surface |
|---|---|---|
| 14 | 0.30084 / 0.30050 | 5011.5 / 5000 |
| 9 | 0.30053 / 0.30050 | (μ = 0 table, no nB) |

**δf coefficients (2026-12-03):** `iSS_tables/deltaf_tables/jam/` holds
`NEoSBQS_22mom_deltafCoeff.dat` and `NEoSBQS_CE_deltafCoeff.dat` for the JAM
list. They are computed with HadronResonanceGas (`writeDeltafCoefficients2D`)
at the (T, μ) of `HRGNEOS_BQS-JAM.dat`. With `afterburner_type=3` and
`bulk_deltaf_kind` 20 or 21, iSS now reads them (before, it used the UrQMD
files). The UrQMD and SMASH files were regenerated the same way:

- Below e = 1.4 GeV/fm³ they agree with the old ones to 5 × 10⁻⁵ for UrQMD.
  For SMASH they agree to about 4 × 10⁻³, because the particle list changed.
- Above that, the old files came from EoS tables clamped at T = 0.19 GeV.

One-cell fixture `tests/testViscousOneFluidCell3.dat` with EOS 14,
`regulateEOS=1` and bulk δf (Π ≠ 0):

| afterburner | Txx sampled / surface, 22-mom | Txx, CE | nB, 22-mom / CE |
|---|---|---|---|
| UrQMD (1) | 0.04171 / 0.04169 | 0.04173 | 5011 / 5198 |
| SMASH (2) | 0.04111 / 0.04106 | 0.04112 | 5007 / 5188 |
| JAM (3) | 0.04166 / 0.04161 | 0.04169 | 5009 / 5198 |

The CE bulk correction does not preserve n, so nB is about 4% high with
CE. The old tables gave the same result. EOS 20 still has only UrQMD 4D
tables.

`TestMusicTextSurface.py` and `TestMusicBinarySurface.py` pass with the new
JAM cases. `TestJAMTransport.py` was updated for the new messages but not
run, because it needs the JAM2 backend.

The rest of this note describes the earlier behaviour, in which iSS set
`regulateEOS=0` for JAM because no JAM tables existed. In that mode the
sampler used the hydrodynamic surface's temperature and chemical
potentials.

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
