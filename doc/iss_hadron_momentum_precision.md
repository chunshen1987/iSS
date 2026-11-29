# Double-precision four-momentum in `iSS_Hadron`

`iSS_Hadron` stores `E`, `px`, `py`, and `pz` as doubles in GeV. The
conventional sampler preserves that precision when adding particles to memory,
as does FSSW. The in-memory SMASH and UrQMD bridges also retain it when they
return particles. The sampling formulas and mass-shell convention
`E² − px² − py² − pz² = m²` are unchanged.

The mass in GeV and the spacetime coordinates in fm (`c = 1`) remain floats.
The binary writer still emits the native integer PDG code and nine floats
per particle, rounding the four-momentum at serialization. Text writers use
the same formats as before. Code that links against iSS and uses
`iSS_Hadron` must be rebuilt because the struct layout changed. With the
tested Linux ABI, each in-memory record grows from 40 to 56 bytes.

## Numerical checks

I repeated the [mass-shell investigation](smash_mass_shell_warning.md) with
SMASH 3.4.2. For the synthetic charged pion (`m = 0.138`, `px = −0.62921`,
`py = 1.21386`, `pz = 15.0464424`, all in GeV), I computed energy from
`E = m_T cosh(asinh(pz / m_T))`, with `m_T = hypot(m, hypot(px, py))`, and
stored the four components directly as doubles. The magnitude of the stored
mass-shell residual fell from
`2.36 × 10⁻⁵` to `9.54 × 10⁻¹⁰ GeV²`, with the latter dominated by float
rounding of the mass. In a one-pion SMASH event with seed 1729 and end time
20 fm, all four components survived the round trip exactly and SMASH emitted
no mass-shell warning.

For the raw sampling comparison, I used seed 1729, four FSSW events, and two
OpenMP threads. The inputs were `tests/music_input_14` and
`tests/testViscousOneFluidCell3.dat` with the fifth column set to 200 and only
PDG 211 selected from the SMASH particle table. EOS regulation, viscous
corrections, decays, and transport were off. Residuals were evaluated in
double precision using the stored mass and momentum.

| Rapidity | Pions | Above `10⁻⁶ GeV²` before | Above `10⁻⁶ GeV²` after | Largest absolute residual after (GeV²) |
| --- | ---: | ---: | ---: | ---: |
| [−0.5, 0.5] | 259 | 0 | 0 | `9.54 × 10⁻¹⁰` |
| [−5, 5] | 2,827 | 925 | 0 | `9.55 × 10⁻¹⁰` |

## Regression checks

On a build with `ISS_ENABLE_SMASH=ON` and `ISS_ENABLE_URQMD=ON`, run the
transport tests from the repository root. The SMASH CLI test runs three
mode-4 pion events at seed 1 and rapidity `[-5, 5]`. The one-cell fixture uses
a proper time of 1 fm and a SMASH end time of 1000 fm. The test checks for the
absence of the warning and reads the resulting file using the established
binary layout. The decay test uses seed 1 and checks four-momentum conservation for
boosted mothers at Lorentz factors 3, 30, and 300, with a tolerance of
`10⁻¹²` times the mother's energy for each component.

```sh
cmake --build /tmp/iss-smash-coupled --parallel 2
ctest --test-dir /tmp/iss-smash-coupled --output-on-failure -j2

g++ -std=c++11 -O2 -Wall -Isrc tests/TestResonanceDecayAtRest.cpp \
  src/particle_decay.cpp src/Random.cpp -o /tmp/iss-double-test-decay
/tmp/iss-double-test-decay
```

All four transport tests and the standalone decay test passed. I also
built the `iSS.e` target with both afterburners disabled in
`/tmp/iss-format-default`.
