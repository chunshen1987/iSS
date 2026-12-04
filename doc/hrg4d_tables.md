# HRG4D tables for EoS 20 (format version 3)

**Date:** 2026-12-04

The 4D EoS (`EOS_4D`, `src/eos_4D.{h,cpp}`) reads tables made by `particleList::invertSystemEOS4D` in `../HadronResonanceGas`. That repository's `doc/2026-12-04-hrg4d-grid-scheme.md` and `doc/2026-12-04-hrg4d-fibered-grid-and-series.md` record the studies behind the grid.

The tables cover the chemical-potential box |μB| ≤ 0.8, |μQ| ≤ 0.10, |μS| ≤ 0.30 GeV at every e in [0.01, 1] GeV/fm³. This includes cells with finite nQ (or nS) and nB ≈ 0. The box keeps μQ 40 MeV below the π⁺ mass and μQ + μS 94 MeV below the K⁺ mass: closer to condensation T and μ change sharply with the densities, and the interpolation errors grow.

The tables are not in git. iSS ignores `iSS_tables/EOS_tables/HRG4D-*.bin` and `iSS_tables/deltaf_tables/*/HRG4D_*_deltafCoeff.bin`; they are downloaded separately.

## Format

All values are float32. A file holds:

```
header (16 values):
  {version = 3, m_N [GeV], Nx, number of blocks,
   x0, zB0, zQ0, zS0, dx, dzB, dzQ, dzS, Nx, NzB, NzQ, NzS}
charge maps:  Nx row-major 3x3 matrices G, one per x node
blocks:       one value per grid node each
```

The grid is uniform in

```
x   = ln(e / (GeV/fm^3))
z_b = sum_a y_a G_ab(x),     y = m_N (nB, nQ, nS) / e
```

with e in GeV/fm³, n in fm⁻³ and m_N = 0.938 GeV. G(x) is linear in x between the nodes and constant beyond them. Within a block zB varies fastest and x slowest: index = ((ix·NzS + iS)·NzQ + iQ)·NzB + iB.

| File | Blocks |
|---|---|
| `iSS_tables/EOS_tables/HRG4D-<list>.bin` | T [GeV], P/e, μB, μQ, μS [GeV] |
| `iSS_tables/deltaf_tables/<folder>/HRG4D_CE_deltafCoeff.bin` | ĉ², ζ̂, η̂ |
| `iSS_tables/deltaf_tables/<folder>/HRG4D_22mom_deltafCoeff.bin` | ε_shear, ε_Π,uu, ε_Π,tr, ε_Π,B, ε_Π,S, ε_Π,Q |

**Which files iSS reads:** `<list>` and `<folder>` follow the afterburner.

| Afterburner | `<list>` | `<folder>` |
|---|---|---|
| UrQMD | `urqmd_v3.3+` | `urqmd` |
| SMASH | `SMASH` | `smash` |
| JAM | `JAM` | `jam` |
| PDG decays | `s95pv1` | `s95pv1` |

**Validation on read:**
- The reader checks the version, that Nx matches the e axis, the axes (at least 4 points each), finite charge maps and the exact payload size.
- The δf files must have the EoS file's header (apart from the block count) and the same charge maps.
- Tables of earlier formats are rejected with "not an HRG4D table of version 3".

## Lookup

The reader interpolates with local cubics (Catmull-Rom) on the 4⁴ = 256 nodes around a point. In the edge cells of an axis it uses the cubic through the 4 nodes nearest the edge.

**Overshoot limiter.** A cubic can overshoot, so each lookup checks every EoS quantity (T, P/e, μB, μQ, μS) against the range of the 16 corners of its cell. If any quantity falls outside, that lookup uses multilinear interpolation in the cell, for every quantity including the δf coefficients.
- **Where it fires:** mostly at the edge of the reachable region, where unreachable nodes hold clamped values.
- **What it guarantees:** the chemical potentials stay within those of the nodes, which stay at least 10 MeV below every boson mass. Over 100,000 random densities, including unreachable ones, the closest approaches were 10 MeV for π, 7 MeV for K⁺ (μQ + μS) and 14 MeV for K⁰. Without the limiter, μS went 8 MeV past the K⁰ mass.

**Points outside the grid** are clamped to its edge. P is the interpolated P/e times the cell's e.

## Why charge maps

**Why not a plain box.** Each hadron carries several charges (kaons carry Q and S, protons B and Q, Λ B and S), and a cell's energy is shared among them. So the densities a hadron gas reaches at fixed e do not fill a box in (nB, nQ, nS)/e, and most of a box around them would be unreachable.

**What G does.** At each e node, G is the inverse of the least-squares linear map from μ to y over a sample of the μ box, scaled to [−1, 1]³. In these coordinates z ≈ μ/μ_max, so the nodes are spread roughly evenly in μ, where the EoS is smooth. About 67% of the nodes are reachable.

**Alternative studied: nested bounds.** A grid fitted to the physical region (nested nB, nQ and nS bounds at each e) uses 99% of its nodes but is barely more accurate. Its errors come from the edge of the region, near condensation and at low T. See HadronResonanceGas's `doc/2026-12-04-hrg4d-fibered-grid-and-series.md`.

## Quantum statistics

The EoS tables sum 20 terms of the Bose/Fermi series (`kHRGSeriesTerms` in HadronResonanceGas). iSS sums the same 20 terms for the particle yields (`iSS_data::QUANTUM_SERIES_TERMS`, in `FSSW::calculate_dN_analytic` and `EmissionFunctionArray::calculate_dN_analytic`).

**Stopping and fallbacks:**
- The sum stops once the remaining terms fall below 1e-16 of the first.
- It keeps one term for a fermion with |μ| > m, where the series diverges, and when quantum statistics is off.
- Each term is computed as e^{n(μ−m)/T} times a Bessel function scaled by e^x, because λⁿ alone overflows at low T and large μ.

**Previous rule.** iSS used to sum 10 terms below 0.7 GeV and treat every heavier species as Boltzmann. That overstated baryon yields at large μB and low T, by up to 14% in nB within the box. The tables then used 5 terms, which are off by up to 4% in nQ near the pion limit. 20 terms are converged to 1e-4 in every density over the tables' range.

## Shipped grid

The shipped grid is the same for every list:
- e ∈ [0.01, 1] GeV/fm³, 30 points (log-spaced)
- zB, zQ, zS: 45 × 17 × 37 points

That is 849,150 nodes. The resolution goes mostly to zB and zS, where T curves most.

| Item | Value |
|---|---|
| EoS file size | 17 MB |
| CE coefficients | 10 MB |
| 22-moment coefficients | 20 MB |
| Generation time | about 32 min per list on 10 cores |
| Unreachable nodes | 32.2–32.6% (all four lists) |
| Largest P difference between the δf series (summed to convergence) and the EoS table | 0.019–0.021% |

Unreachable nodes lie outside what a hadron gas reaches and hold the closest allowed solution.

**Lookup accuracy (UrQMD).** The test set is 4971 points with e log-uniform in [0.01, 1] GeV/fm³ and μ uniform in the box, keeping only valid HRG states. The reference T comes from solving e(T, μ) = e directly.

| | Cubic (iSS) | Linear |
|---|---|---|
| ΔT, median / 95th percentile | 0.004 / 0.20 MeV | 0.094 / 0.77 MeV |
| e error, median / 95th percentile | 0.009% / 0.74% | 0.50% / 3.1% |
| e error at T > 80 MeV, median / 95th percentile | 0.006% / 0.21% | 0.44% / 1.2% |
| e error at T < 50 MeV, median | 1.8% | 6.2% |
| P error, median | 0.005% | 0.07% |

All test points fall inside the grid. The errors grow at low T: the box reaches T ≈ 16 MeV at e = 0.01 GeV/fm³ with |μB| ≈ 0.8.

## End-to-end checks (UrQMD)

**Setup:**
- Cell `tests/testViscousOneFluidCell3.dat`: e = 0.3005 GeV/fm³, nB = 0.1 fm⁻³ unless stated.
- Parameters `tests/iSS_parameters.dat`, with `music_input_14` changed to `EOS_to_use 20`.
- 2000 repeated samplings.
- Tables with 20 terms, iSS with 20 terms, cubic lookup.

| Cell (e [GeV/fm³]; nB, nQ, nS [fm⁻³]) | δf | T⁰⁰ sampled / target | nB sampled / target | nQ sampled / target | nS sampled / target | TestOutputFiles |
|---|---|---|---|---|---|---|
| 0.3005; 0.1, 0, 0 | off | +0.02% | 4999.97 ± 1.6 / 5000 | −3.5 ± 2.1 / 0 | 0.3 ± 1.5 / 0 | pass |
| 0.3005; 0.1, 0.04, 0 | off | +0.03% | 4999.4 ± 1.6 / 5000 | 1999.1 ± 2.2 / 2000 | −0.3 ± 1.5 / 0 | pass |
| 0.3005; 0.1, 0.04, 0 | 22-moment | +0.03% | 5000.7 ± 1.6 / 5000 | 2000.6 ± 2.2 / 2000 | 2.5 ± 1.5 / 0 | pass |
| 0.3005; 0.1, 0.04, 0 | CE | +0.05% | 5186.1 ± 1.6 / 5000 | 2055.1 ± 2.2 / 2000 | −82.0 ± 1.5 / 0 | pass |
| **0.3005; 0, 0.08, 0** | off | +0.08% | 1.0 ± 1.1 / 0 | 4006.4 ± 2.3 / 4000 | 1.0 ± 1.6 / 0 | pass |
| 0.098; 0.0819, 0.0368, 0.0018 (T = 80 MeV, μB = 0.75 GeV) | off | −0.20% | 4094.2 ± 1.4 / 4095.5 | 1835.8 ± 1.2 / 1841 | 83.1 ± 0.4 / 92 | pass |

- **The nB = 0, nQ = 0.08 fm⁻³ row is the case the wide table is for:** a charged pion gas with no net baryons, at μQ ≈ 0.068 GeV.
- **The CE row's charge shift** comes from the Chapman-Enskog bulk δf and is the same with EOS 14.
- **The cold row.** At large μB and low T the old Boltzmann treatment of baryons was most wrong, and iSS now samples exactly the densities the table's (T, μ) imply: 4093.4, 1835.8 and 83.3. The remaining nS difference comes from the lookup: μS is 2.5 MeV low here. That error is small on the table's density scale (Δ(m_N nS/e) = 0.0016), but large relative to the small net strangeness.
- **Earlier states,** for the same nQ = 0.4 nB cell:
  - Before cubic lookup, T⁰⁰ was 0.4% low.
  - Before the 20-term series, nB was 0.2% high, and nQ in the pion-gas cell was 0.4% high.

## Tests

- `tests/Test4DEOSTables.py` covers the version 3 format:
  - header errors, including Nx not matching the e axis and axes with fewer than 4 points
  - truncated and non-finite charge maps
  - payload size
  - δf files whose header or charge maps differ from the EoS file
- `tests/TestMusicTextSurface.py` checks EoS 20 regulation with the table of each afterburner. It skips a list whose table is not downloaded.
- Each afterburner (PDG decays with s95pv1, UrQMD, SMASH, JAM) samples the e = 0.3005 GeV/fm³, nB = 0.1, nQ = 0.04 fm⁻³ cell with the 22-moment δf to within +0.03% to +0.07% in T⁰⁰. nB and nQ come within 1.5σ of 5000 and 2000, and every run passes TestOutputFiles.
- With the 20-term yields, the Python tests and the `RunAutoTest{Ideal,Viscous}{1..4}.sh` checks all pass. `TestMicrocanonicalSampling.py` needs a build with `ISS_ENABLE_MICROCANONICAL=ON` and was not run.
