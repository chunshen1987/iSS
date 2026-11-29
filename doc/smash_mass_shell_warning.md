# Source of the SMASH mass-shell warning

iSS computes the sampled `E = m_T cosh(y)` and `p_z = m_T sinh(y)` in
double precision with `m_T² = m² + p_T²`. The sampled hadron record
`iSS_Hadron` stores the energy, momentum, and mass as independent 32-bit
floats. The in-memory SMASH bridge then passes those rounded values to
SMASH as doubles. At high rapidity, subtracting the large and nearly
equal E² and p_z² makes the small invariant mass sensitive to
rounding in either component.

For its List-mode input conversion, SMASH 3.4.2 warns when
`|E² − |p|² − m²| > 10⁻⁶ GeV²`. In this warning path, SMASH uses
the supplied mass and three-momentum and recomputes
`E = sqrt(|p|² + m²)` before evolution.
[SMASH input conversion](https://raw.githubusercontent.com/smash-transport/smash/SMASH-3.4.2/src/particledata.cc)
[SMASH numerical tolerance](https://raw.githubusercontent.com/smash-transport/smash/SMASH-3.4.2/src/include/smash/constants.h)

## Reproduction

The line in the question prints each momentum component to five decimal
places. Using those displayed numbers literally gives a mass-shell residual
of about 2.34 × 10⁻⁴ GeV². The unrounded inputs are needed to compute the
actual residual for that event.

I constructed an on-shell charged pion and passed it through the real
iSS-to-SMASH bridge. The following probe reproduced the same displayed
warning from a residual of 9.33 × 10⁻¹⁴ GeV² before storage and
2.36 × 10⁻⁵ GeV² after float storage. SMASH's double-precision energy
correction for this stored sample is −7.82 × 10⁻⁷ GeV.

```cpp
#include <cmath>
#include "smash_transport.h"

int main() {
    const double m = 0.138, px = -0.62921, py = 1.21386, pz = 15.0464424;
    const double mt = std::hypot(m, std::hypot(px, py));
    const double e = mt * std::cosh(std::asinh(pz / mt));
    const iSS_Hadron pion{211, static_cast<float>(m), static_cast<float>(e),
                         static_cast<float>(px), static_cast<float>(py),
                         static_cast<float>(pz), 1, 0, 0, 0};
    SmashTransport transport(20., 1729);
    return transport.evolve({pion}).size() == 1 ? 0 : 1;
}
```

Save the probe as `/tmp/iss-smash-mass-shell.cpp` and link against an iSS
build with SMASH enabled. The cache path is optional.

```sh
c++ -std=c++11 -Isrc /tmp/iss-smash-mass-shell.cpp \
  -L/tmp/iss-smash-coupled/src -Wl,-rpath,/tmp/iss-smash-coupled/src \
  -liSS -o /tmp/iss-smash-mass-shell
ISS_SMASH_TABULATIONS=/tmp/iss-smash-list-comparison/tabulations \
  /tmp/iss-smash-mass-shell
```

## Check on sampled iSS particles

I inspected the `iSS_Hadron` records from four mode-4 samples at seed
1729. I used `tests/music_input_14` and the one-cell
`tests/testViscousOneFluidCell3.dat` fixture with column 5 set to 200,
selected PDG 211 from the SMASH table, and disabled EOS regulation,
viscous corrections, decays, and transport. I evaluated each stored
record's residual in double precision.

| Rapidity range | Pions | Residuals above 10⁻⁶ GeV² in magnitude | Largest absolute energy correction |
| --- | ---: | ---: | ---: |
| [−0.5, 0.5] | 259 | 0 | 6.45 × 10⁻⁸ GeV |
| [−5, 5] | 2,827 | 925 | 5.00 × 10⁻⁶ GeV |

These counts characterize this fixture and seed. The synthetic reproduction
demonstrates that single-precision storage alone can produce the reported
warning. The original event's raw values would be needed to identify its
precise correction.
