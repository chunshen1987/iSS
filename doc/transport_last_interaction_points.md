# Last interaction points in transported sample files

The binary and gzip writers use the last interaction spacetime point for
each final hadron when iSS runs UrQMD or SMASH in memory. An input hadron
that never interacts keeps its original emission point. A daughter from a
cascade-end forced decay carries the decay vertex at the end time. The
records keep the final particle's momentum and the existing field layout.
Coordinates use the sampling frame, with positions in fm, time in fm/c,
and energy and momentum in GeV (`c = 1`). The C++ transport results and iSS
event getters still expose the propagated phase-space points.

UrQMD accepts input particles whose emission time exceeds the configured
duration. Their recorded emission points can therefore be later than the
cascade end if they never interacted.

UrQMD exports the spacetime coordinates from its `frr0`, `frrx`, `frry`,
and `frrz` slots. The bridge initializes these slots from the input
production point. It enables UrQMD's production-coordinate bookkeeping
option so `scatter.f` stores the outgoing interaction point before any
formation-time displacement. iSS's in-memory event loop omits the file
output affected by the same option. The pinned UrQMD revision also restores
these fields when a Pauli-blocked interaction is rolled back. [UrQMD scatter bookkeeping](https://github.com/chunshen1987/urqmd_afterburner/blob/68bbc9fef0dd659d237728d38b72a23d0e9a4671/urqmd/src/scatter.f)

SMASH 3.4.2 initializes the history time to the emission time and updates
it for collisions and decays. iSS uses the history time and the native
SMASH position and velocity in double precision. In iSS's straight-line
List-mode cascade, the final free-flight segment can be reversed using
`r_last = r_final − (t_final − t_last) p/E`. This reconstructs each
outgoing particle's own point, including elastic collisions that keep the
two outgoing positions distinct. The reconstruction assumes the current
List-mode configuration without potentials or periodic walls. [SMASH particle history](https://github.com/smash-transport/smash/blob/d5713070acbd3f124b312ca1fe8056478f5d2cc8/src/include/smash/particledata.h)

## Verification

```sh
cmake -S . -B build/transport-check \
  -DISS_ENABLE_URQMD=ON -DISS_ENABLE_SMASH=ON -DISS_ENABLE_MICROCANONICAL=ON
cmake --build build/transport-check --parallel 3
ctest --test-dir build/transport-check --output-on-failure -j2
```

The C++ fixtures use seed 4242. Both check the decay vertex of a charged
rho and a proton pair whose collision time is set by the incoming velocity
and 4 fm separation. The SMASH test also checks that the separate proton
positions are retained in an elastic collision. The UrQMD fixture checks
free-streaming pions emitted before the start and after the end of the
cascade. The SMASH fixture checks two free-streaming pions emitted at
different times and a forced decay at the end time. The CLI tests exercise
binary and gzip output across the conventional and fast samplers at seed 1.
The microcanonical configuration exercises both backends at seed 1729.

All six CTest tests passed with both transports and microcanonical sampling
enabled. The UrQMD-only build also passed its three CTest tests and the
standalone unit 14 comparison across sampling modes 1–4.
