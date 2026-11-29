# Sampling in batches for in-memory transport

iSS now shares per-species sampling work across several events before
passing them to UrQMD or SMASH. This applies to all four Monte Carlo
sampling modes. The samplers draw one event to estimate multiplicity and
use the observed mean of each sampling group to size the next group.
Each group contains at most 256 events.

The transport buffer drains at 50,000 sampled hadrons, after the complete
event that crosses the threshold, or at the end of the run. It also
drains after buffering 10,000 events so that a surface with no yield
cannot accumulate empty records indefinitely. The higher particle target
can let more events share sampling work in low-multiplicity runs. At
50,000 particles, the `iSS_Hadron` records alone occupy about 2.8 MB on the
tested Linux build. Vector capacity, sampler scratch data, and transport
state add to this. The particle count is measured after any iSS feed-down
and spectator addition. The threshold
is a target for buffering whole events. Sampling groups can exceed it
when multiplicity fluctuates. The cascade still evolves events
individually in sampling order, and binary and gzip output still flush
one transported event at a time. The configured event count, including
the adaptive count where supported, still determines the run length.
With file output disabled, the iSS getters retain all final events.

Each in-memory event has its own random stream for sampling and its own
GSL multiplicity generator. The streams are seeded in event order from
the resolved iSS seed, independent of the group size. This changes
individual fixed-seed samples relative to the previous streaming code.
For a fixed seed in the new code, event content is reproducible across
group sizes and OpenMP thread counts. The particle and momentum
distributions, units, and cascade seed settings use the existing physics
models. Mode 4 can sample events in a group using OpenMP.

## Verification

The 50,000-particle change passed all four CTest tests in the combined SMASH
and UrQMD build using the first two commands below.

```sh
cmake --build /tmp/iss-smash-coupled --parallel 3
ctest --test-dir /tmp/iss-smash-coupled --output-on-failure
cmake --build /tmp/iss-format-default --target iSS.e --parallel 2
OMP_NUM_THREADS=2 python3 tests/TestUrQMDOutput.py /tmp/iss-format-default/src/iSS.e
OMP_NUM_THREADS=2 python3 tests/TestMusicTextSurface.py /tmp/iss-format-default/src/iSS.e
```

The batch test uses synthetic multiplicities to check when transport
starts at and just above the 50,000-particle threshold. It also checks the
10,000-event cap for empty samples, transport order, the final partial
batch, and the final-event getter behavior.
The transport CLI tests exercise all four samplers with seed 1, binary
and gzip output, and empty records. The SMASH test compares the first
two output records between runs with two and three requested events and
one and two OpenMP threads. The UrQMD test covers sampler-side decays in
the conventional and fast samplers as well as the existing adaptive
event count checks.

## Timing of the original batching change

I compared the wall-clock time of the previous sampler at `116ef55` and
the batched sampler using UrQMD, seed 1, and two OpenMP threads. I warmed
the UrQMD tables and ran each mode once per executable before recording
three trials in alternating order. The old build linked UrQMD and the
new build linked both transport libraries. Each run requested 96 events
with a 20 fm/c cascade and a 5 fm/c maximum step, and wrote binary output.

The input used `tests/music_input_14` and 16,384 copies of
`tests/testViscousOneFluidCell3.dat`. I placed the replicas on a
128 × 128 grid with 100 fm spacing in the transverse plane and set
column 5 to `40 / 16384` in each row. The selected PDG IDs were
211, −211, 111, 213, 321, −321, 2212, and −2212. The sampling rapidity
range was [−0.5, 0.5]. Shear and bulk corrections, EOS regulation,
and sampler-side decays were disabled. Each batched run buffered
5,155 particles in 96 events before draining its final batch.

| Sampler | Previous median | Batched median |
| --- | ---: | ---: |
| Mode 2 | 3.778 s | 1.375 s |
| Mode 4 | 0.806 s | 0.765 s |

These timings include initialization, the cascade, and output. The timed
workload was below both particle targets, so it does not measure the effect
of raising the target to 50,000.
