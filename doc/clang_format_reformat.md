# Clang-format pass

I applied the repository's `.clang-format` with Ubuntu clang-format 21.1.8 to
93 project-owned C++ and CUDA files across `src/`, `tests/`, and
`utilities/`, including the legacy sources. The tracked
`src/doctest.h` is a generated third-party header. The formatter grouped
and sorted includes, reflowed comments, and applied the configured
indentation and line breaks.

Sorting made the two `TableFunction.h` copies visible before the source
files' namespace imports. I qualified their declarations with
`std::string` to make the headers self-contained. I compared each
resulting file with the formatter output from its pre-change version at
`0519b19`. The two header qualifications account for the differences
from that output. `src/FSSW.cpp` needed a second formatting pass.

## Reproduction

From the repository root, use clang-format 21.1.8 and the supplied style.

```sh
git ls-files -z -- '*.c' '*.cc' '*.cpp' '*.cxx' '*.h' '*.hpp' '*.hxx' '*.cu' '*.cuh' \
  ':!src/doctest.h' | xargs -0 -r clang-format --style=file -i
clang-format --style=file -i src/FSSW.cpp
git ls-files -z -- '*.c' '*.cc' '*.cpp' '*.cxx' '*.h' '*.hpp' '*.hxx' '*.cu' '*.cuh' \
  ':!src/doctest.h' | xargs -0 -r clang-format --style=file --dry-run --Werror
git diff --check
```

## Verification

- The strict formatting check passed across all 93 files. The combined
  SMASH and UrQMD build passed all three CTest cases. A C++11 build of the
  iSS executable with both optional backends disabled also succeeded.
- The C++11 executable passed the text and binary MUSIC surface checks
  and the direct UrQMD output checks. Repeated calls to the sampler
  produced the same event at seed 1. The standalone resonance-decay test
  passed the four-momentum conservation checks.
- The CUDA benchmark compiled with CUDA 13.5 and GNU C++ 13 for `sm_75`.
  The test environment had no CUDA device exposed for a runtime check.
- The optional Spectators test passed when compiled with
  `DOCTEST_CONFIG_NO_POSIX_SIGNALS`. Vendored doctest 1.2.7 fails to
  compile with this system's `SIGSTKSZ` when POSIX signal handling is
  enabled.
- Standalone syntax checks hit existing errors in `bin_delta_phi.cpp` and
  the legacy sources. The same errors occur in the pre-format sources.

```sh
cmake --build /tmp/iss-smash-coupled --parallel 2
ctest --test-dir /tmp/iss-smash-coupled --output-on-failure
cmake --build /tmp/iss-format-default --target iSS.e --parallel 2
for test in TestUrQMDOutput TestMusicTextSurface TestMusicBinarySurface; do
  OMP_NUM_THREADS=2 python3 "tests/$test.py" /tmp/iss-format-default/src/iSS.e
done
g++ -std=c++11 -O2 -Wall -Isrc tests/TestResonanceDecayAtRest.cpp \
  src/particle_decay.cpp src/Random.cpp -o /tmp/iss-format-TestResonanceDecayAtRest.e
/tmp/iss-format-TestResonanceDecayAtRest.e
nvcc -ccbin /usr/bin/g++-13 -O3 -std=c++17 -arch=sm_75 \
  -Xcompiler -fopenmp,-O3 utilities/benchmark/gpu_yield_bench.cu \
  -o /tmp/iss-format-gpu-yield-bench
```
