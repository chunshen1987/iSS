# Portable SMASH builds

## What changed

`cmake/bootstrap_smash.cmake` now configures SMASH 3.4.2 with an empty `SMASH_ARCH_FLAG`. By default SMASH 3.4.2 (`d5713070`) compiles its library with `-march=native`. Every fallback build of `libsmash.so` was therefore tuned to the CPU of the build machine. With the empty value, SMASH applies no `-march` flag, and the compiler's generic default for the target is used. Under SMASH's `-march=native` default, `CMAKE_CXX_FLAGS` cannot override the setting either.

The change only affects the fallback build. An existing SMASH installation found by CMake is used as built.

## Why

An iEBE-MUSIC container image built iSS on one machine and ran it on Open Science Grid nodes. On a node with an older or consumer-class CPU, `iSS.e` stopped with `Illegal instruction`. The same image ran normally on other nodes. iSS links `libsmash.so` even when UrQMD is the selected afterburner, so the problem affects every afterburner.

## Effect on results

The physics is unchanged. SMASH loses vectorization specific to the build CPU, so it may run somewhat slower. The compiled code also changes, for example in floating-point contraction. As a result, fixed-seed SMASH output can differ at round-off level from a `-march=native` build. UrQMD, JAM2, and the iSS sampler are compiled as before.

## Verification

A minimal CMake project used SMASH's cache pattern (`set(SMASH_ARCH_FLAG "native" CACHE STRING ...)` followed by `if(SMASH_ARCH_FLAG)`). With `-DSMASH_ARCH_FLAG=`, both a fresh configure and a reconfigure of an existing cache that held `native` skipped the architecture flag.

Not yet done: a full SMASH build to check the compile commands in `_deps/iss-smash/smash-build`. Also not done: running the rebuilt image on the OSG node that failed.
