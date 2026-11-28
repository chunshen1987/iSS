# SMASH dependency bootstrap

An iSS configure with `ISS_ENABLE_SMASH=ON` first checks for SMASH 3.4.2 Core
and PYTHIA 8.316. The probe runs in a child CMake configure because the
upstream SMASH package requires its dependencies even during optional package
discovery. The probe also checks the PYTHIA XML path that SMASH uses at runtime.
A missing dependency or runtime data path triggers the fallback.

The fallback checks for a usable local PYTHIA before downloading it, verifies
the pinned SMASH tag revision and PYTHIA archive SHA-256, and builds SMASH Core.
When building PYTHIA, it compiles a position-independent static library and
keeps the release's XML data alongside it. The script stores sources,
libraries, and logs under `_deps/iss-smash` in the iSS build directory. Later
configures can use the saved installation even with network access disabled.
The SMASH option remains opt-in. This changes dependency setup for the
existing transport interface, with the same release versions and physics
settings. [SMASH 3.4.2 installation guide](https://raw.githubusercontent.com/smash-transport/smash/SMASH-3.4.2/INSTALL.md)

## Reproduction

The test machine used GNU C++ 15.2, CMake 4.2.3, GSL 2.8, and Eigen 3.4.0.
Eigen was extracted into a private prefix. Install the GSL and Eigen3
development packages first. A default system installation of these packages
allows the `CMAKE_PREFIX_PATH` argument below to be omitted.

```sh
cmake -S . -B /tmp/iss-smash-auto-clean -DISS_ENABLE_SMASH=ON \
  -DISS_SMASH_BUILD_JOBS=6 -DCMAKE_PREFIX_PATH=/tmp/iss-smash-eigen/usr
cmake --build /tmp/iss-smash-auto-clean --parallel 4
ctest --test-dir /tmp/iss-smash-auto-clean --output-on-failure
cmake -S . -B /tmp/iss-smash-auto-clean
```

To exercise local discovery with an installed SMASH built against an
accessible PYTHIA installation, use a separate iSS build directory.

```sh
cmake -S . -B /tmp/iss-smash-auto-local -DISS_ENABLE_SMASH=ON \
  -DCMAKE_PREFIX_PATH='/tmp/iss-smash-install/smash-3.4.2;/tmp/iss-smash-eigen/usr'
test ! -e /tmp/iss-smash-auto-local/_deps/iss-smash/smash-src
```

## Verification

- From a fresh build directory, CMake downloaded PYTHIA 8.316 and SMASH
  3.4.2, built both, and configured iSS against the local install. The
  dependency configure took about five minutes with six jobs. iSS compiled
  and its SMASH CLI test passed across the four sampling modes.
- With network access restricted, a second configure succeeded and the
  PYTHIA archive and SMASH library modification times stayed the same. A
  copied SMASH installation that referred to a missing PYTHIA also failed
  the first probe, then CMake selected the already-built dependency bundle
  and configured successfully.
- In a separate build with the same broken SMASH installation, I passed
  `-DPYTHIA_ROOT_DIR=/tmp/pythia8316` and its static library path with
  `-DPythia_LIBRARY=/tmp/pythia8316/lib/libpythia8.a`. The fallback rebuilt
  SMASH against that local PYTHIA and completed the iSS configure without
  downloading a second PYTHIA copy.
- CMake configured against a compatible preinstalled SMASH and PYTHIA
  without creating a source checkout. The existing combined build passed
  all three SMASH and UrQMD CTest cases. A default build with SMASH disabled
  compiled without creating a SMASH dependency directory.

## Build requirements

`ISS_SMASH_BUILD_JOBS` sets how many jobs the dependency builds use and
defaults to 1. The script uses the active C++ compiler and builds the Core
library with ROOT, HepMC, and Rivet disabled. A supplied PYTHIA installation
must be compatible with that compiler and provide its library, headers, and
XML data. Network access is required for source downloads. Keep the build
directory available while running a linked executable that uses these
libraries or their runtime data. The bootstrap was tested on native Linux.

## Serial builds on memory-constrained systems

The bootstrap now defaults to one build job to limit peak memory use while
compiling SMASH and PYTHIA. CMake keeps the previous job count in existing
build directories. Set it explicitly to resume a build with one job.

```sh
cmake -S . -B build-smash -DISS_ENABLE_SMASH=ON -DISS_SMASH_BUILD_JOBS=1
```

I forced a SMASH object rebuild in the test build directory and cleared its
cached job-count setting with `-U ISS_SMASH_BUILD_JOBS`. The bootstrap
selected one job and completed the build with
`CMAKE_BUILD_PARALLEL_LEVEL=8` in the environment. I also set the existing
workspace build's cached value explicitly to 1.

## Runtime paths after installation

CMake's automatic install search path excludes library directories inside
the iSS source or build tree. This dropped the local SMASH library directory
when installing iSS from an in-tree build. The installed executable now
looks for iSS's own library in `lib/` beside the executable. Each target
that links directly to SMASH records the directory of the selected
`SMASH::smash` library in its install runtime search path.

I reproduced the Linux loader error for the original root executable
with `LD_LIBRARY_PATH` unset. I then rebuilt and reinstalled the workspace
configuration with both transports enabled.

```sh
cmake -S . -B build -DISS_ENABLE_SMASH=ON -DISS_ENABLE_URQMD=ON \
  -DISS_SMASH_BUILD_JOBS=1
cmake --build build --target install --parallel 1
env -u LD_LIBRARY_PATH ldd ./iSS.e
```

The reinstalled binary resolved `libiSS.so` from the repository's `lib/`
and `libsmash.so` from `build/_deps/iss-smash/install/smash-3.4.2/lib`.
A staged installation resolved its own copy of `libiSS.so` and the same
SMASH library. A configure with `link_with_lib=OFF` also generated the
SMASH search path directly on the executable.

Both transport CLI regressions passed against the installed root
`iSS.e` with `LD_LIBRARY_PATH` unset. For the UrQMD run, I supplied the
tracked parameter defaults in an isolated test fixture because the local
parameter file enables SMASH. The SMASH and UrQMD regression runs used
their fixed iSS seed of 1.

The installation still uses the selected SMASH library and its PYTHIA XML
data at their configured paths. Keep those paths available after installing
iSS.

## Pinned SMASH 3.4.2 checkout

The bootstrap fetches and checks out commit
`d5713070acbd3f124b312ca1fe8056478f5d2cc8` explicitly. The release's
annotated tag has object ID `0cf5002d21047dd25b21acac7f6cdc525f360381`. Git's
shallow clone by tag had printed that object ID in a warning. The bootstrap
keeps the tag so SMASH still names its install directory `smash-3.4.2`,
and checks that the tag resolves to the pinned commit.
[SMASH 3.4.2 release](https://github.com/smash-transport/smash/releases/tag/SMASH-3.4.2)

I ran the checkout step against GitHub in a temporary dependency directory.
The fetch completed without the warning, and both `git rev-parse HEAD` and
`git rev-parse 'SMASH-3.4.2^{commit}'` returned the pinned commit. Running
the checkout step again reused the source, and configuring the new checkout
generated the expected `smash-3.4.2` install directory. The manual fetch and checkout
commands in the [integration report](smash_in_memory_transport.md) reproduce
the same Git operations.
