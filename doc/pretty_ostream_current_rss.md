# Current memory usage in pretty_ostream

iSS now reads the process's current resident set size (RSS) when it emits an
info or debug message. This follows `../MUSIC/src/pretty_ostream.cpp`.
On Linux, it converts the resident page count from `/proc/self/statm` to
bytes using `sysconf(_SC_PAGESIZE)`. On macOS, it reads
`ri_resident_size` through `proc_pid_rusage`.

The existing `MB` label denotes 1,048,576 bytes. When iSS cannot read RSS,
the prefix is `0 MB`, matching MUSIC's fallback.

## Verification

I ran a C++11 probe on Linux that mapped 64 MiB, touched each page, and
unmapped the allocation. I compared the output for the same probe before
and after this change.

| Implementation | Initial | After touching pages | After unmapping |
| --- | ---: | ---: | ---: |
| Previous `ru_maxrss` | 3.902 MB | 67.9 MB | 67.9 MB |
| Current RSS | 4.059 MB | 68.06 MB | 4.059 MB |

For reproduction, save the following as `/tmp/iss-current-rss.cpp`.

```cpp
#include <sys/mman.h>
#include <unistd.h>

#include <string>

#include "pretty_ostream.h"

int main() {
    constexpr int size = 64 * 1024 * 1024;
    const long page_size = sysconf(_SC_PAGESIZE);
    if (page_size <= 0) return 1;

    pretty_ostream log;
    const double before = std::stod(log.get_memory_usage());
    log.info("before allocation");
    void* mapping = mmap(nullptr, size, PROT_READ | PROT_WRITE,
                         MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (mapping == MAP_FAILED) return 1;
    auto* buffer = static_cast<volatile char*>(mapping);
    for (long offset = 0; offset < size; offset += page_size)
        buffer[offset] = 1;
    const double during = std::stod(log.get_memory_usage());
    log.debug("after touching 64 MiB");
    if (munmap(mapping, size) != 0) return 1;
    const double after = std::stod(log.get_memory_usage());
    log.info("after releasing 64 MiB");
    return before > 0. && during - before > 48. && during - after > 48. ? 0 : 1;
}
```

From the repository root, compile and run the probe. The thresholds allow
for typical variation in the process's other resident pages.

```sh
c++ -std=c++11 -Wall -Wextra -Isrc /tmp/iss-current-rss.cpp \
  src/pretty_ostream.cpp -o /tmp/iss-current-rss
/tmp/iss-current-rss
```

The iSS executable also rebuilt successfully and passed both MUSIC
text and binary surface tests. The macOS implementation follows the
local MUSIC source and was untested at runtime in the Linux environment.
