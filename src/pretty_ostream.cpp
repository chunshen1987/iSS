// Copyright Chun Shen @ 2017
// This class is inspired by the JetScapeLogger class written by Joern Putschke

#include "pretty_ostream.h"

#if defined(__APPLE__) || defined(__linux__)
#include <unistd.h>
#endif

#if defined(__APPLE__)
#include <sys/resource.h>
// As in MUSIC, declare this here to avoid GCC issues with <libproc.h>.
extern "C" int proc_pid_rusage(int pid, int flavor, rusage_info_t* buffer);
#endif

#include <algorithm>
#include <fstream>
#include <iomanip>

using namespace std;

pretty_ostream::pretty_ostream() {}

pretty_ostream::~pretty_ostream() {}

//! This function flushes out message to the screen
void pretty_ostream::flush(string type) {
    std::transform(type.begin(), type.end(), type.begin(), ::tolower);
    if (type == "info") {
        info(message_stream.str());
    } else if (type == "warning") {
        warning(message_stream.str());
    } else if (type == "error") {
        error(message_stream.str());
    } else if (type == "debug") {
        debug(message_stream.str());
    }
    message_stream.str("");
    message_stream.clear();
}

//! This function output information message
void pretty_ostream::info(string message) {
    cout << "[Info] " << get_memory_usage() << " " << message << endl;
}

//! This function output debug message
void pretty_ostream::debug(string message) {
    cout << CYAN << "[debug] " << get_memory_usage() << " " << message << RESET
         << endl;
}

//! This function output warning message
void pretty_ostream::warning(string message) {
    cout << BOLD << YELLOW << "[Warning] " << message << RESET << endl;
}

//! This function output error message
void pretty_ostream::error(string message) {
    cout << BOLD << RED << "[Error] " << message << RESET << endl;
}

string pretty_ostream::get_memory_usage() {
    double rss_bytes = -1.;
#if defined(__APPLE__)
    rusage_info_v2 usage;
    if (proc_pid_rusage(
            getpid(), RUSAGE_INFO_V2, reinterpret_cast<rusage_info_t*>(&usage))
        == 0) {
        rss_bytes = static_cast<double>(usage.ri_resident_size);
    }
#elif defined(__linux__)
    // The first two statm fields are total and resident pages.
    std::ifstream statm("/proc/self/statm");
    long total_pages = 0, resident_pages = 0;
    const long page_size = sysconf(_SC_PAGESIZE);
    if (page_size > 0 && (statm >> total_pages >> resident_pages)) {
        rss_bytes = static_cast<double>(resident_pages) * page_size;
    }
#endif
    if (rss_bytes < 0.) return "0 MB";

    ostringstream memory_usage;
    memory_usage << setprecision(4) << rss_bytes / (1024. * 1024.) << " MB";
    return memory_usage.str();
}
