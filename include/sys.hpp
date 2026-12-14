#pragma once

#include <stdio.h>
#include <sys/resource.h>
#include <sys/time.h>

#include <charconv>
#include <string>
#include <string_view>
#include <vector>

inline double cputime() {
    rusage r;
    getrusage(RUSAGE_SELF, &r);
    return r.ru_utime.tv_sec + r.ru_stime.tv_sec + 1e-6 * (r.ru_utime.tv_usec + r.ru_stime.tv_usec);
}

inline long peakrss() {
    rusage r;
    getrusage(RUSAGE_SELF, &r);
#ifdef __linux__
    return r.ru_maxrss * 1024;
#else
    return r.ru_maxrss;
#endif
}

inline double realtime() {
    timeval tp;
    gettimeofday(&tp, NULL);
    return tp.tv_sec + tp.tv_usec * 1e-6;
}

// A whole field as one number, with an optional leading + (not +-)
template <typename T> bool parse_number(std::string_view text, T& value) {
    if (text.size() > 1 && text[0] == '+' && text[1] != '-') text.remove_prefix(1);
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    return error == std::errc() && end == text.data() + text.size();
}

struct ProgramExit {
    int status;
    int signal;
};

ProgramExit run_program(const std::string& path, const std::vector<std::string>& argv, const std::string& log);
