#pragma once

#include <stdio.h>
#include <sys/time.h>

#include <charconv>
#include <string>
#include <string_view>
#include <vector>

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
