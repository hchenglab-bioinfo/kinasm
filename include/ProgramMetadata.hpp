#pragma once
#include <string>

namespace program {

inline constexpr const char* name        = "kinasm";
inline constexpr const char* description = "Merge the hifiasm graphs of related genomes, such as a family trio or several samples of one individual, and fill the gaps in their contigs.";
inline constexpr const char* version     = "0.3.3";
inline constexpr const char* build_date  = "2026/12/13";
inline constexpr const char* author      = "Zezhen Du";
inline constexpr const char* email       = "dzz0539@gmail.com or zezhen.du@yale.edu";

inline constexpr const char* version_note = "Fixes bugs found in v0.2";

inline std::string quote_arg(const std::string& arg) {
    if (!arg.empty() && arg.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-+=/.,:@%") == std::string::npos) return arg;
    std::string quoted = "'";
    for (char c : arg) quoted += c == '\'' ? std::string("'\\''") : std::string(1, c);
    return quoted + "'";
}

inline std::string cmdline(int argc, char** argv) {
    std::string line;
    for (int i = 0; i < argc; ++i) line += (i ? " " : "") + quote_arg(argv[i]);
    return line;
}

}
