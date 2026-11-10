#pragma once
#include <string>
#include <sstream>
#include <iterator>
#include <algorithm>

namespace program {

inline constexpr const char* name        = "liftasm";
inline constexpr const char* description = "Merge the hifiasm graphs of several samples of one individual and fill the gaps in their contigs.";
inline constexpr const char* version     = "0.2-r50";
inline constexpr const char* build_date  = "2026/11/10";
inline constexpr const char* author      = "Zezhen Du";
inline constexpr const char* email       = "dzz0539@gmail.com or zezhen.du@yale.edu";

inline constexpr const char* version_note = "Adds CTG-mode collapse and the msreads -> msfix -> gapfill steps that fill contig gaps.";

inline std::string cmdline(int argc, char** argv) {
    std::ostringstream oss;
    std::copy(argv, argv + argc, std::ostream_iterator<const char*>(oss, " "));
    std::string s = oss.str();
    if (!s.empty() && s.back() == ' ')
        s.pop_back();
    return s;
}

}
