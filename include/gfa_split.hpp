#pragma once

#include <cstdint>
#include <string>

#include "gfa_parser.hpp"

class GfaSplitter : public GfaGraph {
public:
    uint32_t split_by_components(
        const std::string& prefix,
        bool write_paths = false,
        bool write_align = false,
        bool skip_complement = true
    );
};
