#pragma once
#include <cstdint>
#include <string>
#include <utility>
#include <vector>
#include "CommandOptions.hpp"
#include "gfa_parser.hpp"
#include "seq_utils.hpp"
#include "save.hpp"

class Gfa2fa : public GfaGraph {
public:
    explicit Gfa2fa(Gfa2FaOpts params) : params_(std::move(params)) {}

    void dump_to_file(const std::string& fasta_path) const;

private:
    const Gfa2FaOpts params_;

private:
    static uint32_t real_len_of_(const GfaNode& n);
    static void write_fasta_record_(
        SAVE& out,
        const std::string& name,
        const std::string& seq,
        uint32_t wrap_width
    );
};
