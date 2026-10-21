#include "../include/gfa_gfa2fa.hpp"
#include "../include/gfa_walker.hpp"
#include "../include/save.hpp"
#include <fstream>
#include <algorithm>
#include <sstream>

/* ---------- static / private helpers ---------- */

uint32_t Gfa2fa::real_len_of_(const GfaNode& n) {
    if (n.sequence.empty() || n.sequence == "*") return 0u;
    if (n.length == 0) return static_cast<uint32_t>(n.sequence.size());
    return std::min<uint32_t>(n.length, static_cast<uint32_t>(n.sequence.size()));
}

void Gfa2fa::write_fasta_record_(
    std::ostream& out,
    const std::string& name,
    const std::string& seq,
    uint32_t wrap_width
) {
    out << '>' << name << '\n';
    if (wrap_width == 0) { out << seq << '\n'; return; }
    for (size_t i = 0; i < seq.size(); i += wrap_width) {
        const size_t take = std::min<size_t>(wrap_width, seq.size() - i);
        out.write(seq.data() + i, take);
        out.put('\n');
    }
}

/* ---------- public I/O ---------- */

void Gfa2fa::dump_to_stream(std::ostream& out) const {
    const uint32_t N = static_cast<uint32_t>(node_count());
    const GfaWalker walker(*this);
    for (uint32_t i = 0; i < N; ++i) {
        const NodeId node(i);
        const GfaNode& nd = nodes_[node];
        if (nd.deleted) continue;

        const uint32_t core_len = real_len_of_(nd);
        if (params_.skip_unknown && core_len == 0) continue;

        std::string core;
        if (!nd.sequence.empty() && nd.sequence != "*") {
            core.assign(nd.sequence.data(), core_len);
        }

        const bool do_extend = (params_.extend_ybp > 0) && (core_len < static_cast<uint32_t>(params_.min_len_xbp));

        std::string left, right;
        if (do_extend) {
            left  = seqUtils::revcomp(walker.get_sequence_after(node.forward().flip(), static_cast<uint32_t>(params_.extend_ybp)));
            right = walker.get_sequence_after(node.forward(), static_cast<uint32_t>(params_.extend_ybp));
        }

        std::string all; all.reserve(left.size() + core.size() + right.size());
        all.append(left);
        all.append(core);
        all.append(right);

        write_fasta_record_(out, nd.name, all, static_cast<uint32_t>(params_.wrap_width));
    }
}

bool Gfa2fa::dump_to_file(const std::string& fasta_path) const {
    std::ofstream ofs(fasta_path, std::ios::out | std::ios::binary);
    if (!ofs) return false;
    dump_to_stream(ofs);
    ofs.flush();
    return static_cast<bool>(ofs);
}
