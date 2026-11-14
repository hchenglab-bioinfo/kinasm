#include "../include/gfa_collapser.hpp"
#include "../include/gfa_name.hpp"
#include "../include/aligner.hpp"
#include "../include/minimizer_dna.hpp"
#include "../include/ThreadPool.hpp"
#include "../include/progress_tracker.hpp"

#include <algorithm>
#include <limits>
#include <cstdint>
#include <numeric>
#include <unordered_set>

// ------------------------------------------------ GFA collapser ------------------------------------------------
static inline void append_cop_(std::vector<CIGAR::COp>& out, uint32_t len, char op) {
    if (len == 0) return;
    if (!out.empty() && out.back().op == op) out.back().len += len;
    else out.emplace_back(len, op);
}

static std::vector<uint64_t> build_tandem_repeat_mask_(
    const std::string& s,
    uint32_t min_len,
    uint32_t max_period,
    uint32_t max_mismatch
) {
    const uint32_t n = static_cast<uint32_t>(s.size());
    std::vector<uint64_t> mask((n + 63) >> 6, 0);
    if (n < min_len) return mask;
    if (min_len == 0 || max_period == 0) return mask;

    auto set_range = [&](uint32_t beg, uint32_t end) {
        if (beg >= end) return;
        if (end > n) end = n;

        const uint32_t w0 = beg >> 6;
        const uint32_t w1 = (end - 1) >> 6;

        if (w0 == w1) {
            mask[w0] |= (~uint64_t(0) << (beg & 63)) & (~uint64_t(0) >> (63 - ((end - 1) & 63)));
            return;
        }

        mask[w0] |= (~uint64_t(0) << (beg & 63));
        for (uint32_t w = w0 + 1; w < w1; ++w) mask[w] = ~uint64_t(0);
        mask[w1] |= (~uint64_t(0) >> (63 - ((end - 1) & 63)));
    };

    const uint32_t max_p = std::min(max_period, n >> 1);

    for (uint32_t p = 1; p <= max_p; ++p) {
        uint32_t beg = 0;
        uint32_t mismatches = 0;

        for (uint32_t i = 0; i + p < n; ++i) {
            if (s[i] != s[i + p]) {
                ++mismatches;
            }

            while (mismatches > max_mismatch && beg <= i) {
                if (s[beg] != s[beg + p]) {
                    --mismatches;
                }
                ++beg;
            }

            const uint32_t end = i + p + 1;

            if (end > beg && end - beg >= min_len) {
                set_range(beg, end);
            }
        }
    }

    return mask;
}

static void mask_repetitive_match_ops_(
    std::vector<CIGAR::COp>& ops,
    const std::vector<uint64_t>& mask_a,
    const std::vector<uint64_t>& mask_b,
    uint32_t beg_a,
    uint32_t beg_b, 
    uint32_t min_len,
    uint32_t max_period
) {
    auto test_bit = [](const std::vector<uint64_t>& mask, uint32_t pos) -> bool {
        const uint32_t w = pos >> 6;
        return w < mask.size() && (mask[w] & (uint64_t(1) << (pos & 63)));
    };

    if (min_len == 0 || max_period == 0) return;

    std::vector<CIGAR::COp> out;
    out.reserve(ops.size() + 8);

    uint32_t pa = beg_a;
    uint32_t pb = beg_b;

    for (const auto& op : ops) {
        const bool ca = path_pair_split::consumes_a(op.op);
        const bool cb = path_pair_split::consumes_b(op.op);

        if ((op.op == '=' || op.op == 'M') && ca && cb) {
            uint32_t left = op.len;

            while (left > 0) {
                const bool masked = test_bit(mask_a, pa) || test_bit(mask_b, pb);

                uint32_t step = 1;
                while (step < left && (test_bit(mask_a, pa + step) || test_bit(mask_b, pb + step)) == masked) {
                    ++step;
                }

                append_cop_(out, step, masked ? 'X' : op.op);

                pa += step;
                pb += step;
                left -= step;
            }
        } else {
            append_cop_(out, op.len, op.op);
            if (ca) pa += op.len;
            if (cb) pb += op.len;
        }
    }

    ops.swap(out);
}


/* -------------------------------------------- Normalize Homopolymer Bubbles -------------------------------------------- */
static void print_alignment_with_mask_(
    const std::string& ref_seq,
    const std::string& qry_seq,
    const std::vector<uint64_t>& ref_mask,
    const std::vector<uint64_t>& qry_mask,
    const std::string& cigar
) {
    auto test_bit = [](const std::vector<uint64_t>& mask, uint32_t pos) -> bool {
        const uint32_t w = pos >> 6;
        return w < mask.size() && (mask[w] & (uint64_t(1) << (pos & 63)));
    };

    std::string r_aln;
    std::string q_aln;
    std::string mid;
    std::string r_msk;
    std::string q_msk;

    const std::vector<CIGAR::COp> ops = CIGAR::parse(cigar);

    uint32_t pr = 0;
    uint32_t pq = 0;

    for (const CIGAR::COp& op : ops) {
        for (uint32_t k = 0; k < op.len; ++k) {
            switch (op.op) {
                case '=':
                case 'M': {
                    const char rc = pr < ref_seq.size() ? ref_seq[pr] : '?';
                    const char qc = pq < qry_seq.size() ? qry_seq[pq] : '?';

                    r_aln += rc;
                    q_aln += qc;
                    mid += (rc == qc ? '|' : '.');

                    r_msk += test_bit(ref_mask, pr) ? '.' : ' ';
                    q_msk += test_bit(qry_mask, pq) ? '.' : ' ';

                    ++pr;
                    ++pq;
                } break;

                case 'X': {
                    const char rc = pr < ref_seq.size() ? ref_seq[pr] : '?';
                    const char qc = pq < qry_seq.size() ? qry_seq[pq] : '?';

                    r_aln += rc;
                    q_aln += qc;
                    mid += '*';

                    r_msk += test_bit(ref_mask, pr) ? '.' : ' ';
                    q_msk += test_bit(qry_mask, pq) ? '.' : ' ';

                    ++pr;
                    ++pq;
                } break;

                case 'D': {
                    const char rc = pr < ref_seq.size() ? ref_seq[pr] : '?';

                    r_aln += rc;
                    q_aln += '-';
                    mid += ' ';

                    r_msk += test_bit(ref_mask, pr) ? '.' : ' ';
                    q_msk += ' ';

                    ++pr;
                } break;

                case 'I': {
                    const char qc = pq < qry_seq.size() ? qry_seq[pq] : '?';

                    r_aln += '-';
                    q_aln += qc;
                    mid += ' ';

                    r_msk += ' ';
                    q_msk += test_bit(qry_mask, pq) ? '.' : ' ';

                    ++pq;
                } break;

                case 'S': {
                    const char qc = pq < qry_seq.size() ? qry_seq[pq] : '?';

                    r_aln += '-';
                    q_aln += qc;
                    mid += ' ';

                    r_msk += ' ';
                    q_msk += test_bit(qry_mask, pq) ? '.' : ' ';

                    ++pq;
                } break;

                case 'H':
                    break;

                default:
                    r_aln += '?';
                    q_aln += '?';
                    mid += '?';
                    r_msk += ' ';
                    q_msk += ' ';
                    break;
            }
        }
    }

    debug_stream() << "  - " << " mask" << ": " << r_msk << "\n";
    debug_stream() << "  - " << "r_seq" << ": " << r_aln << "\n";
    debug_stream() << "  - " << "cigar" << ": " << mid << "\n";
    debug_stream() << "  - " << "q_seq" << ": " << q_aln << "\n";
    debug_stream() << "  - " << " mask" << ": " << q_msk << "\n";
}

void GfaCollapser::normalize_homopolymer_bubbles(
    const std::vector<GfaBubble::Bubble>& bubbles,
    uint32_t max_path_len
) {
    stage_stream() << "Evening out tandem repeat lengths in bubbles (--repeat_norm_len) ...\n";

    struct Branch {
        Vertex vertex{Vertex::none()};
        NodeId segment{NodeId::none()};
        std::string seq;
        std::vector<uint64_t> mask;
    };

    struct Insert {
        uint32_t pos{0};
        std::string seq;
    };

    auto trim_path = [](const std::vector<Vertex>& path, Vertex source, Vertex sink) {
        size_t beg = 0;
        size_t end = path.size();

        if (beg < end && path[beg] == source) ++beg;
        if (beg < end && path[end - 1] == sink) --end;

        return std::vector<Vertex>(path.begin() + beg, path.begin() + end);
    };

    auto mask_all = [](const std::vector<uint64_t>& mask, uint32_t beg, uint32_t end) {
        if (beg >= end) return false;

        for (uint32_t p = beg; p < end; ++p) {
            const uint32_t w = p >> 6;

            if (w >= mask.size()) return false;
            if ((mask[w] & (uint64_t(1) << (p & 63))) == 0) return false;
        }

        return true;
    };

    auto mask_any = [](const std::vector<uint64_t>& mask, uint32_t beg, uint32_t end) {
        if (beg >= end) return false;

        for (uint32_t p = beg; p < end; ++p) {
            const uint32_t w = p >> 6;

            if (w < mask.size() && (mask[w] & (uint64_t(1) << (p & 63)))) {
                return true;
            }
        }

        return false;
    };

    auto has_mask = [&](const std::vector<uint64_t>& mask) {
        for (uint64_t x : mask) {
            if (x != 0) return true;
        }

        return false;
    };

    auto coord_like_name = [](const std::string& name) {
        const size_t c = name.rfind(':');
        const size_t d = name.rfind('-');

        return c != std::string::npos && d != std::string::npos && c < d && d + 1 < name.size();
    };

    auto next_clean_id = [&]() -> uint64_t {
        uint64_t next = 0;

        for (const GfaNode& n : nodes_) {
            if (n.deleted) continue;

            const std::string& name = n.name;

            if (name.size() <= 5) continue;
            if (name.compare(0, 5, "clean") != 0) continue;

            bool numeric = true;

            for (size_t i = 5; i < name.size(); ++i) {
                if (!std::isdigit(static_cast<unsigned char>(name[i]))) {
                    numeric = false;
                    break;
                }
            }

            if (!numeric) continue;

            const uint64_t id = std::stoull(name.substr(5));
            next = std::max<uint64_t>(next, id + 1);
        }

        return next;
    };

    uint64_t clean_id = next_clean_id();

    auto rename_if_needed = [&](NodeId sid, uint32_t len) {
        if (sid >= nodes_.size()) return;

        if (!coord_like_name(nodes_[sid].name)) return;

        name_to_id_map_.erase(nodes_[sid].name);

        while (true) {
            std::string new_name = "clean" + std::to_string(clean_id++) + ":0-" + std::to_string(len);

            if (node_id(new_name) == NodeId::none()) {
                nodes_[sid].name = std::move(new_name);
                name_to_id_map_[nodes_[sid].name] = sid;
                return;
            }
        }
    };

    auto build_branch = [&](const std::vector<Vertex>& raw_path, Vertex source, Vertex sink, Branch& b) {
        const std::vector<Vertex> inner = trim_path(raw_path, source, sink);

        if (inner.size() != 1) return false;

        b.vertex = inner.front();
        b.segment = b.vertex.node();

        if (b.segment >= nodes_.size()) return false;
        if (nodes_[b.segment].deleted || nodes_[b.segment].is_complex) return false;
        if (nodes_[b.segment].sequence.empty() || nodes_[b.segment].sequence == "*") return false;

        b.seq = get_oriented_sequence(b.vertex);

        if (b.seq.empty() || b.seq == "*") return false;
        if (b.seq.size() > max_path_len) return false;

        b.mask = build_tandem_repeat_mask_(
            b.seq,
            collapser_params_.repeat_mask_min_len,
            collapser_params_.repeat_mask_max_period,
            /*max_mismatch=*/0
        );

        return true;
    };

    auto repeat_interval_ok = [&](const Branch& b, uint32_t beg, uint32_t end) {
        if (mask_all(b.mask, beg, end)) return true;

        const uint32_t n = static_cast<uint32_t>(b.seq.size());
        const uint32_t pad = std::max<uint32_t>(collapser_params_.repeat_mask_max_period, end - beg);

        const uint32_t ctx_beg = beg > pad ? beg - pad : 0;
        const uint32_t ctx_end = std::min<uint32_t>(n, end + pad);

        return mask_any(b.mask, ctx_beg, ctx_end);
    };

    auto rebuild_with_inserts = [](
        const std::string& seq,
        std::vector<Insert>& inserts,
        std::string& out
    ) {
        if (inserts.empty()) return false;

        std::stable_sort(
            inserts.begin(),
            inserts.end(),
            [](const Insert& a, const Insert& b) {
                return a.pos < b.pos;
            }
        );

        size_t extra_len = 0;

        for (const Insert& ins : inserts) {
            extra_len += ins.seq.size();
        }

        out.clear();
        out.reserve(seq.size() + extra_len);

        uint32_t cur = 0;

        for (const Insert& ins : inserts) {
            const uint32_t p = std::min<uint32_t>(ins.pos, seq.size());

            if (cur < p) {
                out.append(seq.data() + cur, p - cur);
            }

            out += ins.seq;
            cur = p;
        }

        if (cur < seq.size()) {
            out.append(seq.data() + cur, seq.size() - cur);
        }

        return out.size() > seq.size();
    };

    auto make_new_oriented_seq = [&](
        const Branch& ref,
        const Branch& query,
        std::string& new_ref_seq,
        std::string& new_query_seq,
        std::string& cigar_out
    ) {
        // const auto hits = align_short_mm2_(
        const auto hits = align_short_wfa_(
            node_name(ref.segment),
            node_name(query.segment),
            ref.seq,
            query.seq
        );

        const auto hit = std::find_if(hits.begin(), hits.end(), [&](const MmWfaHit& h) {
            return h.r_beg == 0 && h.q_beg == 0 && h.r_end == ref.seq.size() && h.q_end == query.seq.size();
        });
        if (hit == hits.end()) return false;

        const std::string& cigar = hit->cigar;
        cigar_out = cigar;

        if (cigar.empty() || cigar == "*") return false;

        const std::vector<CIGAR::COp> ops = CIGAR::parse(cigar);

        std::vector<Insert> ref_inserts;
        std::vector<Insert> query_inserts;

        uint32_t pa = 0;
        uint32_t pb = 0;

        auto choose_insert_pos_for_repeat_base = [](
            const std::string& seq,
            uint32_t x,
            char base,
            uint32_t max_period
        ) -> uint32_t {
            const uint32_t n = static_cast<uint32_t>(seq.size());

            if (x >= n || max_period == 0) {
                return std::min<uint32_t>(x, n);
            }

            struct Score {
                uint32_t support{0};
                uint32_t period{1};
            };

            auto evaluate = [&](uint32_t pos) {
                const uint32_t m = n + 1;

                auto at = [&](uint32_t i) -> char {
                    if (i < pos) return seq[i];
                    if (i == pos) return base;
                    return seq[i - 1];
                };

                Score best;

                for (uint32_t p = 1; p <= max_period && p < m; ++p) {
                    uint32_t left = 0;
                    uint32_t right = 0;

                    for (uint32_t i = pos; i >= p; --i) {
                        if (at(i) != at(i - p)) break;
                        ++left;
                        if (i == p) break;
                    }

                    for (uint32_t i = pos + p; i < m; ++i) {
                        if (at(i) != at(i - p)) break;
                        ++right;
                    }

                    const uint32_t support = left + right;

                    const uint64_t lhs = uint64_t(support) * best.period;
                    const uint64_t rhs = uint64_t(best.support) * p;

                    if (lhs > rhs || (lhs == rhs && support > best.support) || (lhs == rhs && support == best.support && p < best.period)) {
                        best.support = support;
                        best.period = p;
                    }
                }

                return best;
            };

            const Score before = evaluate(x);
            const Score after = evaluate(x + 1);

            const uint64_t before_units = uint64_t(before.support) * after.period;
            const uint64_t after_units = uint64_t(after.support) * before.period;

            if (after_units > before_units) {
                return x + 1;
            }

            if (before_units > after_units) {
                return x;
            }

            if (after.support > before.support) {
                return x + 1;
            }

            if (before.support > after.support) {
                return x;
            }

            if (after.period < before.period) {
                return x + 1;
            }

            return x;
        };

        for (const CIGAR::COp& op : ops) {
            switch (op.op) {
                case '=':
                case 'M': {
                    pa += op.len;
                    pb += op.len;
                } break;

                case 'X': {
                    for (uint32_t k = 0; k < op.len; ++k) {
                        const uint32_t xa = pa + k;
                        const uint32_t xb = pb + k;

                        const bool ref_repeat = mask_all(ref.mask, xa, xa + 1);
                        const bool query_repeat = mask_all(query.mask, xb, xb + 1);

                        if (ref_repeat && query_repeat) {
                            const char ref_base = ref.seq[xa];
                            const char query_base = query.seq[xb];

                            const uint32_t query_pos = choose_insert_pos_for_repeat_base(query.seq, xb, ref_base, collapser_params_.repeat_mask_max_period);
                            const uint32_t ref_pos = choose_insert_pos_for_repeat_base(ref.seq, xa, query_base, collapser_params_.repeat_mask_max_period);

                            query_inserts.push_back(Insert{query_pos, std::string(1, ref_base)});
                            ref_inserts.push_back(Insert{ref_pos, std::string(1, query_base)});
                        }
                    }

                    pa += op.len;
                    pb += op.len;
                } break;

                case 'D': {
                    if (repeat_interval_ok(ref, pa, pa + op.len)) {
                        query_inserts.push_back(Insert{pb, ref.seq.substr(pa, op.len)});
                    }

                    pa += op.len;
                } break;

                case 'I': {
                    if (repeat_interval_ok(query, pb, pb + op.len)) {
                        ref_inserts.push_back(Insert{pa, query.seq.substr(pb, op.len)});
                    }

                    pb += op.len;
                } break;

                case 'S':
                case 'H':
                    break;

                default:
                    return false;
            }
        }

        const bool changed_ref = rebuild_with_inserts(ref.seq, ref_inserts, new_ref_seq);
        const bool changed_query = rebuild_with_inserts(query.seq, query_inserts, new_query_seq);

        return changed_ref || changed_query;
    };

    auto apply_oriented_seq = [&](const Branch& b, const std::string& oriented_seq) {
        if (oriented_seq.empty()) return false;
        if (b.segment >= nodes_.size()) return false;
        if (nodes_[b.segment].deleted || nodes_[b.segment].sequence == "*") return false;

        const uint32_t old_len = nodes_[b.segment].length;

        if (b.vertex.is_reverse()) {
            nodes_[b.segment].sequence = seqUtils::revcomp(oriented_seq);
        } else {
            nodes_[b.segment].sequence = oriented_seq;
        }

        nodes_[b.segment].length = static_cast<uint32_t>(nodes_[b.segment].sequence.size());

        if (nodes_[b.segment].length <= old_len) return false;

        total_node_length_ += nodes_[b.segment].length - old_len;

        rename_if_needed(b.segment, nodes_[b.segment].length);

        return true;
    };

    size_t normalized_bubbles = 0;
    size_t extended_nodes = 0;
    uint64_t added_bp = 0;

    ProgressTracker prog(bubbles.size());

    for (const GfaBubble::Bubble& bubble : bubbles) {
        prog.hit();

        const Vertex source = bubble.get_source();
        const Vertex sink = bubble.get_sink();

        if (source == Vertex::none() || sink == Vertex::none()) continue;

        const auto& paths = bubble.get_paths();

        if (paths.size() < 2) continue;

        std::vector<Branch> branches;
        branches.reserve(paths.size());

        bool ok = true;
        bool has_repeat = false;

        for (const auto& path : paths) {
            Branch b;

            if (!build_branch(path, source, sink, b)) {
                ok = false;
                break;
            }

            has_repeat = has_repeat || has_mask(b.mask);
            branches.emplace_back(std::move(b));
        }

        if (!ok || branches.size() < 2) continue;
        if (!has_repeat) continue;

        size_t template_i = 0;

        for (size_t i = 1; i < branches.size(); ++i) {
            if (branches[i].seq.size() > branches[template_i].seq.size()) {
                template_i = i;
            }
        }

        const Branch& tmpl = branches[template_i];

        bool changed_this_bubble = false;

        if (DEBUG_ENABLED) {
            debug_stream() << "Branches: " << branches.size() << "\n";
        }

        for (size_t i = 0; i < branches.size(); ++i) {
            if (i == template_i) continue;

            Branch& target = branches[i];

            std::string new_ref_seq;
            std::string new_query_seq;
            std::string cigar;

            if (!make_new_oriented_seq(tmpl, target, new_ref_seq, new_query_seq, cigar)) { continue; }

            if (!new_ref_seq.empty() && new_ref_seq.size() <= max_path_len) {
                const uint32_t old_len = static_cast<uint32_t>(tmpl.seq.size());
                const std::string old_name = node_name(tmpl.segment);
                const std::string old_seq = tmpl.seq;

                if (apply_oriented_seq(tmpl, new_ref_seq)) {
                    const uint32_t delta = static_cast<uint32_t>(new_ref_seq.size()) - old_len;

                    added_bp += delta;
                    ++extended_nodes;
                    changed_this_bubble = true;

                    if (DEBUG_ENABLED) {
                        debug_stream() << "  - change: " << old_name << " -> " << node_name(tmpl.segment) << "\n";
                        debug_stream() << "  - cigar: " << cigar << "\n";
                        print_alignment_with_mask_(old_seq, target.seq, tmpl.mask, target.mask, cigar);
                        debug_stream() << "  - n_seq: " << new_ref_seq << "\n";
                    }
                }
            }

            if (!new_query_seq.empty() && new_query_seq.size() <= max_path_len) {
                const uint32_t old_len = static_cast<uint32_t>(target.seq.size());
                const std::string old_name = node_name(target.segment);
                const std::string old_seq = target.seq;

                if (apply_oriented_seq(target, new_query_seq)) {
                    const uint32_t delta = static_cast<uint32_t>(new_query_seq.size()) - old_len;

                    added_bp += delta;
                    ++extended_nodes;
                    changed_this_bubble = true;

                    if (DEBUG_ENABLED) {
                        debug_stream() << "  - change: " << old_name << " -> " << node_name(target.segment) << "\n";
                        debug_stream() << "  - cigar: " << cigar << "\n";
                        print_alignment_with_mask_(tmpl.seq, old_seq, tmpl.mask, target.mask, cigar);
                        debug_stream() << "  - n_seq: " << new_query_seq << "\n";
                    }
                }
            }
        }

        if (changed_this_bubble) {
            ++normalized_bubbles;
        }
    }

    if (extended_nodes > 0) {
        rebuild_after_edits_();
    }

    log_stream() << "  - Bubbles evened out: " << normalized_bubbles << "\n";
    log_stream() << "  - Nodes extended: " << extended_nodes << "\n";
    log_stream() << "  - Sequence added: " << added_bp << " bp\n";
}


/* -------------------------------------------- collapse unitigs -------------------------------------------- */
// The linear chain through start (one arc out, one arc in, same samples, no P line end); false for a lone vertex or a chain whose last vertex links to its first
bool GfaCollapser::try_build_chain_(
    Vertex start,
    const std::vector<uint8_t>& path_end,
    std::vector<Vertex>& chain,
    std::vector<size_t>& edge_idx_seq
) {
    chain.clear();
    edge_idx_seq.clear();

    Vertex head = start;

    for (;;) {
        auto in_idxs = in_arc_ids_(head, true);
        if (in_idxs.size() != 1) break;

        const GfaArc& in_e = arcs_[in_idxs[0]];
        const Vertex pred = in_e.source;

        if (out_arc_ids_(pred, true).size() != 1) break;
        if (!same_node_sample(pred.node(), head.node())) break;
        if (path_end[pred.id()] || path_end[head.flip().id()]) break;

        head = pred;
        if (head == start) return false;
    }

    chain.push_back(head);
    Vertex cur = head;

    while (true) {
        auto out_idxs = out_arc_ids_(cur, true);
        if (out_idxs.size() != 1) break;

        const GfaArc& arc = arcs_[out_idxs[0]];
        const Vertex w = arc.target;

        if (in_arc_ids_(w, true).size() != 1) break;
        if (!same_node_sample(cur.node(), w.node())) break;
        if (path_end[cur.id()] || path_end[w.flip().id()]) break;

        edge_idx_seq.push_back(out_idxs[0]);
        chain.push_back(w);

        if (out_arc_ids_(w, true).size() != 1) break;

        cur = w;
    }

    for (size_t ei : out_arc_ids_(chain.back(), true)) {
        if (arcs_[ei].target == chain.front()) return false;
    }
    return chain.size() >= 2;
}

void GfaCollapser::merge_linear_chains() {
    stage_stream() << "Merging unbranched chains of nodes ...\n";

    bool has_overlap = false;
    for (const auto& a : arcs_) {
        if (a.deleted) continue;
        if ((a.ov != INT32_MAX && a.ov > 0) || (a.ow != INT32_MAX && a.ow > 0)) {
            has_overlap = true;
            break;
        }
    }

    if (has_overlap) {
        warning_stream() << "  ! Links still have overlaps; nodes are not merged\n";
        return;
    }

    std::vector<uint8_t> path_end(nodes_.size() * 2, 0);
    for (const GfaPath& path : paths_) {
        path_end[path.vertices.back().id()] = 1;
        path_end[path.vertices.front().flip().id()] = 1;
    }

    // Mark segments that have been included in a chain to avoid duplicate collection in the same round
    std::vector<uint8_t> used(nodes_.size(), 0);
    size_t nodes_merged_num = 0;

    gfaName namer;
    ProgressTracker prog(nodes_.size());

    // A chain's pending changes
    struct Pending {
        std::string new_name;
        std::string merged_seq;
        std::vector<Vertex>   chain_vtx;
        std::vector<size_t>   edge_idx_seq;
        std::vector<uint32_t> sample_ids;
        std::vector<Vertex>   in_src_vs;
        std::vector<size_t>   in_del_idxs;
        std::vector<Vertex>   out_dst_ws;
        std::vector<size_t>   out_del_idxs;
        Vertex head = Vertex::none();
        Vertex tail = Vertex::none();
    };

    std::vector<Pending> pendings;
    pendings.reserve(1024);

    auto outdeg = [&](Vertex v){ return std::ranges::distance(out_arcs(v)); };

    // 2. Traverse all segments and collect candidate chains by "true chain head"
    for (uint32_t seg_id = 0; seg_id < nodes_.size(); ++seg_id) {
        prog.hit();
        if (used[seg_id] || nodes_[seg_id].deleted) continue;

        Vertex vf = NodeId(seg_id).forward();
        Vertex vr = vf.flip();

        std::vector<Vertex> candidates;
        if (outdeg(vf) == 1) candidates.push_back(vf);
        if (outdeg(vr) == 1) candidates.push_back(vr);
        if (candidates.empty()) continue;

        std::vector<Vertex> chain;
        std::vector<size_t> edge_idx_seq;
        bool built = false;
        for (Vertex cand : candidates) {
            if (try_build_chain_(cand, path_end, chain, edge_idx_seq)) { built = true; break; }
        }
        if (!built) continue;

        bool conflict = false;
        for (Vertex vtx : chain) {
            NodeId sid = vtx.node();
            if (sid < used.size() && (used[sid] || nodes_[sid].deleted) || nodes_[sid].is_complex) { conflict = true; break; }
        }
        if (conflict) continue;

        std::string merged = get_oriented_sequence(chain.front());
        for (size_t i = 0; i < edge_idx_seq.size(); ++i) {
            const GfaArc& a = arcs_[edge_idx_seq[i]];
            Vertex w = a.target;
            std::string wseq = get_oriented_sequence(w);
            uint32_t ow = (a.ow == INT32_MAX ? 0u : (uint32_t)std::max(0, a.ow));
            if (ow < wseq.size()) merged.append(wseq.begin() + ow, wseq.end());
        }

        std::vector<std::string> oriented_parts;
        oriented_parts.reserve(chain.size());
        for (Vertex vtx : chain) {
            NodeId sid = vtx.node();
            bool  is_rev = vtx.is_reverse();
            std::string base = nodes_[sid].name;
            if (is_rev) base = namer.force_name_dir(base, is_rev);
            oriented_parts.push_back(base);
        }
        std::string new_name = namer.merge_chain_names(oriented_parts);

        // sample IDs
        std::vector<uint32_t> merged_sample_ids;
        for (Vertex vtx : chain) {
            NodeId sid = vtx.node();
            if (sid < nodes_.size()) {
                merge_sample_ids_into(merged_sample_ids, nodes_[sid].sample_ids);
            }
        }

        Pending P;
        P.new_name   = std::move(new_name);
        P.merged_seq = std::move(merged);
        P.chain_vtx  = chain;
        P.edge_idx_seq = edge_idx_seq;
        P.sample_ids = std::move(merged_sample_ids);

        // Record head/tail vertices
        P.head = chain.front();
        P.tail = chain.back();

        for (size_t ei : in_arc_ids_(P.head)) {
            P.in_src_vs.push_back(arcs_[ei].source);
            P.in_del_idxs.push_back(ei);
        }
        for (size_t ei : out_arc_ids_(P.tail)) {
            P.out_dst_ws.push_back(arcs_[ei].target);
            P.out_del_idxs.push_back(ei);
        }

        for (Vertex vtx : P.chain_vtx) {
            NodeId sid = vtx.node();
            if (sid < used.size()) used[sid] = 1;
        }
        pendings.emplace_back(std::move(P));
        nodes_merged_num += chain.size();
    }

    // First create all new segments and establish the mapping from "old endpoints -> new vertices"
    std::vector<Vertex> new_vertices; new_vertices.reserve(pendings.size());
    // Mapping: the "head/tail (directed vertex)" of a chain -> the new_vertex after merging
    std::unordered_map<Vertex, Vertex> bound2new; bound2new.reserve(pendings.size()*2);

    // Add all new segments
    for (auto &P : pendings) {
        NodeId new_seg_id = add_node_(P.new_name, P.merged_seq, P.sample_ids);
        for (Vertex vtx : P.chain_vtx) {
            const NodeId sid = vtx.node();
            merge_variant_tags_into(nodes_[new_seg_id].aux, nodes_[sid].aux);
        }
        Vertex new_vertex = new_seg_id.forward();
        new_vertices.push_back(new_vertex);
    }
    // Build head/tail to new_vertex maps
    for (size_t i = 0; i < pendings.size(); ++i) {
        bound2new[pendings[i].head] = new_vertices[i];
        bound2new[pendings[i].tail] = new_vertices[i];
        auto head_rev = pendings[i].head.flip();
        auto tail_rev = pendings[i].tail.flip();
        bound2new[head_rev] = new_vertices[i].flip();
        bound2new[tail_rev] = new_vertices[i].flip();
    }

    std::unordered_map<Vertex, Vertex> path_replacements;
    path_replacements.reserve(nodes_merged_num * 2);
    for (size_t i = 0; i < pendings.size(); ++i) {
        for (Vertex vertex : pendings[i].chain_vtx) {
            path_replacements[vertex] = new_vertices[i];
            path_replacements[vertex.flip()] = new_vertices[i].flip();
        }
    }
    for (GfaPath& path : paths_) {
        std::vector<Vertex> rewritten;
        rewritten.reserve(path.vertices.size());
        for (Vertex vertex : path.vertices) {
            const auto found = path_replacements.find(vertex);
            if (found != path_replacements.end()) vertex = found->second;
            if (!rewritten.empty() && rewritten.back() == vertex) continue;
            rewritten.push_back(vertex);
        }
        path.vertices.swap(rewritten);
    }

    std::unordered_set<uint64_t> edge_seen;
    edge_seen.reserve(pendings.size() * 8);

    // Reconnect
    for (size_t i = 0; i < pendings.size(); ++i) {
        auto &P = pendings[i];
        Vertex newv = new_vertices[i];

        // v -> newv
        for (Vertex v : P.in_src_vs) {
            Vertex src = v;
            auto it = bound2new.find(v);
            if (it != bound2new.end()) src = it->second;

            if (src == newv) continue;  // avoid self-loop
            uint64_t k = arc_key(src, newv);
            if (edge_seen.insert(k).second) {  // deduplicate
                add_arc_(src, newv, 0, 0);
            }
        }

        // newv -> w
        for (Vertex w : P.out_dst_ws) {
            Vertex dst = w;
            auto it = bound2new.find(w);
            if (it != bound2new.end()) dst = it->second;

            if (dst == newv) continue;  // avoid self-loop
            uint64_t k = arc_key(newv, dst);
            if (edge_seen.insert(k).second) {  // deduplicate
                add_arc_(newv, dst, 0, 0);
            }
        }

        // Mark old edges for deletion
        for (size_t ei : P.in_del_idxs)  arcs_[ei].deleted = true;
        for (size_t ei : P.out_del_idxs) arcs_[ei].deleted = true;
        for (size_t ei : P.edge_idx_seq) arcs_[ei].deleted = true;
    }

    for (auto &P : pendings) {
        if (P.chain_vtx.size() >= 2) {
            for (Vertex vtx : P.chain_vtx) {
                NodeId sid = vtx.node();
                delete_node_(sid);
            }
        }
    }

    rebuild_after_edits_();
    log_stream() << "  - Nodes merged: " << nodes_merged_num << "\n";
}


/* -------------------------------------------- Collapse Homologous Sequences -------------------------------------------- */
uint32_t GfaCollapser::aligned_length_(
    uint32_t beg_a, uint32_t end_a,
    uint32_t beg_b, uint32_t end_b
) noexcept {
    return std::min(end_a - beg_a, end_b - beg_b);
}

bool GfaCollapser::keep_homologous_alignment_(
    uint32_t aligned_len,
    uint64_t ref_len,
    uint64_t qry_len
) const noexcept {
    if (collapser_params_.min_ali_len == 0 || aligned_len >= collapser_params_.min_ali_len) return true;

    const uint64_t shorter_len = std::min(ref_len, qry_len);
    return shorter_len > 0 && shorter_len <= collapser_params_.min_ali_len &&
        static_cast<double>(aligned_len) / shorter_len >= collapser_params_.min_cov;
}

void GfaCollapser::filter_short_homologous_alignments_(
    std::vector<BubbleAlignment>& alignments,
    uint64_t ref_len,
    uint64_t qry_len
) const {
    if (collapser_params_.min_ali_len == 0) return;

    alignments.erase(
        std::remove_if(alignments.begin(), alignments.end(), [&](const BubbleAlignment& alignment) {
            return !keep_homologous_alignment_(aligned_length_(
                alignment.beg_a, alignment.end_a,
                alignment.beg_b, alignment.end_b
            ), ref_len, qry_len);
        }),
        alignments.end()
    );
}

std::vector<GfaCollapser::BubbleAlignment> GfaCollapser::align_subpaths_(
    const std::vector<Vertex>& subA,
    const std::vector<Vertex>& subB,
    const path_pair_split::Span& spanA,
    const path_pair_split::Span& spanB
) {
    // ------------------------------------------------ Structure ------------------------------------------------
    struct Piece {
        Vertex   vtx;
        uint32_t cb = 0, ce = 0; // concat coords in sliced sequence
        uint32_t ob = 0, oe = 0; // oriented node coords
    };

    // ------------------------------------------------ Helper functions ------------------------------------------------
    auto len_of = [this](Vertex v) {
        return node_length(v.node());
    };
    auto rev_of = [](Vertex v) {
        return v.is_reverse();
    };

    auto build = [&](const std::vector<Vertex>& path, const path_pair_split::Span& span, std::string& seq, std::vector<Piece>& pieces) -> bool {
        seq.clear();
        pieces.clear();
        if (path.empty()) return false;

        auto overlap_of = [this](Vertex v, Vertex w) {
            return get_arc_ow(v, w);
        };

        path_pair_split::PathLayout<Vertex, decltype(len_of), decltype(rev_of), decltype(overlap_of)> layout(path, len_of, rev_of, overlap_of);

        uint32_t cur = layout.abs(span.beg);
        const uint32_t end = layout.abs(span.end);
        uint32_t out_pos = 0;

        while (cur < end) {
            auto p = layout.pos(cur);
            if (p.node >= path.size()) break;

            Vertex vtx = path[p.node];
            NodeId sid = vtx.node();
            uint32_t L = node_length(sid);

            uint32_t ob = p.off;
            const uint32_t take = ob < L ? std::min<uint32_t>(L - ob, end - cur) : 0;
            const uint32_t oe = ob + take;

            if (ob < oe) {
                std::string s = get_oriented_sequence(vtx);
                if (s.empty() || s == "*" || oe > s.size()) {
                    seq.clear();
                    pieces.clear();
                    return false;
                }
                seq.append(s.data() + ob, oe - ob);
                pieces.push_back({vtx, out_pos, out_pos + (oe - ob), ob, oe});
                out_pos += oe - ob;
            }

            cur = layout.abs({p.node + 1, 0});
        }

        return cur >= end && !pieces.empty();
    };

    auto split = [&](const std::vector<Piece>& A, const std::vector<Piece>& B, const BubbleAlignment& big) {
        std::vector<BubbleAlignment> out;
        if (A.empty() || B.empty() || big.ops.empty()) return out;

        size_t ia = 0, ib = 0;
        uint32_t pa = big.beg_a, pb = big.beg_b;

        size_t seg_ia = 0, seg_ib = 0;
        uint32_t ba = pa, bb = pb;
        bool started = false;
        std::vector<CIGAR::COp> ops;

        auto advance_if_needed = [&]() {
            while (ia + 1 < A.size() && pa >= A[ia].ce) ++ia;
            while (ib + 1 < B.size() && pb >= B[ib].ce) ++ib;
        };

        auto flush = [&]() {
            if (!started || ops.empty() || !CIGAR::has_match(ops)) {
                ops.clear();
                started = false;
                return;
            }

            if (seg_ia >= A.size() || seg_ib >= B.size()) {
                ops.clear();
                started = false;
                return;
            }

            const Piece& x = A[seg_ia];
            const Piece& y = B[seg_ib];

            if (ba < x.cb || pa > x.ce || bb < y.cb || pb > y.ce) {
                ops.clear();
                started = false;
                return;
            }

            NodeId sid_a = x.vtx.node();
            NodeId sid_b = y.vtx.node();
            uint32_t len_a = node_length(sid_a);
            uint32_t len_b = node_length(sid_b);

            // If either of the two segments is complex, ignore the alignment result (2026-06-21, 0.1.3-r12)
            if (node_is_complex(sid_a) || node_is_complex(sid_b)) {
                ops.clear();
                started = false;
                ba = pa;
                bb = pb;
                return;
            }

            // If the two segments share any root name, ignore the alignment result (2026-06-02, 0.1.3-r9)
            {
                std::vector<std::string> roots_a;
                std::vector<std::string> roots_b;

                gfaName::collect_roots_from_name(node_name(sid_a), roots_a);
                gfaName::collect_roots_from_name(node_name(sid_b), roots_b);

                if (gfaName::roots_intersect(roots_a, roots_b)) {
                    ops.clear();
                    started = false;
                    ba = pa;
                    bb = pb;
                    return;
                }
            }

            uint32_t oa0 = x.ob + (ba - x.cb);
            uint32_t oa1 = x.ob + (pa - x.cb);
            uint32_t ob0 = y.ob + (bb - y.cb);
            uint32_t ob1 = y.ob + (pb - y.cb);

            if (oa0 >= oa1 || ob0 >= ob1) {
                ops.clear();
                started = false;
                ba = pa;
                bb = pb;
                return;
            }

            uint32_t fa0, fa1, fb0, fb1;
            if (x.vtx.is_reverse()) {
                fa0 = len_a - oa1;
                fa1 = len_a - oa0;
            } else {
                fa0 = oa0;
                fa1 = oa1;
            }

            if (y.vtx.is_reverse()) {
                fb0 = len_b - ob1;
                fb1 = len_b - ob0;
            } else {
                fb0 = ob0;
                fb1 = ob1;
            }

            out.emplace_back(
                node_name(sid_a),
                node_name(sid_b),
                fa0, fa1,
                fb0, fb1,
                x.vtx, y.vtx,
                big.mapq,
                std::move(ops)
            );
            out.back().min_eq_checked = big.min_eq_checked;
            out.back().direct_equal = big.direct_equal;

            ops.clear();
            started = false;
            ba = pa;
            bb = pb;
        };

        for (const auto& cop : big.ops) {
            uint32_t left = cop.len;
            const bool ca = path_pair_split::consumes_a(cop.op);
            const bool cb = path_pair_split::consumes_b(cop.op);

            while (left && ia < A.size() && ib < B.size()) {
                if (!started) advance_if_needed();
                if (ia >= A.size() || ib >= B.size()) break;

                uint32_t step = left;
                if (ca) step = std::min(step, A[ia].ce - pa);
                if (cb) step = std::min(step, B[ib].ce - pb);

                if (step == 0) {
                    flush();
                    advance_if_needed();
                    ba = pa;
                    bb = pb;
                    continue;
                }

                if (!started) {
                    started = true;
                    seg_ia = ia;
                    seg_ib = ib;
                    ba = pa;
                    bb = pb;
                }

                if (!ops.empty() && ops.back().op == cop.op) {
                    ops.back().len += step;
                } else {
                    ops.emplace_back(step, cop.op);
                }

                if (ca) pa += step;
                if (cb) pb += step;
                left -= step;

                const bool hit_a = ca && pa == A[ia].ce;
                const bool hit_b = cb && pb == B[ib].ce;

                if (hit_a || hit_b) {
                    flush();
                    advance_if_needed();
                    ba = pa;
                    bb = pb;
                }
            }
        }

        flush();
        return out;
    };

    // ------------------------------------------------ Alignment ------------------------------------------------
    std::string seq_a, seq_b;
    std::vector<Piece> piecesA, piecesB;
    if (!build(subA, spanA, seq_a, piecesA) || !build(subB, spanB, seq_b, piecesB)) return {};

    const minimizerdna::MinimizerBuilder mzb(mm_opt_);
    uint32_t k_w_max = (std::max(
        static_cast<uint32_t>(alignment_options_.chain.k),
        static_cast<uint32_t>(alignment_options_.chain.w)
    ) + 1);
    uint32_t hk_hw_max = (std::max(static_cast<uint32_t>(mm_opt_.k), static_cast<uint32_t>(mm_opt_.w)) + 1) * 5;

    std::string name_a, name_b;
    for (const auto& p : piecesA) {
        if (!name_a.empty()) name_a += ";";
        name_a += node_name(p.vtx.node());
    }
    for (const auto& p : piecesB) {
        if (!name_b.empty()) name_b += ";";
        name_b += node_name(p.vtx.node());
    }

    if (seq_a.size() <= k_w_max || seq_b.size() <= k_w_max) {
        if (seq_a != seq_b && std::min(seq_a.size(), seq_b.size()) < static_cast<size_t>(params_.min_eq)) {
            debug_stream() << "    - skip: " << name_a << " vs " << name_b << " | too short and not equal" << "\n";
            return {};
        }
    }
    
    if (seq_a.size() >= hk_hw_max && seq_b.size() >= k_w_max) {
        if (mzb.max_containment(seq_a, seq_b) < collapser_params_.min_cov) {
            debug_stream() << "    - skip: " << name_a << " vs " << name_b << " | containment: " << mzb.max_containment(seq_a, seq_b) << "\n";
            return {};
        }
    }

    auto big = align_and_pack_(
        piecesA.front().vtx.node().forward(),
        piecesB.front().vtx.node().forward(),
        name_a, name_b,
        seq_a, seq_b,
        0, static_cast<uint32_t>(seq_a.size()),
        0, static_cast<uint32_t>(seq_b.size())
    );
    filter_short_homologous_alignments_(big, seq_a.size(), seq_b.size());

    const std::vector<uint64_t> repeat_mask_a = build_tandem_repeat_mask_(seq_a, collapser_params_.repeat_mask_min_len, collapser_params_.repeat_mask_max_period, collapser_params_.repeat_mask_max_mismatch);
    const std::vector<uint64_t> repeat_mask_b = build_tandem_repeat_mask_(seq_b, collapser_params_.repeat_mask_min_len, collapser_params_.repeat_mask_max_period, collapser_params_.repeat_mask_max_mismatch);

    std::vector<BubbleAlignment> outs;
    for (auto& aln : big) {
        if (aln.ops.size() > 1) mask_repetitive_match_ops_(aln.ops, repeat_mask_a, repeat_mask_b, aln.beg_a, aln.beg_b, collapser_params_.repeat_mask_min_len, collapser_params_.repeat_mask_max_period);

        auto v = split(piecesA, piecesB, aln);
        outs.insert(outs.end(), std::make_move_iterator(v.begin()), std::make_move_iterator(v.end()));
    }

    // Filter out self-alignments
    outs.erase(
        std::remove_if(
            outs.begin(), outs.end(),
            [](const BubbleAlignment& aln) {
                return aln.v_a.node() == aln.v_b.node();
            }
        ),
        outs.end()
    );

    if (DEBUG_ENABLED) {
        for (auto& out : outs) {
            uint32_t da_beg = out.beg_a;
            uint32_t da_end = out.end_a;
            uint32_t db_beg = out.beg_b;
            uint32_t db_end = out.end_b;

            if (out.v_a.is_reverse()) { std::swap(da_beg, da_end); }
            if (out.v_b.is_reverse()) { std::swap(db_beg, db_end); }

            debug_stream() << "        - " << out.name_a << " vs " << out.name_b << " | " << da_beg << "-" << da_end << " vs " << db_beg << "-" << db_end << " | " << CIGAR::pack(out.ops) << "\n";
        }
    }

    return outs;
}

std::vector<GfaCollapser::BubbleAlignment> GfaCollapser::align_paths_(
    const std::vector<std::vector<Vertex>>& paths,
    const std::vector<uint32_t>& clusters,
    GfaBubble::Type path_type,
    const bool skip_same_start,
    path_pair_split::ComparedIndex& compared,
    uint32_t idx
) {
    // ------------------------------------------------ Helper functions ------------------------------------------------
    auto name_of = [this](Vertex v) {
        return node_name(v.node());
    };
    auto len_of = [this](Vertex v) {
        return node_length(v.node());
    };
    auto rev_of = [](Vertex v) {
        return v.is_reverse();
    };
    auto overlap_of = [this](Vertex v, Vertex w) {
        return get_arc_ow(v, w);
    };

    auto path_len = [&](const std::vector<Vertex>& p) -> uint64_t {
        uint64_t L = 0;
        for (size_t i = 0; i < p.size(); ++i) {
            uint32_t x = len_of(p[i]);
            if (i > 0) {
                const uint32_t ow = overlap_of(p[i - 1], p[i]);
                x -= std::min(x, ow);
            }
            L += x;
        }
        return L;
    };

    auto pick_longest = [&](const std::vector<size_t>& xs, const std::vector<uint64_t>& lens) -> size_t {
        size_t best = xs.front();
        for (size_t x : xs) {
            if (lens[x] > lens[best]) best = x;
        }
        return best;
    };

    // ------------------------------------------------ Structure ------------------------------------------------
    struct ComparedSpan {
        Vertex   v_a;
        Vertex   v_b;
        uint32_t beg_a = UINT32_MAX;
        uint32_t end_a = 0;
        uint32_t beg_b = UINT32_MAX;
        uint32_t end_b = 0;
    };

    // ------------------------------------------------ Initialization ------------------------------------------------
    std::vector<BubbleAlignment> outs;

    if (paths.size() < 2) return outs;

    std::vector<uint64_t> path_lens(paths.size(), 0);
    std::vector<size_t> candidates;
    candidates.reserve(paths.size());

    for (size_t i = 0; i < paths.size(); ++i) {
        if (paths[i].empty()) continue;

        const std::vector<Vertex> comparable = GfaBubble::GfaBubbleFinder::trim_path_cluster_anchors(paths[i], path_type);
        if (comparable.empty()) continue;

        const bool all_complex = std::all_of(
            comparable.begin(), comparable.end(),
            [this](Vertex v) { return node_is_complex(v.node()); }
        );
        if (all_complex) continue;

        path_lens[i] = path_len(comparable);
        candidates.push_back(i);
    }

    if (candidates.size() < 2) return outs;

    // ------------------------------------------------ Alignment ------------------------------------------------
    auto align_pair = [&](size_t ai, size_t bi) -> bool {
        const auto& pathA = paths[ai];
        const auto& pathB = paths[bi];

        if (pathA.empty() || pathB.empty()) return false;
        if (skip_same_start && pathA[0] == pathB[0]) return false;

        std::vector<path_pair_split::SplitTask<Vertex>> tasks;

        tasks = path_pair_split::split_path_pair(
            pathA, pathB,
            name_of, len_of, rev_of, overlap_of,
            &compared
        );

        if (DEBUG_ENABLED) {
            const std::string path_a_name = path_pair_split::join_path_names(pathA, name_of);
            const std::string path_b_name = path_pair_split::join_path_names(pathB, name_of);
            debug_stream() << "Tasks=" << tasks.size() << "\n";
            debug_stream() << "  - ref: " << path_a_name << "\n";
            debug_stream() << "  - qry: " << path_b_name << "\n";

            for (size_t ti = 0; ti < tasks.size(); ++ti) {
                const auto& t = tasks[ti];

                const std::string sub_a = path_pair_split::join_span_names(pathA, t.a_span, name_of, len_of, rev_of, overlap_of);
                const std::string sub_b = path_pair_split::join_span_names(pathB, t.b_span, name_of, len_of, rev_of, overlap_of);

                debug_stream() << "    - task[" << ti << "] " << path_pair_split::task_type_name(t) << " | " << sub_a << " vs " << sub_b << "\n";
            }
        }

        std::unordered_map<uint64_t, ComparedSpan> compared_spans;
        compared_spans.reserve(tasks.size() * 4 + 8);

        bool produced = false;

        for (const auto& t : tasks) {
            if (t.type == path_pair_split::SplitTask<Vertex>::Type::ComparedAnchor) {
                continue;
            }

            auto alns = align_subpaths_(pathA, pathB, t.a_span, t.b_span);
            if (alns.empty()) continue;

            for (auto& aln : alns) {
                if (!CIGAR::has_match(aln.ops)) continue;

                const uint64_t key = arc_key(aln.v_a, aln.v_b);
                auto& s = compared_spans[key];

                if (s.beg_a == UINT32_MAX) {
                    s.v_a = aln.v_a;
                    s.v_b = aln.v_b;
                }

                s.beg_a = std::min(s.beg_a, aln.beg_a);
                s.end_a = std::max(s.end_a, aln.end_a);
                s.beg_b = std::min(s.beg_b, aln.beg_b);
                s.end_b = std::max(s.end_b, aln.end_b);

                aln.idx = idx;
                outs.emplace_back(std::move(aln));
                produced = true;
            }
        }

        if (!compared_spans.empty()) {
            for (const auto& kv : compared_spans) {
                const ComparedSpan& s = kv.second;
                if (s.beg_a >= s.end_a || s.beg_b >= s.end_b) continue;

                const std::string& name_a = node_name(s.v_a.node());
                const std::string& name_b = node_name(s.v_b.node());
                if (name_a == name_b) continue;

                compared.add(name_a, s.beg_a, s.end_a, name_b, s.beg_b, s.end_b);
            }
        }

        return produced;
    };

    bool all_paths_short = true;
    for (size_t i : candidates) {
        if (path_lens[i] >= collapser_params_.all_pair_len) {
            all_paths_short = false;
            break;
        }
    }

    // If all paths are short, perform all-vs-all alignment without clustering
    if (all_paths_short) {
        for (size_t a = 0; a + 1 < candidates.size(); ++a) {
            for (size_t b = a + 1; b < candidates.size(); ++b) {
                align_pair(candidates[a], candidates[b]);
            }
        }

        return outs;
    }

    std::unordered_map<uint32_t, std::vector<size_t>> cluster_members;
    std::vector<uint32_t> cluster_order;
    cluster_members.reserve(candidates.size());
    cluster_order.reserve(candidates.size());

    for (size_t i : candidates) {
        const uint32_t cluster = i < clusters.size() ? clusters[i] : static_cast<uint32_t>(i);
        std::pair<std::unordered_map<uint32_t, std::vector<size_t>>::iterator, bool> inserted = cluster_members.emplace(cluster, std::vector<size_t>{});

        if (inserted.second) {
            cluster_order.push_back(cluster);
        }

        inserted.first->second.push_back(i);
    }

    std::vector<size_t> cluster_refs;
    cluster_refs.reserve(cluster_order.size());

    std::vector<size_t> failed;
    failed.reserve(candidates.size());

    // Align all paths in each cluster to the longest path in the cluster
    for (uint32_t cluster : cluster_order) {
        const std::vector<size_t>& members = cluster_members.at(cluster);
        const size_t ref = pick_longest(members, path_lens);
        cluster_refs.push_back(ref);

        for (size_t member : members) {
            if (member != ref && !align_pair(ref, member)) {
                failed.push_back(member);
            }
        }
    }

    // Compare the longest path from each cluster.
    for (size_t a = 0; a + 1 < cluster_refs.size(); ++a) {
        for (size_t b = a + 1; b < cluster_refs.size(); ++b) {
            align_pair(cluster_refs[a], cluster_refs[b]);
        }
    }

    // Retry only failed paths, removing one reference after each round.
    while (failed.size() > 1) {
        const size_t ref = pick_longest(failed, path_lens);
        std::vector<size_t> next_failed;
        next_failed.reserve(failed.size() - 1);

        for (size_t member : failed) {
            if (member != ref && !align_pair(ref, member)) {
                next_failed.push_back(member);
            }
        }

        failed.swap(next_failed);
    }

    return outs;
}

std::vector<GfaCollapser::AlignmentCandidate_> GfaCollapser::build_alignment_candidates_(
    const std::vector<GfaBubble::Bubble>& bubbles,
    const std::vector<GfaBubble::HomologousPath>& homologous_paths
) const {
    std::vector<AlignmentCandidate_> candidates;
    candidates.reserve(bubbles.size() + homologous_paths.size());

    uint32_t idx = 0;
    for (size_t source = 0; source < bubbles.size(); ++source) {
        const auto& paths = bubbles[source].get_paths();
        if (paths.size() < 2) continue;

        AlignmentCandidate_ candidate;
        candidate.source_index = source;
        candidate.type = GfaBubble::Type::Normal;
        candidate.idx = idx++;

        std::unordered_set<NodeId> segments;
        for (const auto& path : paths) {
            for (size_t pos = 0; pos < path.size(); ++pos) {
                const NodeId sid = path[pos].node();
                if (sid >= nodes_.size() || nodes_[sid].deleted) continue;
                if (segments.insert(sid).second) candidate.priority += nodes_[sid].length;

                // Shared source/sink boundaries must not join adjacent bubbles.
                if (pos == 0 || pos + 1 == path.size()) continue;
                candidate.conflict_nodes.push_back(sid);
            }
        }
        std::sort(candidate.conflict_nodes.begin(), candidate.conflict_nodes.end());
        candidate.conflict_nodes.erase(
            std::unique(candidate.conflict_nodes.begin(), candidate.conflict_nodes.end()),
            candidate.conflict_nodes.end()
        );
        candidates.push_back(std::move(candidate));
    }

    for (size_t source = 0; source < homologous_paths.size(); ++source) {
        const auto& paths = homologous_paths[source].get_paths();
        if (paths.size() < 2) continue;

        AlignmentCandidate_ candidate;
        candidate.homologous = true;
        candidate.source_index = source;
        candidate.type = homologous_paths[source].type;
        candidate.skip_same_start = candidate.type == GfaBubble::Type::DiffSource;
        candidate.idx = idx++;

        std::unordered_set<NodeId> segments;
        for (const auto& path : paths) {
            for (size_t pos = 0; pos < path.size(); ++pos) {
                const NodeId sid = path[pos].node();
                if (sid >= nodes_.size() || nodes_[sid].deleted) continue;
                if (segments.insert(sid).second) candidate.priority += nodes_[sid].length;

                // SameSource paths share the first node. DiffSource paths have
                // no shared boundary, so all their nodes define conflicts.
                if (candidate.type == GfaBubble::Type::SameSource && pos == 0) continue;
                candidate.conflict_nodes.push_back(sid);
            }
        }
        std::sort(candidate.conflict_nodes.begin(), candidate.conflict_nodes.end());
        candidate.conflict_nodes.erase(
            std::unique(candidate.conflict_nodes.begin(), candidate.conflict_nodes.end()),
            candidate.conflict_nodes.end()
        );
        candidates.push_back(std::move(candidate));
    }

    return candidates;
}

std::vector<std::vector<size_t>> GfaCollapser::group_alignment_candidates_(
    const std::vector<AlignmentCandidate_>& candidates
) const {
    std::vector<size_t> parent(candidates.size());
    std::vector<uint8_t> rank(candidates.size(), 0);
    std::iota(parent.begin(), parent.end(), 0);

    auto root = [&parent](size_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    auto join = [&parent, &rank, &root](size_t a, size_t b) {
        a = root(a);
        b = root(b);
        if (a == b) return;
        if (rank[a] < rank[b]) std::swap(a, b);
        parent[b] = a;
        if (rank[a] == rank[b]) ++rank[a];
    };

    // Candidates conflict only when they use the same non-boundary segment.
    std::vector<uint32_t> owner(nodes_.size(), UINT32_MAX);
    for (size_t candidate = 0; candidate < candidates.size(); ++candidate) {
        for (NodeId sid : candidates[candidate].conflict_nodes) {
            if (sid >= owner.size()) continue;
            if (owner[sid] == UINT32_MAX) {
                owner[sid] = static_cast<uint32_t>(candidate);
            } else {
                join(candidate, owner[sid]);
            }
        }
    }

    std::unordered_map<size_t, size_t> group_index;
    std::vector<std::vector<size_t>> groups;
    for (size_t candidate = 0; candidate < candidates.size(); ++candidate) {
        const size_t r = root(candidate);
        auto inserted = group_index.emplace(r, groups.size());
        if (inserted.second) groups.emplace_back();
        groups[inserted.first->second].push_back(candidate);
    }

    for (auto& group : groups) {
        std::sort(group.begin(), group.end(), [&candidates](size_t a, size_t b) {
            if (candidates[a].priority != candidates[b].priority) {
                return candidates[a].priority > candidates[b].priority;
            }
            if (candidates[a].homologous != candidates[b].homologous) {
                return !candidates[a].homologous;
            }
            return candidates[a].idx < candidates[b].idx;
        });
    }
    std::sort(groups.begin(), groups.end(), [&candidates](const auto& a, const auto& b) {
        uint32_t ai = UINT32_MAX;
        uint32_t bi = UINT32_MAX;
        for (size_t x : a) ai = std::min(ai, candidates[x].idx);
        for (size_t x : b) bi = std::min(bi, candidates[x].idx);
        return ai < bi;
    });

    return groups;
}

std::vector<GfaCollapser::BubbleAlignment> GfaCollapser::align_candidate_group_(
    const std::vector<size_t>& group,
    const std::vector<AlignmentCandidate_>& candidates,
    const std::vector<GfaBubble::Bubble>& bubbles,
    const std::vector<GfaBubble::HomologousPath>& homologous_paths
) {
    path_pair_split::ComparedIndex compared;
    std::vector<BubbleAlignment> result;

    for (size_t candidate_id : group) {
        const AlignmentCandidate_& candidate = candidates[candidate_id];
        std::vector<BubbleAlignment> alignments;

        if (candidate.homologous) {
            const auto& source = homologous_paths[candidate.source_index];
            alignments = align_paths_(
                source.get_paths(), source.get_path_clusters(), candidate.type,
                candidate.skip_same_start, compared, candidate.idx
            );
        } else {
            const auto& source = bubbles[candidate.source_index];
            alignments = align_paths_(
                source.get_paths(), source.get_path_clusters(), candidate.type,
                false, compared, candidate.idx
            );
        }

        result.insert(
            result.end(),
            std::make_move_iterator(alignments.begin()),
            std::make_move_iterator(alignments.end())
        );
    }
    return result;
}

void GfaCollapser::reset_collapse_cuts_() {
    initialize_cuts_();

    for (const GfaArc& arc : arcs_) {
        if (arc.deleted || arc.complement) continue;

        const NodeId v_sid = arc.source.node();
        const NodeId w_sid = arc.target.node();
        if (v_sid >= nodes_.size() || w_sid >= nodes_.size()) continue;

        const uint32_t v_len = nodes_[v_sid].length;
        const uint32_t w_len = nodes_[w_sid].length;
        const uint32_t ov = arc.ov == INT32_MAX ? 0 : static_cast<uint32_t>(std::clamp<int64_t>(arc.ov, 0, v_len));
        const uint32_t ow = arc.ow == INT32_MAX ? 0 : static_cast<uint32_t>(std::clamp<int64_t>(arc.ow, 0, w_len));
        if (std::min(ov, ow) == 0) continue;

        if (arc.source.is_reverse()) {
            cuts_[v_sid].v.push_back(0);
            cuts_[v_sid].v.push_back(ov);
        } else {
            cuts_[v_sid].v.push_back(v_len - ov);
            cuts_[v_sid].v.push_back(v_len);
        }

        if (arc.target.is_reverse()) {
            cuts_[w_sid].v.push_back(w_len - ow);
            cuts_[w_sid].v.push_back(w_len);
        } else {
            cuts_[w_sid].v.push_back(0);
            cuts_[w_sid].v.push_back(ow);
        }
    }
}

// Align the bubbles and homologous path sets group by group, the longest groups first, kept in group order
void GfaCollapser::homologous_align_(
    const std::vector<GfaBubble::Bubble>& bubbles,
    const std::vector<GfaBubble::HomologousPath>& homologous_paths
) {
    stage_stream() << "Aligning the paths of bubbles and homologous path sets ...\n";

    const std::vector<AlignmentCandidate_> candidates = build_alignment_candidates_(bubbles, homologous_paths);
    const std::vector<std::vector<size_t>> groups = group_alignment_candidates_(candidates);

    log_stream() << "  - Bubbles and homologous path sets to align: " << candidates.size() << "\n";
    log_stream() << "  - Groups of these that share nodes: " << groups.size() << "\n";

    std::vector<uint64_t> group_bp(groups.size(), 0);
    for (size_t g = 0; g < groups.size(); ++g) {
        for (size_t candidate : groups[g]) group_bp[g] += candidates[candidate].priority;
    }
    std::vector<size_t> order(groups.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return group_bp[a] != group_bp[b] ? group_bp[a] > group_bp[b] : a < b; });

    ThreadPool pool(alignment_options_.align.threads);
    ProgressTracker progress(candidates.size());
    std::vector<std::vector<BubbleAlignment>> group_alignments(groups.size());
    pool.parallel_for(order.size(), [this, &order, &groups, &candidates, &bubbles, &homologous_paths, &progress, &group_alignments](size_t k) {
        const size_t group_id = order[k];
        group_alignments[group_id] = align_candidate_group_(
            groups[group_id], candidates, bubbles, homologous_paths
        );
        progress.add(groups[group_id].size());
    });

    for (std::vector<BubbleAlignment>& alignments : group_alignments) {
        for (BubbleAlignment& alignment : alignments) {
            const NodeId sid_a = alignment.v_a.node();
            const NodeId sid_b = alignment.v_b.node();
            if (node_is_complex(sid_a) || node_is_complex(sid_b) || alignment.ops.empty()) continue;
            bubble_aligns_.emplace_back(std::move(alignment));
        }
    }
    progress.finish();
    pool.stop();

    log_stream() << "  - Alignments (including those of link overlaps): " << bubble_aligns_.size() << "\n";
}

void GfaCollapser::collapse_homologous_seq(
    const std::vector<GfaBubble::Bubble>& bubbles,
    const std::vector<GfaBubble::HomologousPath>& homologous_paths, 
    const std::string& prefix
) {
    stage_stream() << "Collapsing bubbles, homologous paths and link overlaps ...\n";

    bubble_aligns_.clear();
    cuts_.clear();
    rulemap_.clear();

    prune_overlaps_();
    initialize_cuts_();
    overlaps_align_();
    const size_t homologous_align_begin = bubble_aligns_.size();
    homologous_align_(bubbles, homologous_paths);
    dedup_aligns_(homologous_align_begin);

    stage_stream() << "Planning how aligned sequence is merged ...\n";
    reset_collapse_cuts_();
    const auto align_groups = build_align_groups_();
    build_propagate_prune_cuts_(align_groups);
    if (DEBUG_ENABLED) print_cuts_(cuts_);
    build_rulemap_(align_groups);

    SegReplace::Expander ex = build_SegReplace_();
    GfaPathCycleGuard(*this).filter_rules(paths_, ex);
    ex.save_map(prefix + ".collapse.map.gz", threads_);
    expand_and_rewire_edges_(ex);
    rewrite_paths_(ex);
    remove_unused_nodes_();
    merge_linear_chains();
}


/* ================================================================================================================
 *                                         PATH CYCLE GUARD START
 * ================================================================================================================ */
GfaPathCycleGuard::GfaPathCycleGuard(GfaCollapser& graph)
    : graph_(graph) {}

// Undoes the merges that would make a path walk a node twice, round by round until none does
void GfaPathCycleGuard::filter_rules(const std::vector<GfaPath>& source_paths, SegReplace::Expander& expander) const {
    stage_stream() << "Checking paths for loops caused by merges ...\n";
    std::vector<const GfaPath*> paths;
    paths.reserve(source_paths.size());
    for (const GfaPath& path : source_paths) {
        if (!path.vertices.empty()) paths.push_back(&path);
    }
    size_t undone = 0;
    for (auto bad = find_bad_rules_(paths, expander); !bad.empty(); bad = find_bad_rules_(paths, expander)) {
        for (SegReplace::Seg rule : bad) expander.remove_from_index_by_key(rule);
        undone += bad.size();
    }
    log_stream() << "  - Merges undone: " << undone << "\n";
}

std::unordered_set<SegReplace::Seg, SegReplace::U128Hash, SegReplace::U128Eq> GfaPathCycleGuard::find_bad_rules_(
    const std::vector<const GfaPath*>& paths,
    const SegReplace::Expander& expander
) const {
    ThreadPool pool(graph_.alignment_options_.align.threads);
    const std::vector<GfaDeoverlapper::Cuts>& cuts = graph_.cuts_;
    std::vector<uint32_t> first(cuts.size() + 1, 0);
    for (size_t sid = 0; sid < cuts.size(); ++sid) first[sid + 1] = first[sid] + static_cast<uint32_t>(cuts[sid].v.size() - 1);

    // ------ Scan paths ------
    ProgressTracker progress(paths.size());
    std::vector<PathScan> scans(paths.size());
    std::vector<std::vector<uint32_t>> path_nodes(paths.size());
    std::vector<std::vector<SegReplace::Seg>> path_others(paths.size());
    pool.parallel_for(paths.size(), [&](size_t path_id) {
        scans[path_id] = scan_path_(*paths[path_id], expander);
        std::vector<uint32_t>& nodes = path_nodes[path_id];
        nodes.reserve(scans[path_id].steps.size());
        for (const ExpandedStep& step : scans[path_id].steps) {
            const uint64_t sid = SegReplace::Interval::seg_id(step.interval);
            const uint32_t beg = SegReplace::Interval::beg(step.interval);
            const std::vector<uint32_t>& v = cuts[sid].v;
            const auto it = std::lower_bound(v.begin(), v.end(), beg);
            if (it + 1 < v.end() && *it == beg && it[1] == SegReplace::Interval::end(step.interval)) {
                nodes.push_back(first[sid] + static_cast<uint32_t>(it - v.begin()));
            } else {
                nodes.push_back(UINT32_MAX);
                path_others[path_id].push_back(SegReplace::Interval::canonical(step.interval));
            }
        }
        progress.hit();
    });
    progress.finish();

    // ------ Number intervals that are not one cut piece ------
    std::vector<SegReplace::Seg> others;
    for (std::vector<SegReplace::Seg>& v : path_others) {
        others.insert(others.end(), v.begin(), v.end());
        std::vector<SegReplace::Seg>().swap(v);
    }
    std::sort(others.begin(), others.end());
    others.erase(std::unique(others.begin(), others.end()), others.end());

    // ------ Link intervals along paths ------
    // The strands of an interval are the nodes 2k and 2k + 1: a link is walked back on the other strand too
    std::vector<std::vector<uint64_t>> path_links(paths.size());
    pool.parallel_for(paths.size(), [&](size_t path_id) {
        const std::vector<ExpandedStep>& steps = scans[path_id].steps;
        std::vector<uint32_t>& nodes = path_nodes[path_id];
        for (size_t i = 0; i < nodes.size(); ++i) {
            if (nodes[i] == UINT32_MAX) nodes[i] = first.back() + static_cast<uint32_t>(std::lower_bound(others.begin(), others.end(), SegReplace::Interval::canonical(steps[i].interval)) - others.begin());
            nodes[i] = 2 * nodes[i] + SegReplace::Interval::is_reverse(steps[i].interval);
        }
        std::vector<uint64_t>& links = path_links[path_id];
        links.reserve(2 * nodes.size());
        for (size_t i = 1; i < nodes.size(); ++i) {
            if (nodes[i - 1] == nodes[i]) continue;
            links.push_back((uint64_t(nodes[i - 1]) << 32) | nodes[i]);
            links.push_back((uint64_t(nodes[i] ^ 1u) << 32) | (nodes[i - 1] ^ 1u));
        }
    });
    size_t link_count = 0;
    for (const std::vector<uint64_t>& v : path_links) link_count += v.size();
    std::vector<uint64_t> edges;
    edges.reserve(link_count);
    for (std::vector<uint64_t>& v : path_links) {
        edges.insert(edges.end(), v.begin(), v.end());
        std::vector<uint64_t>().swap(v);
    }

    // ------ Collect merges on loops ------
    const CycleIndex cycles = find_cycles_(2 * (first.back() + static_cast<uint32_t>(others.size())), edges);
    pool.parallel_for(paths.size(), [&](size_t path_id) {
        PathScan& scan = scans[path_id];
        for (size_t i = 0; i < scan.steps.size(); ++i) {
            if (scan.steps[i].replaced && cycles.cyclic[cycles.component[path_nodes[path_id][i]]]) scan.bad_rules.push_back(scan.steps[i].owner);
        }
    });
    pool.stop();

    std::unordered_set<SegReplace::Seg, SegReplace::U128Hash, SegReplace::U128Eq> bad;
    for (const PathScan& scan : scans) bad.insert(scan.bad_rules.begin(), scan.bad_rules.end());
    return bad;
}

GfaPathCycleGuard::PathScan GfaPathCycleGuard::scan_path_(
    const GfaPath& path,
    const SegReplace::Expander& expander
) const {
    struct LastInterval {
        SegReplace::Seg owner{0};
        uint32_t beg{0};
        uint32_t end{0};
        size_t step{0};
        bool reverse{false};
        bool replaced{false};
    };

    std::unordered_map<uint64_t, LastInterval> last;
    PathScan result;
    std::vector<std::pair<size_t, size_t>> bad_ranges;

    for (Vertex vertex : path.vertices) {
        const NodeId sid = vertex.node();
        if (sid >= graph_.nodes_.size() || graph_.nodes_[sid].deleted) continue;

        const std::vector<uint32_t>* boundaries = nullptr;
        std::vector<uint32_t> fallback;
        if (sid < graph_.cuts_.size() && graph_.cuts_[sid].v.size() >= 2) {
            boundaries = &graph_.cuts_[sid].v;
        } else {
            fallback = {0, graph_.nodes_[sid].length};
            boundaries = &fallback;
        }

        for (size_t step = 0; step + 1 < boundaries->size(); ++step) {
            const size_t i = vertex.is_reverse() ? boundaries->size() - step - 2 : step;
            const SegReplace::Seg owner = SegReplace::Interval::pack(
                sid, (*boundaries)[i], (*boundaries)[i + 1], vertex.is_reverse()
            );
            const SegReplace::Expansion expansion = expander.query(owner);
            const bool replaced = expansion.size() != 1 || expansion.front() != owner;

            for (SegReplace::Seg interval : expansion) {
                const size_t current_step = result.steps.size();
                result.steps.push_back({interval, owner, replaced});
                const uint64_t target = SegReplace::Interval::seg_id(interval);
                const uint32_t beg = SegReplace::Interval::beg(interval);
                const uint32_t end = SegReplace::Interval::end(interval);
                const bool reverse = SegReplace::Interval::is_reverse(interval);
                auto found = last.find(target);
                if (found == last.end()) {
                    last.emplace(target, LastInterval{owner, beg, end, current_step, reverse, replaced});
                    continue;
                }

                const LastInterval& previous = found->second;
                const bool conflict = reverse != previous.reverse || (!reverse && beg < previous.end) || (reverse && end > previous.beg);
                if (!conflict) {
                    found->second = {owner, beg, end, current_step, reverse, replaced};
                    continue;
                }

                if (previous.replaced || replaced) {
                    bad_ranges.emplace_back(previous.step, current_step);
                }
                if (!previous.replaced || replaced) continue;
                found->second = {owner, beg, end, current_step, reverse, false};
            }
        }
    }

    std::sort(bad_ranges.begin(), bad_ranges.end());
    size_t range = 0;
    while (range < bad_ranges.size()) {
        size_t begin = bad_ranges[range].first;
        size_t end = bad_ranges[range].second;
        while (++range < bad_ranges.size() && bad_ranges[range].first <= end + 1) {
            end = std::max(end, bad_ranges[range].second);
        }
        for (size_t i = begin; i <= end; ++i) {
            if (result.steps[i].replaced) result.bad_rules.push_back(result.steps[i].owner);
        }
    }

    std::sort(result.bad_rules.begin(), result.bad_rules.end());
    result.bad_rules.erase(
        std::unique(result.bad_rules.begin(), result.bad_rules.end()),
        result.bad_rules.end()
    );
    return result;
}

GfaPathCycleGuard::CycleIndex GfaPathCycleGuard::find_cycles_(
    uint32_t node_count,
    const std::vector<uint64_t>& edges
) {
    CycleIndex result;
    result.component.assign(node_count, UINT32_MAX);
    if (node_count == 0) return result;

    std::vector<uint64_t> out_offset(node_count + 1, 0);
    std::vector<uint64_t> in_offset(node_count + 1, 0);
    for (uint64_t edge : edges) {
        ++out_offset[static_cast<uint32_t>(edge >> 32) + 1];
        ++in_offset[static_cast<uint32_t>(edge) + 1];
    }
    for (uint32_t i = 1; i <= node_count; ++i) {
        out_offset[i] += out_offset[i - 1];
        in_offset[i] += in_offset[i - 1];
    }

    std::vector<uint32_t> out(edges.size());
    std::vector<uint32_t> in(edges.size());
    std::vector<uint64_t> out_next = out_offset;
    std::vector<uint64_t> in_next = in_offset;
    for (uint64_t edge : edges) {
        const uint32_t from = static_cast<uint32_t>(edge >> 32);
        const uint32_t to = static_cast<uint32_t>(edge);
        out[out_next[from]++] = to;
        in[in_next[to]++] = from;
    }

    struct Frame {
        uint32_t node;
        uint64_t next;
    };
    std::vector<uint8_t> seen(node_count, 0);
    std::vector<uint32_t> order;
    std::vector<Frame> dfs;
    order.reserve(node_count);
    dfs.reserve(256);
    for (uint32_t start = 0; start < node_count; ++start) {
        if (seen[start]) continue;
        seen[start] = 1;
        dfs.push_back({start, out_offset[start]});
        while (!dfs.empty()) {
            Frame& frame = dfs.back();
            if (frame.next < out_offset[frame.node + 1]) {
                const uint32_t next = out[frame.next++];
                if (!seen[next]) {
                    seen[next] = 1;
                    dfs.push_back({next, out_offset[next]});
                }
                continue;
            }
            order.push_back(frame.node);
            dfs.pop_back();
        }
    }

    std::vector<uint32_t> stack;
    std::vector<uint32_t> component_size;
    stack.reserve(256);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const uint32_t start = *it;
        if (result.component[start] != UINT32_MAX) continue;

        const uint32_t component = static_cast<uint32_t>(component_size.size());
        uint32_t size = 0;
        result.component[start] = component;
        stack.push_back(start);
        while (!stack.empty()) {
            const uint32_t node = stack.back();
            stack.pop_back();
            ++size;
            for (uint64_t i = in_offset[node]; i < in_offset[node + 1]; ++i) {
                const uint32_t next = in[i];
                if (result.component[next] == UINT32_MAX) {
                    result.component[next] = component;
                    stack.push_back(next);
                }
            }
        }
        component_size.push_back(size);
    }

    result.cyclic.resize(component_size.size(), 0);
    for (uint32_t i = 0; i < component_size.size(); ++i) {
        result.cyclic[i] = component_size[i] > 1;
    }
    for (uint64_t edge : edges) {
        const uint32_t from = static_cast<uint32_t>(edge >> 32);
        const uint32_t to = static_cast<uint32_t>(edge);
        if (from == to) result.cyclic[result.component[from]] = 1;
    }
    return result;
}
/* ================================================================================================================
 *                                          PATH CYCLE GUARD END
 * ================================================================================================================ */
