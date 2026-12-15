#pragma once

#include <string>
#include <string_view>
#include <vector>
#include <unordered_map>
#include <sstream>
#include <algorithm>
#include <cstdint>
#include <cstdlib>

#include "gfa_name.hpp"
#include "gfa_parser_types.hpp"
#include "logger.hpp"

namespace gfa_name_check {

inline std::string normalize_name(std::string name) {
    for (char& c : name) {
        if (c == ':' || c == ';' || c == ',' || c == '-' || c == '+') c = '_';
    }
    return name;
}

inline bool is_gfa_space(char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }

struct SFields { std::string_view name, seq, tags; };

inline std::string_view read_s_field(std::string_view line, size_t& pos, size_t limit = std::string_view::npos) {
    int tabs = 0;
    while (pos < line.size() && is_gfa_space(line[pos])) tabs += line[pos++] == '\t';
    const size_t begin = pos;
    while (tabs < 2 && pos < line.size() && pos - begin < limit && !is_gfa_space(line[pos])) ++pos;
    return line.substr(begin, pos - begin);
}

inline std::string_view read_s_name(std::string_view line) {
    size_t pos = 1;
    return read_s_field(line, pos);
}

inline SFields read_s_fields(std::string_view line) {
    size_t pos = 1;
    const std::string_view name = read_s_field(line, pos), seq = read_s_field(line, pos);
    return {name, seq, line.substr(pos)};
}

struct RenameStats {
    uint32_t invalid_reserved_total = 0;
    uint32_t trailing_sign_total    = 0;
    uint32_t duplicate_total        = 0;
    uint32_t namespace_total        = 0;

    std::vector<std::pair<std::string, std::string>> invalid_reserved_examples;
    std::vector<std::pair<std::string, std::string>> trailing_sign_examples;
    std::vector<std::pair<std::string, std::string>> duplicate_examples;
    std::vector<std::pair<std::string, std::string>> namespace_examples;
};

class FileRenamePlan {
public:
    // first_node: the id the file's first registered name gets; each registration takes the next id
    explicit FileRenamePlan(std::size_t max_log_examples = 5, std::string name_prefix = {}, NodeId first_node = NodeId(0))
        : max_log_examples_(max_log_examples),
          name_prefix_(normalize_name(std::move(name_prefix))),
          first_node_(first_node) {}

    std::string register_node_name(
        const std::string& raw_name,
        const NodeNameMap& global_used_names,
        const std::string& filename = ""
    ) {
        std::string base = raw_name;

        if (!base.empty() && (base.back() == '+' || base.back() == '-')) {
            std::string before = base;
            base.back() = '_';
            ++stats_.trailing_sign_total;
            push_example_(stats_.trailing_sign_examples, before, base);
        }

        if (contains_reserved_chars_(base) && !is_valid_coord_name_(base)) {
            std::string before = base;
            base = normalize_name(std::move(base));
            ++stats_.invalid_reserved_total;
            push_example_(stats_.invalid_reserved_examples, before, base);
        }

        if (!name_prefix_.empty()) {
            const std::string before = base;
            base = prepend_root_prefix_(base, name_prefix_);
            ++stats_.namespace_total;
            push_example_(stats_.namespace_examples, before, base);
        }

        // A raw name seen before in this file was renamed then, or kept as the name of a node from this file
        const auto used = global_used_names.find(base);
        const bool own = used != global_used_names.end() && used->second >= first_node_;
        const auto in_file = [&] { return filename.empty() ? std::string() : " in file '" + filename + "'"; };
        if (raw_to_norm_.contains(raw_name) || (own && base == raw_name && !renamed_[used->second - first_node_])) exit_error("Duplicate node name '" + raw_name + "'" + in_file(), Exit::input);
        if (own) {
            const auto other = std::find_if(raw_to_norm_.begin(), raw_to_norm_.end(), [&](const auto& item) { return item.second == base; });
            exit_error("Node names '" + (other == raw_to_norm_.end() ? base : other->first) + "' and '" + raw_name + "'" + in_file() + " both become '" + base + "'; rename one of them", Exit::input);
        }

        std::string final_name = base;
        if (used != global_used_names.end()) {
            final_name = make_unique_name_(base, global_used_names);
            ++stats_.duplicate_total;
            push_example_(stats_.duplicate_examples, raw_name, final_name);
        }

        renamed_.push_back(final_name != raw_name);
        if (final_name != raw_name) raw_to_norm_.emplace(raw_name, final_name);
        return final_name;
    }

    // Whether any node name changed, i.e. whether lines need rewrite_gfa_line
    bool renames_nodes() const {
        return stats_.invalid_reserved_total || stats_.trailing_sign_total || stats_.duplicate_total || stats_.namespace_total;
    }

    std::string rewrite_gfa_line(const std::string& line) const {
        if (line.empty()) return line;

        const char type = line[0];
        if (type == 'S') {
            const std::string_view name = read_s_name(line);
            const size_t begin = name.data() - line.data();
            return line.substr(0, begin) + remap_node_name_(std::string(name)) + line.substr(begin + name.size());
        }
        std::stringstream ss(line);

        if (type == 'L') {
            char c, v_ori, w_ori;
            std::string v_name, w_name, ovlp, rest;
            ss >> c >> v_name >> v_ori >> w_name >> w_ori >> ovlp;
            std::getline(ss, rest);

            v_name = remap_node_name_(v_name);
            w_name = remap_node_name_(w_name);

            std::ostringstream out;
            out << c << '\t' << v_name << '\t' << v_ori
                << '\t' << w_name << '\t' << w_ori
                << '\t' << ovlp << rest;
            return out.str();
        }

        if (type == 'P') {
            char c;
            std::string pname, steps, cigar, rest;
            ss >> c >> pname >> steps >> cigar;
            std::getline(ss, rest);

            std::ostringstream out;
            out << c << '\t' << pname << '\t' << remap_p_steps_(steps) << '\t' << cigar << rest;
            return out.str();
        }

        if (type == 'A') {
            char c, strand;
            std::string unitig, rname, rest;
            uint32_t pos = 0, rstart = 0, rend = 0;
            ss >> c >> unitig >> pos >> strand >> rname >> rstart >> rend;
            std::getline(ss, rest);

            unitig = remap_node_name_(unitig);

            std::ostringstream out;
            out << c << '\t' << unitig << '\t' << pos << '\t' << strand
                << '\t' << rname << '\t' << rstart << '\t' << rend << rest;
            return out.str();
        }

        return line;
    }

    void print_log(const std::string& filename) const {
        if (!renames_nodes()) return;

        stage_stream() << "Renaming nodes ...\n";
        print_one_log_("Changed ':', ';', ',', '-' and '+' to '_' in node names", stats_.invalid_reserved_total, stats_.invalid_reserved_examples);
        print_one_log_("Changed a trailing '+' or '-' to '_' in node names", stats_.trailing_sign_total, stats_.trailing_sign_examples);
        print_one_log_("Added a number suffix to duplicate node names", stats_.duplicate_total, stats_.duplicate_examples);
        print_one_log_("Added the sample name in front of node names", stats_.namespace_total, stats_.namespace_examples);
    }

private:
    std::size_t max_log_examples_{5};
    std::string name_prefix_;
    std::unordered_map<std::string, std::string> raw_to_norm_;  // only the names that changed
    NodeId first_node_{0};
    std::vector<bool> renamed_;                                 // whether each registered name changed, from first_node_ on
    RenameStats stats_;

private:
    static bool contains_reserved_chars_(const std::string& s) {
        return s.find_first_of(":;,-+") != std::string::npos;
    }

    static bool is_valid_coord_name_(const std::string& name) {
        if (name.empty()) return false;
        if (name.back() == '+' || name.back() == '-') return false;
        if (name.find('+') != std::string::npos) return false;

        gfaName gname(';');
        auto pieces = gname.parse_composite_with_dir(name);
        if (pieces.empty()) return false;

        const std::size_t token_cnt = 1 + static_cast<std::size_t>(std::count(name.begin(), name.end(), ';'));
        if (pieces.size() != token_cnt) return false;

        for (const auto& p : pieces) {
            if (p.root.empty()) return false;
            if (p.hi <= p.lo) return false;
            if (p.root.find_first_of(":;-+") != std::string::npos) return false;
            if (!p.root.empty() && (p.root.back() == '+' || p.root.back() == '-')) return false;
        }

        return true;
    }

    static std::string prepend_root_prefix_(const std::string& name, const std::string& prefix) {
        if (name.find(':') == std::string::npos) return prefix + name;

        gfaName gname(';');
        const auto pieces = gname.parse_composite_with_dir(name);
        const std::size_t token_count = 1 + static_cast<std::size_t>(std::count(name.begin(), name.end(), ';'));
        if (pieces.size() != token_count) return prefix + name;

        std::ostringstream out;
        for (size_t i = 0; i < pieces.size(); ++i) {
            if (i) out << ';';
            const auto& piece = pieces[i];
            out << prefix << piece.root << ':';
            if (piece.rev) out << piece.hi << '-' << piece.lo;
            else out << piece.lo << '-' << piece.hi;
        }
        return out.str();
    }

    static bool is_name_used_(const std::string& s, const NodeNameMap& global_used_names) {
        return global_used_names.find(s) != global_used_names.end();
    }

    static std::string make_unique_name_(const std::string& base, const NodeNameMap& global_used_names) {
        if (!is_name_used_(base, global_used_names)) return base;

        for (uint32_t k = 1; ; ++k) {
            std::string cand = base + "_" + std::to_string(k);
            if (!is_name_used_(cand, global_used_names)) return cand;
        }
    }

    std::string remap_node_name_(const std::string& name) const {
        auto it = raw_to_norm_.find(name);
        return (it == raw_to_norm_.end()) ? name : it->second;
    }

    std::string remap_p_steps_(const std::string& steps) const {
        if (steps.empty()) return steps;

        //   >node1<node2>node3
        // or
        //   <u1tg034912l:27463-28103>u1tg034917l:256-5433>u1tg034917l:5433-5436
        if (steps.find('>') != std::string::npos || steps.find('<') != std::string::npos) {
            std::string out;
            out.reserve(steps.size() + 16);

            const std::size_t n = steps.size();
            std::size_t i = 0;

            while (i < n) {
                const char c = steps[i];

                if (c == '>' || c == '<') {
                    out.push_back(c);
                    ++i;

                    const std::size_t beg = i;
                    while (i < n && steps[i] != '>' && steps[i] != '<') ++i;

                    const std::string node_name = steps.substr(beg, i - beg);
                    out += remap_node_name_(node_name);
                } else {
                    // Preserve any unexpected characters verbatim.
                    out.push_back(c);
                    ++i;
                }
            }

            return out;
        }

        //   node1+,node2-,node3+
        if (steps.find(',') != std::string::npos) {
            std::stringstream in(steps);
            std::string tok;
            std::string out;
            bool first = true;

            while (std::getline(in, tok, ',')) {
                if (!first) out.push_back(',');
                first = false;

                if (tok.empty()) continue;

                std::size_t l = 0, r = tok.size();
                while (l < r && std::isspace(static_cast<unsigned char>(tok[l]))) ++l;
                while (r > l && std::isspace(static_cast<unsigned char>(tok[r - 1]))) --r;

                const std::string lead  = tok.substr(0, l);
                const std::string core  = tok.substr(l, r - l);
                const std::string trail = tok.substr(r);

                if (core.size() >= 2 && (core.back() == '+' || core.back() == '-')) {
                    const char ori = core.back();
                    const std::string node_name = core.substr(0, core.size() - 1);
                    out += lead;
                    out += remap_node_name_(node_name);
                    out.push_back(ori);
                    out += trail;
                } else {
                    out += lead;
                    out += remap_node_name_(core);
                    out += trail;
                }
            }

            return out;
        }

        //   node1+
        if (steps.size() >= 2 && (steps.back() == '+' || steps.back() == '-')) {
            std::string out = remap_node_name_(steps.substr(0, steps.size() - 1));
            out.push_back(steps.back());
            return out;
        }

        return remap_node_name_(steps);
    }


    void push_example_(
        std::vector<std::pair<std::string, std::string>>& dst,
        const std::string& before,
        const std::string& after
    ) {
        if (dst.size() < max_log_examples_) {
            dst.emplace_back(before, after);
        }
    }

    void print_one_log_(
        const char* title,
        uint32_t total,
        const std::vector<std::pair<std::string, std::string>>& ex
    ) const {
        if (total == 0) return;

        warning_stream() << "  ! " << title << ": " << total << "\n";
        for (const auto& kv : ex) {
            warning_stream() << "  !   " << kv.first << " -> " << kv.second << "\n";
        }
        if (total > ex.size()) {
            warning_stream() << "  !   ... (" << (total - ex.size()) << " more)\n";
        }
    }
};

} // namespace gfa_name_check
