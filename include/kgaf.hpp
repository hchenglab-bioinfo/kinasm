#pragma once

#include <cstdint>
#include <cstring>
#include <string>
#include <string_view>
#include <vector>
#include <utility>

#include "GZ_chunk_reader.hpp"

/*
* kgaf::Reader r("aln.gaf.gz");
* kgaf::Record rec;
* while (r.next(rec)) {
*     // use rec.qname, rec.path, rec.cg, ...
* }
*/

namespace kgaf {

// ---------------- Basic types ----------------
struct Tag {
    char k1='?', k2='?';     // e.g. 'c','g' for cg
    char type='?';           // SAM type code: A/i/f/Z/H/...
    std::string_view val;    // value (without the "AA:T:" prefix)
};

struct Record {
    // Core 12 columns (GAF v1)
    std::string_view qname;
    uint32_t qlen=0, qstart=0, qend=0;
    char strand='?';
    std::string_view path;
    uint32_t tlen=0, tstart=0, tend=0;
    uint32_t n_match=0, aln_len=0;
    int32_t  mapq=-1;

    // Tags
    std::string_view cg;        // cg:Z:... (if present)
    std::vector<Tag> tags;      // other tags
};

struct PathStep {
    bool rev=false;             // '<' = reverse, '>' = forward
    std::string_view name;      // step name/id
};

struct CigarOp {
    char op='?';                // M,=,X,I,D,N,S,...
    uint32_t len=0;
};

// ---------------- Helpers ----------------

// Split a line into columns by '\t', mutate buf by writing NULs.
inline bool parse_line(char* buf, size_t len, Record& out, std::vector<Tag>& tmp_tags) {
    std::vector<char*> cols;
    cols.reserve(24);
    char* p = buf;
    char* e = buf + len;
    for (char* s = p; s <= e; ++p) {
        if (p == e || *p == '\t') {
            *p = '\0';
            cols.push_back(s);
            s = p + 1;
        }
    }
    if (cols.size() < 12) return false;

    auto to_u32 = [](const char* s)->uint32_t { return (uint32_t)std::strtoul(s, nullptr, 10); };
    auto to_i32 = [](const char* s)->int32_t  { return (int32_t) std::strtol(s, nullptr, 10); };

    out = Record{};
    out.qname   = std::string_view(cols[0]);
    out.qlen    = to_u32(cols[1]);
    out.qstart  = to_u32(cols[2]);
    out.qend    = to_u32(cols[3]);
    out.strand  = cols[4][0];
    out.path    = std::string_view(cols[5]);
    out.tlen    = to_u32(cols[6]);
    out.tstart  = to_u32(cols[7]);
    out.tend    = to_u32(cols[8]);
    out.n_match = to_u32(cols[9]);
    out.aln_len = to_u32(cols[10]);
    out.mapq    = to_i32(cols[11]);

    tmp_tags.clear();
    out.cg = std::string_view{};
    for (size_t i = 12; i < cols.size(); ++i) {
        const char* s = cols[i];
        size_t L = std::strlen(s);
        if (L < 5) continue;               // at least "AA:T:"
        if (s[2] != ':' || s[4] != ':') continue;

        Tag t;
        t.k1 = s[0]; t.k2 = s[1]; t.type = s[3];
        t.val = std::string_view(s + 5, L - 5);

        if (t.k1=='c' && t.k2=='g' && t.type=='Z') out.cg = t.val;
        else tmp_tags.push_back(t);
    }
    out.tags = tmp_tags; // copy views
    return true;
}

// Parse "path" like >52>53<88... into steps.
inline void parse_path(std::string_view path, std::vector<PathStep>& out) {
    out.clear();
    size_t i=0, n=path.size();
    while (i<n) {
        char c = path[i];
        if (c!='>' && c!='<') { ++i; continue; }
        bool rev = (c=='<');
        size_t j = i+1;
        while (j<n && path[j]!='>' && path[j]!='<' && path[j]!='\t' && path[j]!=' ') ++j;
        if (j > i+1) out.push_back({rev, path.substr(i+1, j-(i+1))});
        i = j;
    }
}

// Parse cg:Z:... into a vector of {len,op}.
inline void parse_cigar(std::string_view cg, std::vector<CigarOp>& out) {
    out.clear();
    uint32_t num = 0; bool have=false;
    for (char ch : cg) {
        if ((unsigned)(ch - '0') <= 9) { num = num*10 + (ch - '0'); have=true; }
        else {
            if (have) { out.push_back(CigarOp{ch,num}); num=0; have=false; }
        }
    }
}

// Zero-allocation iteration over CIGAR (useful for direct coverage accumulation)
template<class Fn>
inline void for_each_cigar(std::string_view cg, Fn&& fn) {
    uint32_t num = 0; bool have=false;
    for (char ch : cg) {
        if ((unsigned)(ch - '0') <= 9) { num = num*10 + (ch - '0'); have=true; }
        else {
            if (have) {
                if (!fn(num, ch)) return;
            }
            num=0; have=false;
        }
    }
}

// Trim trailing '\r' and/or '\n'
inline void rstrip_newline(std::string& s) {
    while (!s.empty() && (s.back()=='\n' || s.back()=='\r')) s.pop_back();
}

class Reader {
public:
    explicit Reader(const std::string& path, uint32_t threads = 1) : in_(path, threads) {}

    bool next(Record& rec) {
        while (in_.readLine(line_)) {
            if (line_.empty() || line_[0] == '#') continue;
            rstrip_newline(line_);
            if (line_.empty()) continue;
            tags_.clear();
            return parse_line(line_.data(), line_.size(), rec, tags_);
        }
        return false;
    }

private:
    GzChunkReader in_;
    std::string line_;
    std::vector<Tag> tags_;
};

} // namespace kgaf