#include "../include/gfa_parser.hpp"
#include "../include/gfa_name_check.hpp"
#include "../include/gfa_origin.hpp"
#include "../include/GZ_chunk_reader.hpp"
#include "../include/logger.hpp"
#include "../include/save.hpp"
#include "../include/seq_utils.hpp"
#include "../include/ThreadPool.hpp"

#include <algorithm>
#include <cstdlib>
#include <future>
#include <iomanip>
#include <iterator>
#include <optional>
#include <queue>
#include <sstream>
#include <unordered_set>


// ======== Helpers ========

namespace {

// Whitespace-separated fields of a line, read the way operator>> reads them
class FieldReader {
public:
    explicit FieldReader(std::string_view line) : line_(line) {}

    // The next field, or "" at the end of the line
    std::string_view next_field() {
        skip_space_();
        const size_t beg = pos_;
        while (pos_ < line_.size() && !is_space_(line_[pos_])) ++pos_;
        return line_.substr(beg, pos_ - beg);
    }

    // The next non-space character, or 0 at the end of the line
    char next_char() {
        skip_space_();
        return pos_ < line_.size() ? line_[pos_++] : 0;
    }

    // The rest of the line after the last field read
    std::string_view rest() const { return line_.substr(pos_); }

private:
    static bool is_space_(char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }
    void skip_space_() { while (pos_ < line_.size() && is_space_(line_[pos_])) ++pos_; }

    std::string_view line_;
    size_t pos_{0};
};

// Upper case in the C locale, like std::toupper
void to_upper(std::string& seq) {
    for (char& c : seq) c = (c >= 'a' && c <= 'z') ? static_cast<char>(c - 32) : c;
}

// Whether a GFA file was written by liftasm (TS:Z:liftasm in its header)
bool gfa_is_liftasm_output(const std::string& path) {
    GzChunkReader reader(path);
    std::string line;
    while (reader.readLine(line)) {
        if (line.empty()) continue;
        if (line[0] != 'H') break;
        if (line.find("\tTS:Z:liftasm") != std::string::npos) return true;
    }
    return false;
}

// Sample of a GFA file from its name; "" for a liftasm output, whose nodes carry SN tags already
std::string gfa_sample_name_from_path(const std::string& path) {
    if (gfa_is_liftasm_output(path)) return "";

    size_t p = path.find_last_of("/\\");
    std::string s = (p == std::string::npos) ? path : path.substr(p + 1);

    auto strip = [&](const std::string& suf) {
        if (s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0) {
            s.resize(s.size() - suf.size());
            return true;
        }
        return false;
    };

    if (!strip(".gfa.gz")) {
        strip(".gfa");
        strip(".gz");
    }

    // A collapse or deoverlap graph adds no sample to its nodes
    if (s.find(".collapse") != std::string::npos || s.find(".deoverlap") != std::string::npos) {
        return "";
    }

    static const char* hifiasm_suffixes[] = {
        ".asm.bp.hap1.p_ctg.noseq",
        ".asm.bp.hap2.p_ctg.noseq",
        ".asm.bp.hap1.p_ctg",
        ".asm.bp.hap2.p_ctg",

        ".asm.bp.p_ctg.noseq",
        ".asm.bp.p_ctg",

        ".asm.bp.p_utg.noseq",
        ".asm.bp.p_utg",

        ".asm.bp.r_utg.noseq",
        ".asm.bp.r_utg",

        ".asm.bp.hap1.p_ctg.lowQ",
        ".asm.bp.hap2.p_ctg.lowQ",
        ".asm.bp.p_ctg.lowQ",
        ".asm.bp.p_utg.lowQ",
        ".asm.bp.r_utg.lowQ"
    };

    for (auto suf : hifiasm_suffixes) {
        if (strip(suf)) break;
    }

    return s.empty() ? "gfa" : s;
}

// Owner of a P line (sample and haplotype), taken before callers normalize the contig name
std::string gfa_sample_name_from_p_path(const std::string& name) {
    const std::pair<const char*, const char*> markers[] = {
        {".h1tg",  ".hap1"}, {".h2tg",  ".hap2"},
        {".h1ms",  ".hap1"}, {".h2ms",  ".hap2"},
        {".h1gf",  ".hap1"}, {".h2gf",  ".hap2"},
        {".h1mv",  ".hap1"}, {".h2mv",  ".hap2"}
    };
    for (const auto& [marker, suffix] : markers) {
        const size_t pos = name.find(marker);
        if (pos != std::string::npos && pos > 0) return name.substr(0, pos) + suffix;
    }

    // PanSN: sample#haplotype#contig.
    const size_t first = name.find('#');
    if (first != std::string::npos && first > 0) {
        const size_t second = name.find('#', first + 1);
        if (second != std::string::npos && second > first + 1) return name.substr(0, second);
    }
    return name;
}

// Whether two sorted sample id lists share an id
bool sample_ids_intersect(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
    size_t i = 0;
    size_t j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i] == b[j]) return true;
        if (a[i] < b[j]) ++i;
        else ++j;
    }
    return false;
}

}  // namespace


// ======== Load ========

// Whether a node name appears in more than one input file (duplicates inside a file, or inside a group, are errors)
bool GfaGraph::input_node_names_need_namespace_(
    const std::vector<std::string>& filenames,
    const std::vector<uint32_t>& duplicate_groups
) const {
    const bool grouped = !duplicate_groups.empty();
    std::unordered_map<std::string, uint32_t> first_file;
    std::unordered_set<std::string> grouped_names;
    bool found_cross_file_duplicate = false;

    for (uint32_t file_id = 0; file_id < filenames.size(); ++file_id) {
        std::unordered_set<std::string> local_names;
        GzChunkReader reader(filenames[file_id], threads_);
        std::string line;
        while (reader.readLine(line)) {
            if (line.empty() || line[0] != 'S') continue;
            FieldReader fields(line);
            fields.next_char();
            const std::string name(fields.next_field());
            if (name.empty()) continue;

            if (!local_names.insert(name).second) {
                error_stream() << "Duplicate node name '" << name << "' within GFA file '" << filenames[file_id] << "'\n";
                std::exit(1);
            }

            if (grouped) {
                const std::string key = std::to_string(duplicate_groups[file_id]) + '\t' + name;
                if (!grouped_names.insert(key).second) {
                    error_stream() << "Duplicate node name '" << name << "' in '" << filenames[first_file.at(name)] << "' and '" << filenames[file_id] << "'\n";
                    std::exit(1);
                }
            }

            const auto inserted = first_file.emplace(name, file_id);
            if (!inserted.second && inserted.first->second != file_id) {
                found_cross_file_duplicate = true;
            }
        }
        reader.close();
    }
    return found_cross_file_duplicate;
}

// Load GFA file(s): register every node name first (renaming clashes), then read the lines and build the graph
void GfaGraph::load_from_GFA(
    const std::vector<std::string>& filenames,
    const std::vector<std::string>& sample_names,
    bool read_links,
    const std::vector<uint32_t>& duplicate_groups
) {
    if (filenames.empty()) {
        error_stream() << "No GFA input file provided.\n";
        std::exit(1);
    }

    if (!sample_names.empty() && sample_names.size() != filenames.size()) {
        error_stream() << "-n/--name must have the same number of values as -g/--gfa\n";
        std::exit(1);
    }
    if (!duplicate_groups.empty() && duplicate_groups.size() != filenames.size()) {
        error_stream() << "Internal error: duplicate-name groups must match the number of GFA files\n";
        std::exit(1);
    }

    const bool namespace_all = filenames.size() > 1 && input_node_names_need_namespace_(filenames, duplicate_groups);
    if (namespace_all) {
        warning_stream() << "  ! The same node names appear in several input " << (duplicate_groups.empty() ? "files" : "samples") << "; adding the sample name in front of every node name\n";
    }

    // ------ Pass 1: register the node names of each file, and count the links ------
    std::vector<gfa_name_check::FileRenamePlan> plans;
    std::vector<std::string> file_samples;
    plans.reserve(filenames.size());
    file_samples.reserve(filenames.size());
    std::unordered_map<std::string, uint32_t> namespace_groups;
    uint32_t node_total = static_cast<uint32_t>(nodes_.size());
    size_t link_total = 0;

    for (size_t file_id = 0; file_id < filenames.size(); ++file_id) {
        const auto& filename = filenames[file_id];
        file_samples.push_back(sample_names.empty() ? gfa_sample_name_from_path(filename) : sample_names[file_id]);
        std::string namespace_name = file_samples.back();
        if (namespace_name.empty()) namespace_name = "sample" + std::to_string(file_id + 1);
        namespace_name = gfa_name_check::normalize_name(std::move(namespace_name));

        const uint32_t group = duplicate_groups.empty() ? file_id : duplicate_groups[file_id];
        const auto [group_it, prefix_inserted] = namespace_groups.emplace(namespace_name, group);
        if (namespace_all && !prefix_inserted && group_it->second != group) {
            error_stream() << "Two sample names give the same node name prefix after replacing ':', ';', ',', '-' and '+' with '_': '" << namespace_name << "'\n";
            std::exit(1);
        }

        gfa_name_check::FileRenamePlan plan(/*max_log_examples=*/5, namespace_all ? namespace_name + "." : "", NodeId(node_total));

        GzChunkReader zr(filename, threads_);
        std::string line;
        while (zr.readLine(line)) {
            if (line.empty()) continue;
            if (line[0] == 'L') ++link_total;
            if (line[0] != 'S') continue;
            if (line.back() == '\n' || line.back() == '\r') line.pop_back();

            FieldReader fields(line);
            fields.next_char();
            const std::string raw_name(fields.next_field());
            if (raw_name.empty()) continue;

            const std::string fixed_name = plan.register_node_name(raw_name, name_to_id_map_, filename);
            const auto name_it = name_to_id_map_.emplace(fixed_name, NodeId(node_total++)).first;
            if (track_original_names_) {
                const auto [original_it, original_inserted] = original_name_to_id_.emplace(raw_name, name_it->second);
                if (!original_inserted && original_it->second != name_it->second) {
                    error_stream() << "Duplicate original node name '" << raw_name << "' across CTG haplotypes\n";
                    std::exit(1);
                }
            }
        }
        zr.close();

        plans.emplace_back(std::move(plan));
    }

    nodes_.resize(node_total);

    // ------ Pass 2: workers parse the lines with the names each file's plan gives, the main thread adds them ------
    if (read_links) {
        arcs_.reserve(arcs_.size() + 2 * link_total);
        link_aux_.reserve(link_aux_.size() + link_total);
    }
    for (size_t i = 0; i < filenames.size(); ++i) {
        load_gfa_file_(filenames[i], plans[i], file_samples[i], read_links);
        plans[i].print_log(filenames[i]);
        plans[i] = gfa_name_check::FileRenamePlan();
    }

    if (forbid_overlap_ && has_overlap_) {
        error_stream() << "Overlap-style GFA is not supported. Please check the input file.\n";
        std::exit(1);
    }

    finalize_();
    print_graph_stats_();
}

// Consecutive lines of one file, parsed together on a worker
struct GfaGraph::LineBatch {
    std::string text;                // the lines, back to back
    std::vector<size_t> ends;        // where each line ends in text
    std::vector<uint64_t> line_nos;  // line number of each line in the file
};

// An S line parsed on a worker; its SN samples get their ids when it is added, in file order
struct GfaGraph::NodeRecord {
    NodeId id;
    std::string name, sequence;
    std::string sample_csv;          // the SN tag
    uint32_t length{0};
    bool is_complex{false};
    std::vector<uint8_t> aux;        // tags without SN, LN, SR and CX
};

// An L line parsed on a worker; L1 and L2 lengthen the nodes when it is added, in file order
struct GfaGraph::LinkRecord {
    Vertex from, to;
    int32_t ov{INT32_MAX}, ow{INT32_MAX};
    std::optional<int32_t> l1, l2;
    std::vector<uint8_t> aux;        // tags without SR, L1 and L2
};

// An L, P or A line that names a node without an S line: what its error message says
struct GfaGraph::MissingNode {
    const char* problem;
    const char* label;
    std::string item, node;
    uint64_t line_no{0};
};

// Read one GFA file: workers parse batches of lines (queued with their text size), the main thread adds them in file order
void GfaGraph::load_gfa_file_(const std::string& filename, const gfa_name_check::FileRenamePlan& plan, const std::string& sample_name, bool read_links) {
    stage_stream() << "Loading genome graph from " << filename << (sample_name.empty() ? std::string() : " (sample " + sample_name + ")") << " ...\n";

    static constexpr size_t batch_bytes = 4u << 20;
    ThreadPool pool(threads_);
    std::queue<std::pair<size_t, std::future<std::vector<ParsedLine>>>> parsing;
    size_t parsing_bytes = 0;
    LineBatch batch;

    auto add_oldest_batch = [&] {
        std::vector<ParsedLine> lines = parsing.front().second.get();
        parsing_bytes -= parsing.front().first;
        parsing.pop();
        add_parsed_lines_(lines, filename, sample_name);
    };
    auto submit_batch = [&] {
        const size_t bytes = batch.text.size();
        parsing.emplace(bytes, pool.submit([this, &plan, batch = std::move(batch)] { return parse_batch_(batch, plan); }));
        parsing_bytes += bytes;
        batch = LineBatch();
        while (parsing_bytes > 2 * threads_ * batch_bytes) add_oldest_batch();
    };

    // ------ Read the lines into batches of about 4 MB ------
    GzChunkReader zr(filename, threads_);
    std::string line;
    uint64_t line_no = 0;
    while (zr.readLine(line)) {
        ++line_no;
        if (line.empty()) continue;
        if (line.back() == '\n' || line.back() == '\r') line.pop_back();

        const char type = line[0];
        if (type != 'S' && type != 'L' && type != 'P' && type != 'A') continue;
        if (type == 'L' && !read_links) continue;

        batch.text += line;
        batch.ends.push_back(batch.text.size());
        batch.line_nos.push_back(line_no);
        if (batch.text.size() >= batch_bytes) submit_batch();
    }
    zr.close();

    // ------ The last batch, then add every batch still being parsed ------
    submit_batch();
    while (!parsing.empty()) add_oldest_batch();
}

// Parse a batch of lines without changing the graph, up to the first line naming a missing node
std::vector<GfaGraph::ParsedLine> GfaGraph::parse_batch_(const LineBatch& batch, const gfa_name_check::FileRenamePlan& plan) const {
    std::vector<ParsedLine> parsed;
    parsed.reserve(batch.ends.size());
    std::string renamed;
    for (size_t i = 0, beg = 0; i < batch.ends.size(); beg = batch.ends[i++]) {
        std::string_view line(batch.text.data() + beg, batch.ends[i] - beg);
        if (plan.renames_nodes()) line = renamed = plan.rewrite_gfa_line(std::string(line));

        switch (line[0]) {
            case 'S': parsed.push_back(parse_s_line_(line)); break;
            case 'L': parsed.push_back(parse_l_line_(line, batch.line_nos[i])); break;
            case 'P': parsed.push_back(parse_p_line_(line, batch.line_nos[i])); break;
            case 'A': parsed.push_back(parse_a_line_(line, batch.line_nos[i])); break;
        }
        if (std::holds_alternative<MissingNode>(parsed.back())) break;
    }
    return parsed;
}

// S line (registered in pass 1): name, sequence, then tags; SN, LN, SR and CX are taken out of the kept tags
GfaGraph::ParsedLine GfaGraph::parse_s_line_(std::string_view line) const {
    FieldReader fields(line);
    fields.next_char();
    const std::string_view name = fields.next_field();
    const std::string_view seq = fields.next_field();
    if (name.empty()) return {};

    NodeRecord node;
    node.id = name_to_id_map_.find(name)->second;
    node.name = name;
    node.sequence = seq;
    to_upper(node.sequence);
    node.length = (seq == "*") ? 0u : static_cast<uint32_t>(seq.length());
    node.aux = GfaAuxParser::parse_aux_string(fields.rest());
    std::vector<uint8_t>& aux = node.aux;

    // ------ SN, LN, SR and CX tags ------
    const uint8_t* sn = GfaAuxParser::find_aux_tag(aux, "SN");
    if (sn && *sn == 'Z') {
        node.sample_csv = reinterpret_cast<const char*>(sn + 1);
        GfaAuxParser::delete_aux_tag(aux, sn);
    }

    const uint8_t* ln = GfaAuxParser::find_aux_tag(aux, "LN");
    if (ln && *ln == 'i') {
        node.length = static_cast<uint32_t>(std::max(0, GfaAuxParser::read_le_i32(ln + 1)));
        GfaAuxParser::delete_aux_tag(aux, ln);
    }

    const uint8_t* sr = GfaAuxParser::find_aux_tag(aux, "SR");
    if (sr && *sr == 'i') GfaAuxParser::delete_aux_tag(aux, sr);

    const uint8_t* cx = GfaAuxParser::find_aux_tag(aux, "CX");
    if (cx && *cx == 'i') {
        node.is_complex = GfaAuxParser::read_le_i32(cx + 1) != 0;
        GfaAuxParser::delete_aux_tag(aux, cx);
    }
    return node;
}

// L line: one arc (its complement is added in finalize_); the overlap is a number, OV:OW, :OW or a CIGAR
GfaGraph::ParsedLine GfaGraph::parse_l_line_(std::string_view line, uint64_t line_no) const {
    FieldReader fields(line);
    fields.next_char();
    const std::string_view v_name = fields.next_field();
    const char v_ori = fields.next_char();
    const std::string_view w_name = fields.next_field();
    const char w_ori = fields.next_char();
    const std::string ovlap_field(fields.next_field());

    // All valid nodes were registered from S lines in pass 1
    auto v_it = name_to_id_map_.find(v_name);
    auto w_it = name_to_id_map_.find(w_name);
    if (v_it == name_to_id_map_.end() || w_it == name_to_id_map_.end()) {
        return MissingNode{"Invalid L line: link refers to a node without an S line", "Link",
                           std::string(v_name) + v_ori + " -> " + std::string(w_name) + w_ori,
                           std::string(v_it == name_to_id_map_.end() ? v_name : w_name), line_no};
    }

    LinkRecord link;
    link.from = Vertex(v_it->second, v_ori == '-');
    link.to = Vertex(w_it->second, w_ori == '-');

    // ------ Overlap ------
    int32_t& ov = link.ov;
    int32_t& ow = link.ow;
    if (ovlap_field == "*") {
        ov = ow = 0;
    } else if (!ovlap_field.empty() && ovlap_field[0] == ':') {
        try { ow = std::stoi(ovlap_field.substr(1)); }
        catch (...) { ow = INT32_MAX; }
    } else if (!ovlap_field.empty() && std::isdigit(static_cast<unsigned char>(ovlap_field[0]))) {
        size_t pos = 0;
        while (pos < ovlap_field.size() && std::isdigit(static_cast<unsigned char>(ovlap_field[pos]))) ++pos;
        if (pos == ovlap_field.size()) {
            ov = ow = static_cast<int32_t>(std::stoi(ovlap_field));
        } else if (ovlap_field[pos] == ':') {
            try {
                ov = std::stoi(ovlap_field.substr(0, pos));
                ow = std::stoi(ovlap_field.substr(pos + 1));
            } catch (...) {
                ov = ow = 0;
            }
        } else {
            ov = ow = 0;
            size_t i = 0;
            while (i < ovlap_field.size()) {
                size_t j = i;
                while (j < ovlap_field.size() && std::isdigit(static_cast<unsigned char>(ovlap_field[j]))) ++j;
                if (j == ovlap_field.size()) break;
                long val = std::strtol(ovlap_field.c_str() + i, nullptr, 10);
                char op = ovlap_field[j];
                if (op == 'M' || op == 'D' || op == 'N') ov += val;
                if (op == 'M' || op == 'I' || op == 'S') ow += val;
                i = j + 1;
            }
        }
    } else {
        ov = ow = 0;
    }

    // ------ Tags; L1 and L2 are kept aside for the nodes ------
    std::vector<uint8_t>& aux = link.aux;
    aux = GfaAuxParser::parse_aux_string(fields.rest());

    const uint8_t* sr = GfaAuxParser::find_aux_tag(aux, "SR");
    if (sr && *sr == 'i') GfaAuxParser::delete_aux_tag(aux, sr);

    const uint8_t* l1 = GfaAuxParser::find_aux_tag(aux, "L1");
    if (l1 && *l1 == 'i') {
        link.l1 = GfaAuxParser::read_le_i32(l1 + 1);
        GfaAuxParser::delete_aux_tag(aux, l1);
    }
    const uint8_t* l2 = GfaAuxParser::find_aux_tag(aux, "L2");
    if (l2 && *l2 == 'i') {
        link.l2 = GfaAuxParser::read_le_i32(l2 + 1);
        GfaAuxParser::delete_aux_tag(aux, l2);
    }
    return link;
}

// P line: name, comma-separated oriented nodes, an overlap field, then tags (TB, TE, OC, CE, UT)
GfaGraph::ParsedLine GfaGraph::parse_p_line_(std::string_view line, uint64_t line_no) const {
    FieldReader fields(line);
    fields.next_char();
    const std::string_view name = fields.next_field();
    const std::string_view steps = fields.next_field();
    fields.next_field();
    if (name.empty() || steps.empty()) return {};

    GfaPath path;
    path.name = name;
    path.sample = gfa_sample_name_from_p_path(path.name);
    for (std::string_view tag = fields.next_field(); !tag.empty(); tag = fields.next_field()) {
        if (tag.starts_with("TB:i:")) path.trimmed_bp = std::stoull(std::string(tag.substr(5)));
        else if (tag.starts_with("TE:i:")) path.trimmed_end_bp = std::stoull(std::string(tag.substr(5)));
        else if (tag.starts_with("OC:Z:")) path.contig = tag.substr(5);
        else if (tag.starts_with("CE:Z:")) path.contig_edits = parse_contig_edits(tag.substr(5));
        else if (tag.starts_with("UT:Z:")) path.utg_blocks = parse_utg_blocks(tag.substr(5));
    }

    path.vertices.reserve(std::count(steps.begin(), steps.end(), ',') + 1);
    for (size_t beg = 0; beg < steps.size();) {
        size_t end = steps.find(',', beg);
        if (end == std::string_view::npos) end = steps.size();
        const std::string_view step = steps.substr(beg, end - beg);
        beg = end + 1;
        if (step.size() < 2) continue;

        const std::string_view node_name = step.substr(0, step.size() - 1);
        auto it = name_to_id_map_.find(node_name);
        if (it == name_to_id_map_.end()) {
            return MissingNode{"Invalid P line: path refers to a node without an S line", "Path", path.name, std::string(node_name), line_no};
        }
        path.vertices.push_back(Vertex(it->second, step.back() == '-'));
    }
    return path;
}

// A line: a read placed on a node
GfaGraph::ParsedLine GfaGraph::parse_a_line_(std::string_view line, uint64_t line_no) const {
    std::stringstream ss{std::string(line)};
    char c = 0, strand = 0;
    std::string unitig, rname;
    uint32_t pos = 0, rstart = 0, rend = 0;
    ss >> c >> unitig >> pos >> strand >> rname >> rstart >> rend;
    std::string rest; std::getline(ss, rest);

    auto it = name_to_id_map_.find(unitig);
    if (it == name_to_id_map_.end()) {
        return MissingNode{"Invalid A line: alignment refers to a node without an S line", "Read", rname, unitig, line_no};
    }
    GfaAlignment a;
    a.unitig_node_id = it->second;
    a.position_on_unitig = pos;
    a.read_is_rev = (strand == '-');
    a.read_name = rname;
    a.read_start_pos = rstart;
    a.read_end_pos = rend;
    a.optional_tags = rest.empty() ? "" : rest.substr(1);
    return a;
}

// Add parsed lines to the graph in file order; a line naming a missing node stops the program
void GfaGraph::add_parsed_lines_(std::vector<ParsedLine>& lines, const std::string& filename, const std::string& sample_name) {
    for (ParsedLine& line : lines) {
        if (auto* node = std::get_if<NodeRecord>(&line))           add_node_record_(*node, sample_name);
        else if (auto* link = std::get_if<LinkRecord>(&line))      add_link_record_(*link);
        else if (auto* path = std::get_if<GfaPath>(&line))         paths_.push_back(std::move(*path));
        else if (auto* read = std::get_if<GfaAlignment>(&line))    alignments_.push_back(std::move(*read));
        else if (auto* missing = std::get_if<MissingNode>(&line)) {
            error_stream() << missing->problem << "\n";
            error_stream() << "  - File: " << filename << ":" << missing->line_no << "\n";
            error_stream() << "  - " << missing->label << ": " << missing->item << "\n";
            error_stream() << "  - Node: " << missing->node << "\n";
            std::exit(1);
        }
    }
}

// Fill a node from its S line: samples (SN tag, then the file's sample) get their ids here, in file order
void GfaGraph::add_node_record_(NodeRecord& node, const std::string& sample_name) {
    std::vector<uint32_t> sample_ids = parse_sample_csv_(node.sample_csv);
    const uint32_t file_sample_id = SN_id_or_add_(sample_name);
    if (file_sample_id != UINT32_MAX) sample_ids.push_back(file_sample_id);
    std::sort(sample_ids.begin(), sample_ids.end());
    sample_ids.erase(std::unique(sample_ids.begin(), sample_ids.end()), sample_ids.end());

    GfaNode& n = nodes_[node.id];
    n.name = std::move(node.name);
    n.sequence = std::move(node.sequence);
    n.length = node.length;
    merge_sample_ids_into(n.sample_ids, sample_ids);
    n.is_complex = n.is_complex || node.is_complex;
    GfaAux incoming{std::move(node.aux)};
    merge_variant_tags_into(incoming, n.aux);
    n.aux = std::move(incoming);
    total_node_length_ += node.length;
}

// Add the arc of an L line with its tags; L1 and L2 can lengthen the nodes
void GfaGraph::add_link_record_(LinkRecord& link) {
    const int32_t ov = link.ov, ow = link.ow;
    if ((ov != INT32_MAX && ov > 0) || (ow != INT32_MAX && ow > 0)) has_overlap_ = true;

    GfaArc& arc = add_arc_(link.from, link.to, ov, ow);
    link_aux_[arc.link_id].aux_data = std::move(link.aux);

    if (link.l1 && ov != INT32_MAX) {
        GfaNode& v = nodes_[link.from.node()];
        uint32_t new_len = static_cast<uint32_t>(std::max<int64_t>(0, static_cast<int64_t>(ov) + *link.l1));
        if (!v.sequence.empty() && v.sequence != "*") new_len = std::min(new_len, static_cast<uint32_t>(v.sequence.size()));
        v.length = std::max(v.length, new_len);
        arc.lv = v.length - std::min(v.length, static_cast<uint32_t>(std::max(ov, 0)));
    }
    if (link.l2 && ow != INT32_MAX) {
        GfaNode& w = nodes_[link.to.node()];
        uint32_t new_len = static_cast<uint32_t>(std::max<int64_t>(0, static_cast<int64_t>(ow) + *link.l2));
        if (!w.sequence.empty() && w.sequence != "*") new_len = std::min(new_len, static_cast<uint32_t>(w.sequence.size()));
        w.length = std::max(w.length, new_len);
    }
}

// Finish a loaded graph: drop empty nodes, index the arcs, fill missing overlaps, add complement arcs, fix arc lengths
void GfaGraph::finalize_() {
    delete_empty_nodes_();
    sort_arcs_();
    index_arcs_();
    fill_missing_overlaps_();
    add_complement_arcs_();
    update_arc_lengths_();
    purge_deleted_arcs_();
}

// Delete nodes of length 0 and the arcs touching them
void GfaGraph::delete_empty_nodes_() {
    bool found = false;
    for (GfaNode& n : nodes_) {
        if (!n.deleted && n.length == 0) {
            n.deleted = true;
            found = true;
            warning_stream() << "  ! Removed node " << n.name << ": its length is 0 bp\n";
        }
    }
    if (!found) return;

    for (GfaArc& arc : arcs_) {
        if (nodes_[arc.source.node()].deleted || nodes_[arc.target.node()].deleted) arc.deleted = true;
    }
}

// Arcs by source vertex, then lv, then the other fields; already sorted arcs are left as they are
void GfaGraph::sort_arcs_() {
    if (!std::is_sorted(arcs_.begin(), arcs_.end())) std::sort(arcs_.begin(), arcs_.end());
}

// Offsets of each vertex's arcs in the sorted arcs_
void GfaGraph::index_arcs_() {
    arc_offsets_.assign(vertex_count() + 1, 0);
    for (const GfaArc& arc : arcs_) ++arc_offsets_[arc.source.id() + 1];
    for (size_t v = 1; v < arc_offsets_.size(); ++v) arc_offsets_[v] += arc_offsets_[v - 1];
}

// An arc missing an overlap takes it from its one complement arc; with none or several the arc is removed
void GfaGraph::fill_missing_overlaps_() {
    for (GfaArc& a : arcs_) {
        if (a.deleted) continue;
        const bool need_ov = (a.ov == INT32_MAX);
        const bool need_ow = (a.ow == INT32_MAX);
        if (!need_ov && !need_ow) continue;

        const GfaArc* found = nullptr;
        int multi = 0;
        for (const GfaArc& b : arc_block_(a.target.flip())) {
            if (b.deleted || b.target != a.source.flip()) continue;
            ++multi;
            found = &b;
        }
        if (multi == 1) {
            if (need_ow) a.ow = found->ov;
            if (need_ov) a.ov = found->ow;
        } else {
            a.deleted = true;
            warning_stream() << "  ! Removed link " << nodes_[a.source.node()].name << " -> " << nodes_[a.target.node()].name << ": its overlap length is missing\n";
        }
    }
}

// Give every arc its complement on the other strand, appended unsorted (an existing reverse arc is flagged instead, a hairpin with ov == ow is its own)
void GfaGraph::add_complement_arcs_() {
    auto find_reverse = [&](Vertex from, Vertex to, int32_t ov, int32_t ow) -> GfaArc* {
        for (uint32_t i = arc_offsets_[from.id()]; i < arc_offsets_[from.id() + 1]; ++i) {
            GfaArc& b = arcs_[i];
            if (!b.deleted && b.target == to && b.ov == ow && b.ow == ov) return &b;
        }
        return nullptr;
    };

    const size_t n = arcs_.size();
    for (size_t i = 0; i < n; ++i) {
        const GfaArc a = arcs_[i];
        if (a.deleted || a.complement) continue;
        GfaArc* b = find_reverse(a.target.flip(), a.source.flip(), a.ov, a.ow);
        if (b == &arcs_[i]) continue;
        if (b) {
            b->complement = true;
            b->link_id = a.link_id;
        } else {
            GfaArc c = a;
            c.source = a.target.flip();
            c.lv = nodes_[c.source.node()].length;
            c.target = a.source.flip();
            std::swap(c.ov, c.ow);
            c.complement = true;
            arcs_.push_back(c);
        }
    }
}

// Clamp overlaps to the node lengths and set lv; arcs touching deleted nodes are removed
void GfaGraph::update_arc_lengths_() {
    for (GfaArc& a : arcs_) {
        if (a.deleted) continue;
        const GfaNode& s = nodes_[a.source.node()];
        const GfaNode& t = nodes_[a.target.node()];
        if (s.deleted || t.deleted) {
            a.deleted = true;
            continue;
        }

        const uint32_t slen = (!s.sequence.empty() && s.sequence != "*") ? static_cast<uint32_t>(s.sequence.size()) : s.length;
        const uint32_t tlen = (!t.sequence.empty() && t.sequence != "*") ? static_cast<uint32_t>(t.sequence.size()) : t.length;

        if (a.ov == INT32_MAX) a.ov = 0;
        if (a.ow == INT32_MAX) a.ow = 0;
        if (a.ov < 0) a.ov = 0;
        if (a.ow < 0) a.ow = 0;

        if (a.ov > static_cast<int32_t>(slen)) {
            warning_stream() << "  ! Link overlap longer than node " << s.name << " (" << a.ov << " bp > " << slen << " bp); cut to " << slen << " bp\n";
            a.ov = static_cast<int32_t>(slen);
            a.ow = a.ov;
        }
        if (a.ow > static_cast<int32_t>(tlen)) {
            warning_stream() << "  ! Link overlap longer than node " << t.name << " (" << a.ow << " bp > " << tlen << " bp); cut to " << tlen << " bp\n";
            a.ow = static_cast<int32_t>(tlen);
            a.ov = a.ow;
        }

        a.lv = slen - static_cast<uint32_t>(a.ov);
    }
}

// Summary of the loaded graph
void GfaGraph::print_graph_stats_() const {
    uint32_t max_degree = 0;
    for (size_t v = 0; v + 1 < arc_offsets_.size(); ++v) max_degree = std::max(max_degree, arc_offsets_[v + 1] - arc_offsets_[v]);
    const double mean_length = nodes_.empty() ? 0.0 : static_cast<double>(total_node_length_) / nodes_.size();
    const double mean_degree = vertex_count() ? static_cast<double>(arcs_.size()) / vertex_count() : 0.0;

    const int label_width = 27, value_width = 12;
    stage_stream() << "Summarizing the graph ...\n";
    log_stream() << "  - " << std::left << std::setw(label_width) << "Nodes (S lines):" << std::right << std::setw(value_width) << node_count() << '\n';
    log_stream() << "  - " << std::left << std::setw(label_width) << "Links (L lines):" << std::right << std::setw(value_width) << count_links() << '\n';
    log_stream() << "  - " << std::left << std::setw(label_width) << "Paths (P lines):" << std::right << std::setw(value_width) << paths_.size() << '\n';
    log_stream() << "  - " << std::left << std::setw(label_width) << "Read placements (A lines):" << std::right << std::setw(value_width) << alignments_.size() << '\n';
    log_stream() << "  - " << std::left << std::setw(label_width) << "Summed node length (bp):" << std::right << std::setw(value_width) << total_node_length_ << '\n';
    log_stream() << "  - " << std::left << std::setw(label_width) << "Mean node length (bp):" << std::right << std::setw(value_width) << static_cast<uint64_t>(mean_length + 0.5) << '\n';
    log_stream() << "  - " << std::left << std::setw(label_width) << "Most links on one node end:" << std::right << std::setw(value_width) << max_degree << '\n';
    log_stream() << "  - " << std::left << std::setw(label_width) << "Mean links per node end:" << std::right << std::setw(value_width)
                 << std::fixed << std::setprecision(3) << mean_degree << '\n';
}


// ======== Nodes ========

// Add a node; an existing name takes the samples, and a deleted one comes back with the new sequence
NodeId GfaGraph::add_node_(const std::string& name, const std::string& sequence, const std::vector<uint32_t>& sample_ids) {
    auto it = name_to_id_map_.find(name);
    if (it != name_to_id_map_.end()) {
        const NodeId existing = it->second;
        GfaNode& node = nodes_[existing];
        merge_sample_ids_into(node.sample_ids, sample_ids);
        if (node.sequence == sequence) return existing;

        if (node.deleted) {
            node.deleted = false;
            node.sequence = sequence;
            node.length = (sequence == "*") ? 0u : static_cast<uint32_t>(sequence.size());
            total_node_length_ += node.length;
            return existing;
        }

        error_stream() << "Duplicated node name with different sequence: " << name << "\n";
        std::exit(1);
    }

    const NodeId id(static_cast<uint32_t>(nodes_.size()));
    name_to_id_map_[name] = id;
    GfaNode& node = nodes_.emplace_back();
    node.name = name;
    node.sequence = sequence;
    node.length = (sequence == "*") ? 0u : static_cast<uint32_t>(sequence.size());
    node.sample_ids = sample_ids;
    total_node_length_ += node.length;
    return id;
}

// Delete a node and the arcs at both of its ends (out-arcs and in-arcs of each strand, in that order)
bool GfaGraph::delete_node_(NodeId node) {
    if (node >= nodes_.size()) return false;
    GfaNode& n = nodes_[node];
    if (n.deleted) return true;

    n.deleted = true;
    total_node_length_ -= n.length;
    n.length = 0;
    std::string().swap(n.sequence);

    const Vertex plus = node.forward();
    const Vertex minus = plus.flip();
    for (size_t id : out_arc_ids_(plus)) arcs_[id].deleted = true;
    for (size_t id : in_arc_ids_(plus)) arcs_[id].deleted = true;
    for (size_t id : out_arc_ids_(minus)) arcs_[id].deleted = true;
    for (size_t id : in_arc_ids_(minus)) arcs_[id].deleted = true;
    return true;
}

// Name of a node; "*" out of range
const std::string& GfaGraph::node_name(NodeId node) const {
    static const std::string none = "*";
    return node < nodes_.size() ? nodes_[node].name : none;
}

// Sample ids of a node; none out of range
const std::vector<uint32_t>& GfaGraph::node_sample_ids(NodeId node) const {
    static const std::vector<uint32_t> empty;
    return node < nodes_.size() ? nodes_[node].sample_ids : empty;
}

// The node of a name, or NodeId::none() when there is none
NodeId GfaGraph::node_id(std::string_view name) const {
    auto it = name_to_id_map_.find(name);
    return it != name_to_id_map_.end() ? it->second : NodeId::none();
}

// Names of all nodes, deleted ones included, by node
std::vector<std::string> GfaGraph::node_names() const {
    std::vector<std::string> names;
    names.reserve(nodes_.size());
    for (const GfaNode& n : nodes_) names.push_back(n.name);
    return names;
}

// Bases [beg, end) of the node's forward sequence, reverse-complemented when asked; "*" when the node has no such bases
std::string GfaGraph::slice_sequence_(NodeId node, uint32_t beg, uint32_t end, bool reverse) const {
    const std::string& seq = nodes_[node].sequence;
    if (seq.empty() || seq == "*" || end > seq.size() || beg > end) return "*";
    const std::string_view part = std::string_view(seq).substr(beg, end - beg);
    return reverse ? seqUtils::revcomp(part) : std::string(part);
}


// ======== Arcs ========

// Add an arc with a new, empty tag slot as its link id
GfaArc& GfaGraph::add_arc_(Vertex from, Vertex to, int32_t ov, int32_t ow) {
    link_aux_.emplace_back();
    GfaArc& arc = arcs_.emplace_back();
    arc.source = from;
    arc.target = to;
    arc.ov = ov;
    arc.ow = ow;
    arc.link_id = static_cast<uint32_t>(link_aux_.size() - 1);
    return arc;
}

// The live arcs entering v: for each arc leaving v.flip(), its complement (parallel arcs give every pairing)
std::vector<const GfaArc*> GfaGraph::in_arcs(Vertex v) const {
    std::vector<const GfaArc*> in;
    for (const GfaArc& back : out_arcs(v.flip())) {
        for (const GfaArc& arc : out_arcs(back.target.flip())) {
            if (arc.target == v) in.push_back(&arc);
        }
    }
    return in;
}

// Positions in arcs_ of the live arcs leaving v, for callers that edit arcs while walking them
std::vector<size_t> GfaGraph::out_arc_ids_(Vertex v, bool skip_self) const {
    std::vector<size_t> ids;
    for (const GfaArc& arc : out_arcs(v)) {
        if (skip_self && arc.target == v) continue;
        ids.push_back(&arc - arcs_.data());
    }
    return ids;
}

// Positions in arcs_ of the live arcs entering v, found as in in_arcs
std::vector<size_t> GfaGraph::in_arc_ids_(Vertex v, bool skip_self) const {
    std::vector<size_t> ids;
    for (const GfaArc& back : out_arcs(v.flip())) {
        if (skip_self && back.target == v.flip()) continue;
        const Vertex from = back.target.flip();
        for (const GfaArc& arc : out_arcs(from)) {
            if (skip_self && arc.target == from) continue;
            if (arc.target == v) ids.push_back(&arc - arcs_.data());
        }
    }
    return ids;
}

// Links (L lines): live arcs that are not complements
size_t GfaGraph::count_links() const {
    return std::count_if(arcs_.begin(), arcs_.end(), [](const GfaArc& arc) { return !arc.complement && !arc.deleted; });
}

// The overlap field of an L line: "*", "<n>M" or "<ov>:<ow>"
std::string GfaGraph::format_overlap_field(int32_t ov, int32_t ow) {
    if (ov == INT32_MAX || ow == INT32_MAX) return "*";
    if (ov == ow) return std::to_string(ov) + "M";
    return std::to_string(ov) + ":" + std::to_string(ow);
}

// Drop deleted arcs and index the rest
void GfaGraph::purge_deleted_arcs_() {
    arcs_.erase(std::remove_if(arcs_.begin(), arcs_.end(), [](const GfaArc& arc) { return arc.deleted; }), arcs_.end());
    sort_arcs_();
    index_arcs_();
}

// Rebuild the arc index after nodes or arcs were added or deleted
void GfaGraph::rebuild_after_edits_() {
    update_arc_lengths_();
    purge_deleted_arcs_();
    add_complement_arcs_();
    sort_arcs_();
    index_arcs_();
}


// ======== Sequences ========

// Bases [ow, ow + len) of the vertex's sequence on its strand, cut at the end; "" for a node without sequence
std::string GfaGraph::get_oriented_sequence(Vertex v, uint32_t ow, uint32_t len) const {
    const std::string& seq = nodes_[v.node()].sequence;
    if (seq == "*" || ow >= seq.size()) return std::string();
    const size_t take = std::min<size_t>(len, seq.size() - ow);
    if (!v.is_reverse()) return seq.substr(ow, take);
    return seqUtils::revcomp(std::string_view(seq).substr(seq.size() - ow - take, take));
}

// Sequence of a walk, each vertex after the first without the overlap of the arc into it; "*" if a node has no sequence
std::string GfaGraph::get_path_sequence(const std::vector<Vertex>& walk) const {
    if (walk.empty()) return "*";

    size_t total_len = 0;
    for (Vertex v : walk) total_len += node_length(v.node());
    std::string out;
    out.reserve(total_len);

    for (size_t i = 0; i < walk.size(); ++i) {
        const std::string& seq = nodes_[walk[i].node()].sequence;
        if (seq.empty() || seq == "*") return "*";
        out += get_oriented_sequence(walk[i], i ? get_arc_ow(walk[i - 1], walk[i]) : 0);
    }
    return out;
}

// Overlap (ow) of each step of a walk
std::vector<uint32_t> GfaGraph::get_path_overlaps(const std::vector<Vertex>& walk) const {
    std::vector<uint32_t> overlaps;
    if (walk.size() <= 1) return overlaps;
    overlaps.reserve(walk.size() - 1);
    for (size_t i = 1; i < walk.size(); ++i) overlaps.push_back(get_arc_ow(walk[i - 1], walk[i]));
    return overlaps;
}

// Overlap on the target of the first live arc from -> to, or 0 without one
uint32_t GfaGraph::get_arc_ow(Vertex from, Vertex to) const {
    for (const GfaArc& arc : out_arcs(from)) {
        if (arc.target == to) return arc.ow > 0 ? static_cast<uint32_t>(arc.ow) : 0u;
    }
    return 0u;
}


// ======== Components and topology ========

// Connected components of the nodes (union-find over the arcs)
void GfaGraph::build_component_index(bool skip_complement) {
    stage_stream() << "Finding connected components ...\n";

    std::vector<uint32_t>().swap(node_components_);
    std::vector<uint32_t>().swap(component_sizes_);

    const uint32_t n = static_cast<uint32_t>(nodes_.size());
    node_components_.assign(n, UINT32_MAX);
    if (n == 0) return;

    std::vector<uint32_t> parent(n, UINT32_MAX);
    std::vector<uint8_t> rank(n, 0);
    for (uint32_t s = 0; s < n; ++s) {
        if (!nodes_[s].deleted) parent[s] = s;
    }

    auto find_root = [&](uint32_t x) -> uint32_t {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    auto unite = [&](uint32_t a, uint32_t b) {
        uint32_t ra = find_root(a);
        uint32_t rb = find_root(b);
        if (ra == rb) return;
        if (rank[ra] < rank[rb]) std::swap(ra, rb);
        parent[rb] = ra;
        if (rank[ra] == rank[rb]) ++rank[ra];
    };

    for (const GfaArc& a : arcs_) {
        if (a.deleted || (skip_complement && a.complement)) continue;
        const NodeId s = a.source.node();
        const NodeId t = a.target.node();
        if (parent[s] == UINT32_MAX || parent[t] == UINT32_MAX) continue;
        unite(s, t);
    }

    std::vector<uint32_t> root_to_comp(n, UINT32_MAX);
    uint32_t ncomp = 0;
    for (uint32_t s = 0; s < n; ++s) {
        if (parent[s] == UINT32_MAX) continue;
        const uint32_t r = find_root(s);
        if (root_to_comp[r] == UINT32_MAX) root_to_comp[r] = ncomp++;
        node_components_[s] = root_to_comp[r];
    }

    component_sizes_.assign(ncomp, 0);
    for (uint32_t cid : node_components_) {
        if (cid != UINT32_MAX) ++component_sizes_[cid];
    }

    log_stream() << "  - Components: " << ncomp << "\n";
}

// Component of a node; UINT32_MAX out of range or before build_component_index
uint32_t GfaGraph::node_component(NodeId node) const {
    if (node_components_.empty()) {
        warning_stream() << "  ! Connected components not computed yet\n";
        return UINT32_MAX;
    }
    return node < node_components_.size() ? node_components_[node] : UINT32_MAX;
}

// Nodes in a component
uint32_t GfaGraph::component_size(uint32_t component) const {
    return component < component_sizes_.size() ? component_sizes_[component] : 0;
}

// Graph order of the vertices: strongly connected components (Tarjan), then a topological order of the condensed graph
void GfaGraph::build_topo_index(bool skip_complement) {
    stage_stream() << "Sorting nodes in graph order ...\n";

    const uint32_t V = static_cast<uint32_t>(vertex_count());
    topo_index_.clear();
    topo_index_.resize(V);

    auto valid_vertex = [&](uint32_t v) { return !nodes_[Vertex::from_id(v).node()].deleted; };
    auto usable = [&](const GfaArc& arc) { return !arc.deleted && !(skip_complement && arc.complement) && valid_vertex(arc.target.id()); };

    // ------ Strongly connected components (iterative Tarjan, arcs in index order) ------
    std::vector<uint8_t> self_loop(V, 0);
    std::vector<uint32_t> disc(V, UINT32_MAX);
    std::vector<uint32_t> low(V, UINT32_MAX);
    std::vector<uint8_t> on_stack(V, 0);
    std::vector<uint32_t> stack;
    stack.reserve(V);

    std::vector<uint32_t> scc_of(V, UINT32_MAX);
    std::vector<uint32_t> scc_size;
    std::vector<uint32_t> scc_min_v;

    struct Frame { uint32_t v; uint32_t next; };  // next: position in the vertex's arc block
    std::vector<Frame> frames;
    uint32_t timer = 0;
    auto open = [&](uint32_t v) {
        disc[v] = low[v] = timer++;
        stack.push_back(v);
        on_stack[v] = 1;
        frames.push_back({v, 0});
    };

    for (uint32_t root = 0; root < V; ++root) {
        if (!valid_vertex(root) || disc[root] != UINT32_MAX) continue;
        open(root);
        while (!frames.empty()) {
            const uint32_t u = frames.back().v;
            const std::span<const GfaArc> block = arc_block_(Vertex::from_id(u));
            bool descended = false;
            while (frames.back().next < block.size()) {
                const GfaArc& arc = block[frames.back().next++];
                if (!usable(arc)) continue;
                const uint32_t w = arc.target.id();
                if (w == u) {
                    self_loop[u] = 1;
                } else if (disc[w] == UINT32_MAX) {
                    open(w);
                    descended = true;
                    break;
                } else if (on_stack[w]) {
                    low[u] = std::min(low[u], disc[w]);
                }
            }
            if (descended) continue;

            frames.pop_back();
            if (!frames.empty()) low[frames.back().v] = std::min(low[frames.back().v], low[u]);
            if (low[u] != disc[u]) continue;

            const uint32_t cid = static_cast<uint32_t>(scc_size.size());
            uint32_t size = 0;
            uint32_t min_v = UINT32_MAX;
            while (true) {
                const uint32_t x = stack.back();
                stack.pop_back();
                on_stack[x] = 0;
                scc_of[x] = cid;
                ++size;
                min_v = std::min(min_v, x);
                if (x == u) break;
            }
            scc_size.push_back(size);
            scc_min_v.push_back(min_v);
        }
    }

    // ------ Condensed graph: SCC -> distinct next SCCs, in one flat array ------
    const uint32_t C = static_cast<uint32_t>(scc_size.size());
    std::vector<uint32_t> dag_offsets(C + 1, 0);
    for (uint32_t u = 0; u < V; ++u) {
        if (!valid_vertex(u)) continue;
        for (const GfaArc& arc : out_arcs(Vertex::from_id(u))) {
            if (usable(arc) && scc_of[arc.target.id()] != scc_of[u]) ++dag_offsets[scc_of[u] + 1];
        }
    }
    for (uint32_t c = 1; c <= C; ++c) dag_offsets[c] += dag_offsets[c - 1];

    std::vector<uint32_t> dag(dag_offsets[C]);
    std::vector<uint32_t> fill(dag_offsets.begin(), dag_offsets.end() - 1);
    for (uint32_t u = 0; u < V; ++u) {
        if (!valid_vertex(u)) continue;
        for (const GfaArc& arc : out_arcs(Vertex::from_id(u))) {
            if (usable(arc) && scc_of[arc.target.id()] != scc_of[u]) dag[fill[scc_of[u]]++] = scc_of[arc.target.id()];
        }
    }

    std::vector<uint32_t> dag_ends(C);
    std::vector<uint32_t> indeg(C, 0);
    for (uint32_t c = 0; c < C; ++c) {
        auto beg = dag.begin() + dag_offsets[c];
        std::sort(beg, dag.begin() + dag_offsets[c + 1]);
        dag_ends[c] = static_cast<uint32_t>(std::unique(beg, dag.begin() + dag_offsets[c + 1]) - dag.begin());
        for (uint32_t i = dag_offsets[c]; i < dag_ends[c]; ++i) ++indeg[dag[i]];
    }

    // ------ Topological order, the SCC with the smallest vertex first ------
    auto later = [&](uint32_t a, uint32_t b) { return scc_min_v[a] > scc_min_v[b]; };
    std::priority_queue<uint32_t, std::vector<uint32_t>, decltype(later)> q(later);
    for (uint32_t c = 0; c < C; ++c) {
        if (indeg[c] == 0) q.push(c);
    }

    std::vector<uint32_t> scc_rank(C, UINT32_MAX);
    uint32_t rank = 0;
    while (!q.empty()) {
        const uint32_t c = q.top();
        q.pop();
        scc_rank[c] = rank++;
        for (uint32_t i = dag_offsets[c]; i < dag_ends[c]; ++i) {
            if (--indeg[dag[i]] == 0) q.push(dag[i]);
        }
    }

    for (uint32_t v = 0; v < V; ++v) {
        if (!valid_vertex(v)) continue;
        const uint32_t c = scc_of[v];
        topo_index_[v].scc_id = c;
        topo_index_[v].topo_rank = scc_rank[c];
        topo_index_[v].scc_size = scc_size[c];
        topo_index_[v].in_cycle = (scc_size[c] > 1) || self_loop[v];
    }

    log_stream() << "  - Ordered node groups (both strands, a loop counted as one): " << C << "\n";

    if (DEBUG_ENABLED) {
        std::vector<uint32_t> vertices;
        vertices.reserve(V);
        for (uint32_t v = 0; v < V; ++v) {
            if (valid_vertex(v)) vertices.push_back(v);
        }
        std::sort(vertices.begin(), vertices.end(), [&](uint32_t a, uint32_t b) {
            if (topo_index_[a].topo_rank != topo_index_[b].topo_rank) return topo_index_[a].topo_rank < topo_index_[b].topo_rank;
            return a < b;
        });

        for (uint32_t v : vertices) {
            debug_stream()
                << "  - rank=" << topo_index_[v].topo_rank
                << " name=" << vertex_name(Vertex::from_id(v))
                << " scc_id=" << topo_index_[v].scc_id
                << " scc_size=" << topo_index_[v].scc_size
                << " in_cycle=" << static_cast<int>(topo_index_[v].in_cycle)
                << "\n";
        }
    }
}

// Graph order of a vertex; UINT32_MAX out of range or before build_topo_index
uint32_t GfaGraph::vertex_topo_rank(Vertex v) const {
    if (topo_index_.empty()) {
        warning_stream() << "  ! Graph order not computed yet\n";
        return UINT32_MAX;
    }
    return v.id() < topo_index_.size() ? topo_index_[v.id()].topo_rank : UINT32_MAX;
}

// Whether a vertex lies on a cycle
bool GfaGraph::vertex_in_cycle(Vertex v) const {
    if (topo_index_.empty()) {
        warning_stream() << "  ! Graph order not computed yet\n";
        return false;
    }
    return v.id() < topo_index_.size() && topo_index_[v.id()].in_cycle;
}

// Mark tangles as complex: nodes linked to themselves, and dense groups of branching nodes inside biconnected blocks
void GfaGraph::detect_complex_regions(
    uint16_t cx_branch_deg,
    uint16_t cx_hub_deg,
    uint32_t cx_min_nodes,
    uint32_t cx_min_branches,
    bool skip_complement
) {
    stage_stream() << "Finding complex graph regions ...\n";

    if (nodes_.empty()) return;

    const uint32_t node_total = static_cast<uint32_t>(nodes_.size());
    std::vector<std::vector<uint32_t>> adjacent(node_total);
    std::vector<uint8_t> self_loop(node_total, 0);

    for (const GfaArc& arc : arcs_) {
        if (arc.deleted || (skip_complement && arc.complement)) continue;
        const uint32_t from = arc.source.node();
        const uint32_t to = arc.target.node();
        if (nodes_[from].deleted || nodes_[to].deleted) continue;

        if (from == to) {
            self_loop[from] = 1;
        } else {
            adjacent[from].push_back(to);
            adjacent[to].push_back(from);
        }
    }

    for (std::vector<uint32_t>& xs : adjacent) {
        std::sort(xs.begin(), xs.end());
        xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
    }

    auto mark = [&](uint32_t sid, uint64_t& count) {
        if (nodes_[sid].deleted || nodes_[sid].is_complex) return;
        nodes_[sid].is_complex = true;
        ++count;
    };

    uint64_t cycle_nodes = 0;
    uint64_t tangle_blocks = 0;
    uint64_t tangle_nodes = 0;

    for (uint32_t sid = 0; sid < node_total; ++sid) {
        if (self_loop[sid]) mark(sid, cycle_nodes);
    }

    struct DfsFrame { uint32_t node; size_t next; };

    std::vector<uint32_t> discover(node_total, UINT32_MAX);
    std::vector<uint32_t> low(node_total, UINT32_MAX);
    std::vector<uint32_t> parent(node_total, UINT32_MAX);
    std::vector<uint64_t> edge_stack;
    std::vector<DfsFrame> dfs;

    std::vector<uint32_t> block_degree(node_total, 0);
    std::vector<uint32_t> block_stamp(node_total, 0);
    std::vector<uint32_t> block_index(node_total, 0);
    std::vector<uint32_t> block_nodes;
    uint32_t time = 0;
    uint32_t stamp = 0;

    // ------ One biconnected block: its branching groups that are complex, and the simple paths between them ------
    auto emit_block = [&](uint32_t stop_from, uint32_t stop_to) {
        if (++stamp == 0) {
            std::fill(block_stamp.begin(), block_stamp.end(), 0);
            stamp = 1;
        }

        block_nodes.clear();
        uint32_t block_edges = 0;
        while (!edge_stack.empty()) {
            const uint64_t packed = edge_stack.back();
            edge_stack.pop_back();
            const uint32_t a = static_cast<uint32_t>(packed >> 32);
            const uint32_t b = static_cast<uint32_t>(packed);

            if (block_stamp[a] != stamp) {
                block_stamp[a] = stamp;
                block_degree[a] = 0;
                block_nodes.push_back(a);
            }
            if (block_stamp[b] != stamp) {
                block_stamp[b] = stamp;
                block_degree[b] = 0;
                block_nodes.push_back(b);
            }
            ++block_degree[a];
            ++block_degree[b];
            ++block_edges;
            if (a == stop_from && b == stop_to) break;
        }

        for (uint32_t i = 0; i < block_nodes.size(); ++i) block_index[block_nodes[i]] = i;

        const uint32_t n = static_cast<uint32_t>(block_nodes.size());
        std::vector<uint8_t> visited(n, 0);
        std::vector<uint8_t> local_seen(n, 0);
        std::vector<uint32_t> work;
        std::vector<uint32_t> group;
        std::vector<uint32_t> local_nodes;
        std::vector<uint32_t> complex_nodes;
        std::vector<uint8_t> selected(n, 0);
        uint32_t complex_groups = 0;

        for (uint32_t seed = 0; seed < n; ++seed) {
            if (visited[seed] || block_degree[block_nodes[seed]] < cx_branch_deg) continue;

            visited[seed] = 1;
            work.assign(1, seed);
            group.clear();
            bool group_has_hub = false;

            while (!work.empty()) {
                const uint32_t i = work.back();
                work.pop_back();
                group.push_back(i);
                group_has_hub = group_has_hub || block_degree[block_nodes[i]] >= cx_hub_deg;

                for (uint32_t w : adjacent[block_nodes[i]]) {
                    if (block_stamp[w] != stamp) continue;
                    const uint32_t j = block_index[w];
                    if (!visited[j] && block_degree[w] >= cx_branch_deg) {
                        visited[j] = 1;
                        work.push_back(j);
                    }
                }
            }

            local_nodes.clear();
            for (uint32_t i : group) {
                if (!local_seen[i]) {
                    local_seen[i] = 1;
                    local_nodes.push_back(i);
                }
                for (uint32_t w : adjacent[block_nodes[i]]) {
                    if (block_stamp[w] != stamp) continue;
                    const uint32_t j = block_index[w];
                    if (!local_seen[j]) {
                        local_seen[j] = 1;
                        local_nodes.push_back(j);
                    }
                }
            }

            const bool complex_group = group.size() >= cx_min_branches && (group_has_hub || local_nodes.size() >= cx_min_nodes);
            if (complex_group) {
                ++complex_groups;
                for (uint32_t i : group) {
                    selected[i] = 1;
                    complex_nodes.push_back(block_nodes[i]);
                }
            }
            for (uint32_t i : local_nodes) local_seen[i] = 0;
        }

        // Simple paths inside the tangle join it; arms that touch the complex core at one end only do not
        std::vector<uint8_t> simple_seen(n, 0);
        std::vector<uint8_t> touch_seen(n, 0);
        std::vector<uint32_t> touches;
        for (uint32_t seed = 0; seed < n; ++seed) {
            if (simple_seen[seed] || block_degree[block_nodes[seed]] >= cx_branch_deg) continue;

            simple_seen[seed] = 1;
            work.assign(1, seed);
            group.clear();
            touches.clear();

            while (!work.empty()) {
                const uint32_t i = work.back();
                work.pop_back();
                group.push_back(i);

                for (uint32_t w : adjacent[block_nodes[i]]) {
                    if (block_stamp[w] != stamp) continue;
                    const uint32_t j = block_index[w];
                    if (block_degree[w] < cx_branch_deg) {
                        if (!simple_seen[j]) {
                            simple_seen[j] = 1;
                            work.push_back(j);
                        }
                    } else if (selected[j] && !touch_seen[j]) {
                        touch_seen[j] = 1;
                        touches.push_back(j);
                    }
                }
            }

            if (touches.size() >= 2) {
                for (uint32_t i : group) {
                    selected[i] = 1;
                    complex_nodes.push_back(block_nodes[i]);
                }
            }
            for (uint32_t i : touches) touch_seen[i] = 0;
        }

        const bool complex = !complex_nodes.empty();

        if (DEBUG_ENABLED) {
            std::vector<uint32_t> boundaries;
            for (uint32_t v : block_nodes) {
                for (uint32_t w : adjacent[v]) {
                    if (block_stamp[w] != stamp) {
                        boundaries.push_back(v);
                        break;
                    }
                }
            }
            std::sort(boundaries.begin(), boundaries.end());

            std::ostringstream line;
            line << "  - Block boundary=";
            if (boundaries.empty()) {
                line << '-';
            } else {
                for (size_t i = 0; i < boundaries.size(); ++i) {
                    if (i) line << ',';
                    line << nodes_[boundaries[i]].name;
                }
            }
            const double average_degree = block_nodes.empty() ? 0.0 : 2.0 * static_cast<double>(block_edges) / block_nodes.size();
            line << " complex=" << (complex ? "yes" : "no")
                 << " complex_nodes=" << complex_nodes.size()
                 << " avg_degree=" << std::fixed << std::setprecision(2) << average_degree << '\n';
            debug_stream() << line.str();
        }

        if (complex) {
            tangle_blocks += complex_groups;
            for (uint32_t sid : complex_nodes) mark(sid, tangle_nodes);
        }
    };

    // ------ Biconnected blocks (iterative DFS over the undirected node graph) ------
    for (uint32_t root = 0; root < node_total; ++root) {
        if (nodes_[root].deleted || discover[root] != UINT32_MAX) continue;
        discover[root] = low[root] = time++;
        dfs.push_back({root, 0});

        while (!dfs.empty()) {
            DfsFrame& frame = dfs.back();
            const uint32_t u = frame.node;
            if (frame.next < adjacent[u].size()) {
                const uint32_t v = adjacent[u][frame.next++];
                if (discover[v] == UINT32_MAX) {
                    parent[v] = u;
                    edge_stack.push_back((static_cast<uint64_t>(u) << 32) | v);
                    discover[v] = low[v] = time++;
                    dfs.push_back({v, 0});
                } else if (v != parent[u] && discover[v] < discover[u]) {
                    low[u] = std::min(low[u], discover[v]);
                    edge_stack.push_back((static_cast<uint64_t>(u) << 32) | v);
                }
                continue;
            }

            dfs.pop_back();
            const uint32_t p = parent[u];
            if (p == UINT32_MAX) continue;
            low[p] = std::min(low[p], low[u]);
            if (low[u] >= discover[p]) emit_block(p, u);
        }
    }

    uint64_t total = 0;
    for (const GfaNode& n : nodes_) {
        if (!n.deleted && n.is_complex) {
            ++total;
            log_stream() << "  - Complex node: " << n.name << " (" << n.length << " bp)\n";
        }
    }

    log_stream() << "  - Nodes linked to themselves: " << cycle_nodes << "\n";
    log_stream() << "  - Tangled regions: " << tangle_blocks << "\n";
    log_stream() << "  - Nodes in tangled regions: " << tangle_nodes << "\n";
    log_stream() << "  - Complex nodes: " << total << "\n";
}

// Mark the given live nodes complex
void GfaGraph::mark_nodes_complex(const std::vector<NodeId>& nodes) {
    stage_stream() << "Marking nodes as complex ...\n";

    size_t marked = 0;
    for (NodeId node : nodes) {
        if (node >= nodes_.size() || nodes_[node].deleted || nodes_[node].is_complex) continue;
        nodes_[node].is_complex = true;
        ++marked;
    }

    log_stream() << "  - Nodes marked as complex: " << marked << "\n";
}


// ======== Samples ========

// Id of a sample name (S line SN tags and -n/--name), added when new; "" has none
uint32_t GfaGraph::SN_id_or_add_(const std::string& name) {
    if (name.empty()) return UINT32_MAX;

    auto it = sample_name_to_id_.find(name);
    if (it != sample_name_to_id_.end()) return it->second;

    const uint32_t id = static_cast<uint32_t>(sample_id_to_name_.size());
    sample_id_to_name_.push_back(name);
    sample_name_to_id_.emplace(name, id);
    return id;
}

// Sorted unique sample ids of a comma-separated SN value
std::vector<uint32_t> GfaGraph::parse_sample_csv_(std::string_view csv) {
    std::vector<uint32_t> ids;
    for (size_t beg = 0; beg < csv.size();) {
        size_t end = csv.find(',', beg);
        if (end == std::string_view::npos) end = csv.size();
        if (end > beg) {
            const uint32_t id = SN_id_or_add_(std::string(csv.substr(beg, end - beg)));
            if (id != UINT32_MAX) ids.push_back(id);
        }
        beg = end + 1;
    }

    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    return ids;
}

// Sample names of ids, comma-separated (the SN value)
std::string GfaGraph::sample_ids_to_csv_(const std::vector<uint32_t>& ids) const {
    std::string out;
    for (uint32_t id : ids) {
        if (id >= sample_id_to_name_.size()) continue;
        if (!out.empty()) out.push_back(',');
        out += sample_id_to_name_[id];
    }
    return out;
}

// Union of two sorted sample id lists, kept in dst
void GfaGraph::merge_sample_ids_into(std::vector<uint32_t>& dst, const std::vector<uint32_t>& src) {
    if (src.empty()) return;
    if (dst.empty()) {
        dst = src;
        return;
    }

    std::vector<uint32_t> merged;
    merged.reserve(dst.size() + src.size());
    std::set_union(dst.begin(), dst.end(), src.begin(), src.end(), std::back_inserter(merged));
    dst.swap(merged);
}

// Union of the VCF tags (VT, VI) of two tag sets, kept sorted in dst
void GfaGraph::merge_variant_tags_into(GfaAux& dst, const GfaAux& src) {
    auto merge_one = [&](const char tag[2]) {
        std::vector<std::string> values;
        auto collect = [&](const std::vector<uint8_t>& aux) {
            const uint8_t* ptr = GfaAuxParser::find_aux_tag(aux, tag);
            if (!ptr || *ptr != 'Z') return;
            const std::string_view csv(reinterpret_cast<const char*>(ptr + 1));
            for (size_t beg = 0; beg < csv.size();) {
                size_t end = csv.find(',', beg);
                if (end == std::string_view::npos) end = csv.size();
                if (end > beg) values.emplace_back(csv.substr(beg, end - beg));
                beg = end + 1;
            }
        };

        collect(dst.aux_data);
        collect(src.aux_data);
        if (values.empty()) return;
        std::sort(values.begin(), values.end());
        values.erase(std::unique(values.begin(), values.end()), values.end());

        const uint8_t* old = GfaAuxParser::find_aux_tag(dst.aux_data, tag);
        if (old) GfaAuxParser::delete_aux_tag(dst.aux_data, old);
        std::string csv = values.front();
        for (size_t i = 1; i < values.size(); ++i) csv += "," + values[i];
        GfaAuxParser::append_str_tag(dst.aux_data, tag, csv);
    };

    merge_one("VT");
    merge_one("VI");
}

// Whether two nodes share a sample (true when either has none)
bool GfaGraph::intersect_node_sample(NodeId a, NodeId b) const {
    if (a >= nodes_.size() || b >= nodes_.size()) return true;
    const auto& sa = nodes_[a].sample_ids;
    const auto& sb = nodes_[b].sample_ids;
    if (sa.empty() || sb.empty()) return true;
    return sample_ids_intersect(sa, sb);
}

// Whether two nodes have the same samples (true when either has none)
bool GfaGraph::same_node_sample(NodeId a, NodeId b) const {
    if (a >= nodes_.size() || b >= nodes_.size()) return true;
    const auto& sa = nodes_[a].sample_ids;
    const auto& sb = nodes_[b].sample_ids;
    return sa.empty() || sb.empty() || sa == sb;
}


// ======== Save ========

// GFA header lines: version, program, command line, then a comment for each tag the file uses
std::string gfa_header(const std::string& command_line, std::initializer_list<GfaTagNote> tags) {
    std::string header = "H\tVN:Z:1.0\nH\tTS:Z:liftasm\n";
    if (!command_line.empty()) {
        std::string command = command_line;
        std::replace_if(command.begin(), command.end(), [](char c) { return c == '\t' || c == '\n' || c == '\r'; }, ' ');
        header += "H\tCL:Z:" + command + '\n';
    }
    header += "H\tCO:Z:Tags by line type; positions are 0-based, intervals half-open\n";
    for (const GfaTagNote& note : tags) header += std::string("H\tCO:Z:  ") + note.line + "  " + note.tag + "  " + note.meaning + '\n';
    return header;
}

// The header of a graph file: the node tags and the contig cuts on P lines
std::string GfaGraph::graph_header_(const std::string& command_line) {
    return gfa_header(command_line, {
        {"S", "LN:i", "node length (bp)"},
        {"S", "SN:Z", "samples, or sample haplotypes, that carry the node"},
        {"S", "CX:i", "1 for a node of a complex region, left unmerged"},
        {"S", "VT:Z", "VCF allele category from INFO/MT (augment)"},
        {"S", "VI:Z", "VCF variant ID (augment)"},
        {"P", "TB:i", "bp cut off the start of the contig; the path starts at contig base TB"},
        {"P", "TE:i", "bp cut off the end of the contig; the path ends TE bp before the contig end"},
        {"P", "OC:Z", "the original contig, when the path is named otherwise: moved to the other haplotype (h?mv) or cut out as a misassembly (h?ms)"},
        {"P", "CE:Z", "stretches of the original contig replaced by other sequence (collapsed tandem-repeat bubbles, msfix), as start-end:bp put in, 0-based half-open"},
        {"P", "UT:Z", "the sample's unitig at each stretch of the original contig (shared reads; the longest by LN where unitigs overlap), as unitig:start-end, 0-based half-open"},
    }) + "H\tCO:Z:Other tags are copied from the input GFA\n";
}

// Write the graph as GFA: S and L lines, and P and A lines when asked
void GfaGraph::save_to_disk(
    const std::string& filename,
    bool write_paths,
    bool write_align,
    bool write_seq,
    const std::string& command_line
) const {
    SAVE saver(filename, threads_);
    saver.save(graph_header_(command_line));
    for (const GfaNode& node : nodes_) {
        if (!node.deleted) write_node_line_(saver, node, write_seq);
    }
    for (const GfaArc& arc : arcs_) {
        if (!arc.deleted && !arc.complement) write_link_line_(saver, arc);
    }
    if (write_paths) {
        for (const GfaPath& path : paths_) write_path_line_(saver, path);
    }
    if (write_align) {
        for (const GfaAlignment& alignment : alignments_) write_alignment_line_(saver, alignment);
    }
}

// S line; the sequence goes to the file without a copy
void GfaGraph::write_node_line_(SAVE& saver, const GfaNode& node, bool write_seq) const {
    std::string line = "S\t" + node.name + '\t';
    if (node.sequence.empty() || node.sequence == "*" || !write_seq) {
        line += '*';
    } else {
        saver.save(line);
        saver.save(node.sequence);
        line.clear();
    }
    line += "\tLN:i:" + std::to_string(node.length);
    const std::string sn = sample_ids_to_csv_(node.sample_ids);
    if (!sn.empty()) line += "\tSN:Z:" + sn;
    if (node.is_complex) line += "\tCX:i:1";
    line += GfaAuxParser::write_aux_as_text(node.aux.aux_data);
    line += '\n';
    saver.save(line);
}

// L line of an arc and its link tags
void GfaGraph::write_link_line_(SAVE& saver, const GfaArc& arc) const {
    std::string line = "L\t" + nodes_[arc.source.node()].name + '\t' + arc.source.strand() + '\t'
        + nodes_[arc.target.node()].name + '\t' + arc.target.strand() + '\t' + format_overlap_field(arc.ov, arc.ow);
    line += GfaAuxParser::write_aux_as_text(link_aux_[arc.link_id].aux_data);
    line += '\n';
    saver.save(line);
}

// P line with its contig cuts (TB, TE) and origin (OC, CE, UT)
void GfaGraph::write_path_line_(SAVE& saver, const GfaPath& path) const {
    std::string line = "P\t" + path.name + '\t';
    for (size_t i = 0; i < path.vertices.size(); ++i) {
        if (i) line += ',';
        line += nodes_[path.vertices[i].node()].name;
        line += path.vertices[i].strand();
    }
    line += "\t*";
    if (path.trimmed_bp) line += "\tTB:i:" + std::to_string(path.trimmed_bp);
    if (path.trimmed_end_bp) line += "\tTE:i:" + std::to_string(path.trimmed_end_bp);
    if (!path.contig.empty()) line += "\tOC:Z:" + path.contig;
    if (!path.contig_edits.empty()) line += "\tCE:Z:" + format_contig_edits(path.contig_edits);
    if (!path.utg_blocks.empty()) line += "\tUT:Z:" + format_utg_blocks(path.utg_blocks);
    line += '\n';
    saver.save(line);
}

// A line
void GfaGraph::write_alignment_line_(SAVE& saver, const GfaAlignment& alignment) const {
    std::string line = "A\t" + nodes_[alignment.unitig_node_id].name + '\t' + std::to_string(alignment.position_on_unitig)
        + '\t' + (alignment.read_is_rev ? '-' : '+') + '\t' + alignment.read_name
        + '\t' + std::to_string(alignment.read_start_pos) + '\t' + std::to_string(alignment.read_end_pos);
    if (!alignment.optional_tags.empty()) line += '\t' + alignment.optional_tags;
    line += '\n';
    saver.save(line);
}
