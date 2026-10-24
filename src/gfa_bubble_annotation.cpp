#include "../include/gfa_bubble_annotation.hpp"
#include "../include/gfa_ctg_collapser.hpp"

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <tuple>

namespace GfaBubble {

BubbleAnnotation::BubbleAnnotation(
    const std::vector<std::string>& sample_names,
    const BubbleOpts& params,
    const std::unordered_map<std::string, std::string>& child_parents
) : mode_(!child_parents.empty() ? Mode::trio : params.mosaic_freq > 0 ? Mode::tissue : Mode::none), mosaic_freq_(params.mosaic_freq),
    repeat_mask_min_len_(params.repeat_mask_min_len), repeat_mask_max_period_(params.repeat_mask_max_period), repeat_mask_max_mismatch_(params.repeat_mask_max_mismatch)
{
    std::unordered_map<std::string, uint32_t> samples;
    std::unordered_map<std::string, uint32_t> columns;
    for (uint32_t column = 0; column < sample_names.size(); ++column) {
        const auto [it, inserted] = samples.emplace(sample_name_(sample_names[column]), sample_count_);
        column_samples_.push_back(it->second);
        if (inserted) ++sample_count_;
        columns.emplace(sample_names[column], column);
    }

    for (uint32_t column = 0; column < sample_names.size(); ++column) {
        const auto parent = child_parents.find(sample_names[column]);
        if (parent == child_parents.end()) continue;
        children_.push_back({column, {columns.at(parent->second + ".hap1"), columns.at(parent->second + ".hap2")}});
        parent_text_ += (parent_text_.empty() ? "" : ", ") + sample_names[column] + (parent_text_.empty() ? " is from " : " from ") + parent->second;
    }
}

std::string BubbleAnnotation::header() const
{
    std::ostringstream out;
    if (mode_ == Mode::tissue) {
        out << "##INFO=<ID=MT,Number=R,Type=String,Description=\"Mutation type of each allele: mosaic (TF <= " << mosaic_freq_ << "), germline or .\">\n";
        out << "##INFO=<ID=TF,Number=R,Type=Float,Description=\"Fraction of samples carrying each allele\">\n";
    } else if (mode_ == Mode::trio) {
        out << "##INFO=<ID=MT,Number=R,Type=String,Description=\"Mutation type of each allele: denovo (in a child haplotype, not its parent), germline or .; " << parent_text_ << "\">\n";
    }
    return out.str();
}

const char* BubbleAnnotation::marked_type() const
{
    return mode_ == Mode::trio ? "denovo" : "mosaic";
}

bool BubbleAnnotation::uses_sequence() const
{
    return mode_ == Mode::trio;
}

bool BubbleAnnotation::writes_mt() const
{
    return mode_ != Mode::none;
}

void BubbleAnnotation::annotate(std::span<VcfRecord> records, std::string_view sequence, uint64_t offset) const
{
    if (mode_ == Mode::none) return;
    ContigRecords contig{records, sequence, offset, {}};
    if (mode_ == Mode::trio) {
        contig.ends.reserve(records.size());
        for (uint32_t i = 0; i < records.size(); ++i) contig.ends.emplace_back(records[i].end, i);
        std::sort(contig.ends.begin(), contig.ends.end());
    }
    for (size_t i = 0; i < records.size(); ++i) records[i].marked = annotate_record_(contig, i);
}

// MT (and TF) of one record from the alleles of its GT columns; true when an allele is mosaic or denovo
bool BubbleAnnotation::annotate_record_(const ContigRecords& contig, size_t index) const
{
    VcfRecord& record = contig.records[index];
    if (record.alt.empty() || record.alt == ".") {
        record.mt = ".";
        if (mode_ == Mode::tissue) record.tf = ".";
        return false;
    }

    // ------------------------------------------------ Alleles of each GT column ------------------------------------------------
    const size_t allele_count = 2 + std::count(record.alt.begin(), record.alt.end(), ',');
    const size_t columns = column_samples_.size();
    std::vector<uint8_t> carries(columns * allele_count, 0);
    std::vector<uint8_t> called(columns, 0);
    std::vector<int32_t> single(columns, -1);
    for (size_t column = 0; column < columns; ++column) {
        const std::vector<size_t> alleles = parse_gt_(record.sample_gt_tokens[column]);
        if (alleles.empty()) continue;
        called[column] = 1;
        for (size_t allele : alleles) carries[column * allele_count + allele] = 1;
        if (alleles.size() == 1) single[column] = static_cast<int32_t>(alleles[0]);
    }

    std::vector<std::string> types(allele_count, ".");
    bool marked = false;
    if (mode_ == Mode::tissue) {
        // ------------------------------------------------ Tissue mode ------------------------------------------------
        std::vector<uint8_t> sample_called(sample_count_, 0);
        std::vector<uint8_t> sample_carries(static_cast<size_t>(sample_count_) * allele_count, 0);
        for (size_t column = 0; column < columns; ++column) {
            if (!called[column]) continue;
            const uint32_t sample = column_samples_[column];
            sample_called[sample] = 1;
            for (size_t allele = 0; allele < allele_count; ++allele) sample_carries[sample * allele_count + allele] |= carries[column * allele_count + allele];
        }
        const uint32_t called_samples = std::accumulate(sample_called.begin(), sample_called.end(), uint32_t(0));
        if (called_samples == 0) {
            record.mt = ".";
            record.tf = ".";
            return false;
        }
        constexpr double epsilon = 1e-12;
        for (size_t allele = 0; allele < allele_count; ++allele) {
            uint32_t carriers = 0;
            for (uint32_t sample = 0; sample < sample_count_; ++sample) carriers += sample_carries[sample * allele_count + allele];
            const double frequency = static_cast<double>(carriers) / called_samples;
            record.tf += (allele ? "," : "") + format_frequency_(frequency);
            if (carriers == 0) continue;
            types[allele] = frequency <= mosaic_freq_ + epsilon ? "mosaic" : "germline";
            marked |= types[allele] == "mosaic";
        }
    } else {
        // ------------------------------------------------ Trio mode ------------------------------------------------
        std::vector<uint8_t> germline(allele_count, 0);
        for (const ChildHaplotype& child : children_) {
            const auto [hap1, hap2] = child.parent_columns;
            const auto parent_carries = [&](size_t allele) { return carries[hap1 * allele_count + allele] || carries[hap2 * allele_count + allele]; };
            for (size_t allele = 0; allele < allele_count; ++allele) germline[allele] |= carries[child.column * allele_count + allele] && parent_carries(allele);
            const int32_t allele = single[child.column];
            if (allele < 0 || !called[hap1] || !called[hap2] || parent_carries(allele)) continue;
            bool repeat = false;
            for (size_t other = 0; other < allele_count && !repeat; ++other) repeat = parent_carries(other) && alleles_differ_in_repeat_(contig, record, allele, other);
            if (repeat) continue;
            if (parent_spells_child_(contig, index, child.column, allele, hap1)) continue;
            if (parent_spells_child_(contig, index, child.column, allele, hap2)) continue;
            record.denovo_calls.emplace_back(child.column, static_cast<uint32_t>(allele));
        }
        marked = !record.denovo_calls.empty();
        for (uint32_t allele = 0; allele < allele_count; ++allele) {
            if (!germline[allele]) continue;
            types[allele] = "germline";
            if (marked) record.germline_alleles.push_back(allele);
        }
        for (const auto& call : record.denovo_calls) types[call.second] = "denovo";
    }

    record.mt = join_types_(types);
    return marked;
}

void BubbleAnnotation::clear_unwritten_denovo(VcfRecord& record) const
{
    if (record.denovo_calls.empty()) return;
    std::vector<std::string> types(2 + std::count(record.alt.begin(), record.alt.end(), ','), ".");
    for (uint32_t allele : record.germline_alleles) types[allele] = "germline";
    record.marked = false;
    for (const auto& [column, allele] : record.denovo_calls) {
        if (record.sample_gt_tokens[column] == ".") continue;
        types[allele] = "denovo";
        record.marked = true;
    }
    record.mt = join_types_(types);
}

// MT text: the types joined by commas, or a single . when every allele is .
std::string BubbleAnnotation::join_types_(const std::vector<std::string>& types)
{
    if (std::all_of(types.begin(), types.end(), [](const std::string& type) { return type == "."; })) return ".";
    std::string mt = types[0];
    for (size_t allele = 1; allele < types.size(); ++allele) mt += "," + types[allele];
    return mt;
}

// The parent column spells the child's sequence over the window where the record's changes can slide, widened over the records next to it
bool BubbleAnnotation::parent_spells_child_(const ContigRecords& contig, size_t index, uint32_t child_column, size_t allele, uint32_t parent_column)
{
    const std::span<VcfRecord> records = contig.records;
    const std::string_view sequence = contig.sequence;
    const uint64_t offset = contig.offset;
    const VcfRecord& record = records[index];
    const std::vector<size_t> parent_alleles = parse_gt_(record.sample_gt_tokens[parent_column]);

    // ------------------------------------------------ Window ------------------------------------------------
    const uint64_t start = record.pos - 1;
    const uint64_t stop = record.end;
    auto [lo, hi] = find_slide_span_(contig, record, record.allele(allele));
    lo = std::min(lo, start);
    hi = std::max(hi, stop);
    for (size_t parent_allele : parent_alleles) {
        const auto [l, h] = find_slide_span_(contig, record, record.allele(parent_allele));
        lo = std::min(lo, l);
        hi = std::max(hi, h);
    }
    std::vector<size_t> around;
    const auto first_end = std::lower_bound(contig.ends.begin(), contig.ends.end(), std::make_pair(static_cast<uint32_t>(lo), uint32_t(0)));
    for (auto it = first_end; it != contig.ends.end() && it->first <= start; ++it) around.push_back(it->second);
    for (size_t j = index + 1; j < records.size() && records[j].pos - 1 <= hi; ++j) {
        if (records[j].pos - 1 >= stop) around.push_back(j);
    }
    std::sort(around.begin(), around.end(), [&](size_t a, size_t b) {
        return std::tie(records[a].bubble_pos, records[b].bubble_end, a) < std::tie(records[b].bubble_pos, records[a].bubble_end, b);
    });
    for (size_t j : around) {
        lo = std::min<uint64_t>(lo, records[j].pos - 1);
        hi = std::max<uint64_t>(hi, records[j].end);
    }

    // ------------------------------------------------ Sequences of the two columns over the window ------------------------------------------------
    const auto spell = [&](uint32_t column, size_t own_allele) {
        std::vector<std::pair<const VcfRecord*, size_t>> taken{{&record, own_allele}};
        for (size_t j : around) {
            const VcfRecord& other = records[j];
            const std::vector<size_t> alleles = parse_gt_(other.sample_gt_tokens[column]);
            if (alleles.size() != 1) continue;
            const bool skip = std::any_of(taken.begin(), taken.end(), [&](const auto& t) {
                const auto& [call, call_allele] = t;
                return (other.bubble_pos < call->bubble_end && call->bubble_pos < other.bubble_end)
                    || other.same_change_after(*call, call_allele, alleles[0]) || call->same_change_after(other, alleles[0], call_allele);
            });
            if (!skip) taken.emplace_back(&other, alleles[0]);
        }
        std::sort(taken.begin(), taken.end(), [](const auto& a, const auto& b) { return a.first->pos < b.first->pos; });
        std::string out;
        uint64_t at = lo;
        for (const auto& [call, call_allele] : taken) {
            out.append(sequence.substr(at - offset, call->pos - 1 - at));
            out.append(call->allele(call_allele));
            at = call->end;
        }
        out.append(sequence.substr(at - offset, hi - at));
        return out;
    };
    const std::string child = spell(child_column, allele);
    return std::any_of(parent_alleles.begin(), parent_alleles.end(), [&](size_t parent_allele) { return spell(parent_column, parent_allele) == child; });
}

// Where the difference between REF and an allele can lie on the contig (0-based, end exclusive): a pure insertion or deletion slides through the repeat around it
std::pair<uint64_t, uint64_t> BubbleAnnotation::find_slide_span_(const ContigRecords& contig, const VcfRecord& record, std::string_view allele)
{
    const std::string_view sequence = contig.sequence;
    const uint64_t offset = contig.offset;
    const std::string_view ref = record.ref;
    size_t head = 0;
    while (head < ref.size() && head < allele.size() && ref[head] == allele[head]) ++head;
    size_t tail = 0;
    while (tail < ref.size() - head && tail < allele.size() - head && ref[ref.size() - 1 - tail] == allele[allele.size() - 1 - tail]) ++tail;
    uint64_t lo = record.pos - 1 - offset + head;
    uint64_t hi = record.pos - 1 - offset + ref.size() - tail;
    const std::string_view inserted = allele.substr(head, allele.size() - head - tail);

    if (lo == hi && !inserted.empty()) {
        std::string unit(inserted);
        for (uint64_t at = lo; at > 0 && sequence[at - 1] == unit.back(); --at) {
            std::rotate(unit.begin(), unit.end() - 1, unit.end());
            lo = at - 1;
        }
        unit = inserted;
        for (uint64_t at = hi; at < sequence.size() && sequence[at] == unit.front(); ++at) {
            std::rotate(unit.begin(), unit.begin() + 1, unit.end());
            hi = at + 1;
        }
    } else if (inserted.empty() && hi > lo) {
        for (uint64_t a = lo, b = hi; a > 0 && sequence[a - 1] == sequence[b - 1]; --a, --b) lo = a - 1;
        for (uint64_t a = record.pos - 1 - offset + head, b = hi; b < sequence.size() && sequence[a] == sequence[b]; ++a, ++b) hi = b + 1;
    }
    return {lo + offset, hi + offset};
}

// The child's and a parent's allele differ only inside one tandem repeat of the longer sequence, or of either when they have the same length or the longer only adds copies of the bases next to it
bool BubbleAnnotation::alleles_differ_in_repeat_(const ContigRecords& contig, const VcfRecord& record, size_t child_allele, size_t parent_allele) const
{
    const uint64_t start = record.pos - 1 - contig.offset;
    const uint64_t stop = record.end - contig.offset;
    for (uint64_t flank = repeat_mask_min_len_;; flank *= 2) {
        const std::string_view left = contig.sequence.substr(start - std::min(start, flank), std::min(start, flank));
        const std::string_view right = contig.sequence.substr(stop, flank);
        const std::string a = std::string(left).append(record.allele(child_allele)).append(right);
        const std::string b = std::string(left).append(record.allele(parent_allele)).append(right);
        const size_t shorter = std::min(a.size(), b.size());
        size_t prefix = 0;
        size_t suffix = 0;
        while (prefix < shorter && a[prefix] == b[prefix]) ++prefix;
        while (suffix < shorter && a[a.size() - 1 - suffix] == b[b.size() - 1 - suffix]) ++suffix;
        const size_t head = std::min(prefix, shorter - suffix);
        const size_t tail = std::min(suffix, shorter - prefix);
        if ((head < repeat_mask_min_len_ && left.size() < start) || (tail < repeat_mask_min_len_ && right.size() < contig.sequence.size() - stop)) continue;

        const auto in_repeat = [&](const std::string& sequence) {
            const std::vector<uint64_t> mask = build_tandem_repeat_mask(sequence, repeat_mask_min_len_, repeat_mask_max_period_, repeat_mask_max_mismatch_);
            return range_is_repeat(mask, static_cast<uint32_t>(head), static_cast<uint32_t>(sequence.size() - tail));
        };
        if (a.size() != b.size() && prefix + suffix < std::max(a.size(), b.size())) return in_repeat(a.size() > b.size() ? a : b);
        return in_repeat(a) || in_repeat(b);
    }
}

// Allele indices of a GT column: none for ., one for a call, several for a/b
std::vector<size_t> BubbleAnnotation::parse_gt_(std::string_view gt)
{
    std::vector<size_t> alleles;
    if (gt == ".") return alleles;
    for (size_t i = 0; i < gt.size(); ++i) {
        size_t allele = 0;
        while (i < gt.size() && std::isdigit(static_cast<unsigned char>(gt[i]))) allele = allele * 10 + static_cast<size_t>(gt[i++] - '0');
        alleles.push_back(allele);
    }
    return alleles;
}

std::string BubbleAnnotation::sample_name_(std::string_view haplotype)
{
    if (haplotype.ends_with(".hap1") || haplotype.ends_with(".hap2")) haplotype.remove_suffix(5);
    return std::string(haplotype);
}

std::string BubbleAnnotation::format_frequency_(double value)
{
    std::ostringstream out;
    out << std::fixed << std::setprecision(2) << value;
    return out.str();
}

} // namespace GfaBubble
