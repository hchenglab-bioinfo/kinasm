#pragma once

#include <array>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "CommandOptions.hpp"
#include "gfa_bubble_types.hpp"

namespace GfaBubble {

/* ================================================================================================================
 *                                       BUBBLE ANNOTATION START
 * ================================================================================================================ */
// MT of REF and each ALT: mosaic, germline or . by the share of samples (tissue mode, with TF), denovo, germline or . against each child haplotype's parent (trio mode)
class BubbleAnnotation {
public:
    BubbleAnnotation(
        const std::vector<std::string>& sample_names,
        const BubbleOpts& params,
        const std::unordered_map<std::string, std::string>& child_parents
    );

    std::string header() const;            // VCF INFO lines of MT, and of TF in tissue mode
    const char* marked_type() const;       // the type a record is counted for: mosaic or denovo
    bool uses_sequence() const;            // trio mode reads the contig bases around each record
    bool writes_mt() const;                // tissue or trio mode

    // MT (and TF) and the marked flag of the records of one reference contig, sorted by position; sequence: its bases from position offset + 1 on
    void annotate(std::span<VcfRecord> records, std::string_view sequence, uint64_t offset) const;
    // After the selection: an allele stays denovo only while a child call that made it denovo is written in the record, else it is germline or .
    void clear_unwritten_denovo(VcfRecord& record) const;

private:
    enum class Mode : uint8_t { none, tissue, trio };

    struct ChildHaplotype {
        uint32_t column{0};
        std::array<uint32_t, 2> parent_columns{};  // hap1 and hap2 columns of its parent
    };

    // The records of one reference contig, sorted by position, and its bases from position offset + 1 on
    struct ContigRecords {
        std::span<VcfRecord> records;
        std::string_view sequence;
        uint64_t offset{0};
        std::vector<std::pair<uint32_t, uint32_t>> ends;  // END and index of each record, by END; trio mode
    };

    bool annotate_record_(const ContigRecords& contig, size_t index) const;
    static bool parent_spells_child_(const ContigRecords& contig, size_t index, uint32_t child_column, size_t allele, uint32_t parent_column);
    static std::pair<uint64_t, uint64_t> find_slide_span_(const ContigRecords& contig, const VcfRecord& record, std::string_view allele);
    bool alleles_differ_in_repeat_(const ContigRecords& contig, const VcfRecord& record, size_t child_allele, size_t parent_allele) const;
    static std::vector<size_t> parse_gt_(std::string_view gt);
    static std::string join_types_(const std::vector<std::string>& types);
    static std::string sample_name_(std::string_view haplotype);
    static std::string format_frequency_(double value);

    Mode mode_{Mode::none};
    double mosaic_freq_{0};
    uint32_t repeat_mask_min_len_{0};
    uint32_t repeat_mask_max_period_{0};
    uint32_t repeat_mask_max_mismatch_{0};
    std::vector<uint32_t> column_samples_;  // GT column -> sample; the hap1 and hap2 columns of a sample share one
    uint32_t sample_count_{0};
    std::vector<ChildHaplotype> children_;  // child haplotypes in column order
    std::string parent_text_;               // "<child>.hap1 is from <parent>, <child>.hap2 from <parent>" for the header
};
/* ================================================================================================================
 *                                        BUBBLE ANNOTATION END
 * ================================================================================================================ */

} // namespace GfaBubble
