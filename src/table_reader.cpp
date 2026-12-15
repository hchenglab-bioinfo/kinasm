#include "table_reader.hpp"
#include "gfa_name_check.hpp"

#include <array>
#include <cctype>
#include <set>
#include <sstream>
#include <utility>

namespace table_reader {

namespace {

enum class Role : uint8_t { none, pat, mat, child };

const std::array<std::vector<std::string>, 3> ROLE_WORDS{{
    {"pat", "p", "paternal", "father", "dad", "daddy", "papa", "sire"},
    {"mat", "m", "maternal", "mother", "mom", "mum", "mommy", "mama", "dam"},
    {"child", "c", "kid", "son", "daughter", "proband", "progeny"}}};
const std::vector<std::pair<std::string, std::string>> REFUSED_ROLES{
    {"f", "father or female?"}, {"offspring", "a child's offspring go in the --offspring table of kinasm denovo"},
    {"parent", "pat or mat?"}, {"sib", "every child of pat and mat is a child"}};
const std::vector<std::string> RESERVED_NAMES{"primary", "all", "msreads", "coasm", "msfix", "gapfill", "denovo"};
const std::vector<std::string> NUMBERED_NAMES{"coasm", "iter"};  // reserved when followed by digits

Role parse_role(const std::string& table, const std::string& sample, const std::string& cell) {
    std::string word = cell == "." ? std::string() : cell;
    for (char& c : word) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (word.empty()) return Role::none;
    for (size_t k = 0; k < ROLE_WORDS.size(); ++k) {
        if (std::count(ROLE_WORDS[k].begin(), ROLE_WORDS[k].end(), word)) return static_cast<Role>(k + 1);
    }
    std::string accepted;
    for (const std::vector<std::string>& words : ROLE_WORDS) {
        accepted += (accepted.empty() ? "" : "; ") + words[0] + ":";
        for (const std::string& w : words) accepted += " " + w;
    }
    const auto refused = std::find_if(REFUSED_ROLES.begin(), REFUSED_ROLES.end(), [&](const auto& item) { return item.first == word; });
    exit_error(table + ": " + sample + ": role " + cell + (refused == REFUSED_ROLES.end() ? " is unknown" : " is not taken (" + refused->second + ")") + "; roles are " + accepted + "; . for none", Exit::input);
}

bool is_digits(const std::string& text) {
    return !text.empty() && std::all_of(text.begin(), text.end(), [](unsigned char c) { return std::isdigit(c); });
}

}  // namespace

// ------ Family ------

bool Family::has(const std::string& name) const {
    return has_roles() && (name == pat || name == mat || std::count(children.begin(), children.end(), name));
}

std::string Family::format_roles() const {
    if (!has_roles()) return {};
    std::vector<std::string> sorted(children);
    std::sort(sorted.begin(), sorted.end());
    std::string text = "pat=" + pat + ",mat=" + mat + ",children=";
    for (size_t k = 0; k < sorted.size(); ++k) text += (k ? "," : "") + sorted[k];
    return text;
}

// ------ Tables ------

std::vector<std::string> split_fields(const std::string& line, bool tabs) {
    std::vector<std::string> fields;
    if (!tabs) {
        std::istringstream in(line);
        for (std::string field; in >> field;) fields.push_back(std::move(field));
        return fields;
    }
    if (line.find_first_not_of(" \t\r") == std::string::npos) return fields;
    size_t begin = 0;
    for (size_t end = 0; end != std::string::npos; begin = end + 1) {
        end = line.find('\t', begin);
        const std::string cell = line.substr(begin, end == std::string::npos ? std::string::npos : end - begin);
        const size_t first = cell.find_first_not_of(" \r"), last = cell.find_last_not_of(" \r");
        fields.push_back(first == std::string::npos ? "." : cell.substr(first, last - first + 1));
    }
    return fields;
}

std::string read_sample_name(const std::string& cell, const std::string& table) {
    if (cell == ".") exit_error(table + ": a row has no sample name", Exit::input);
    const std::string name = gfa_name_check::normalize_name(cell);
    const auto numbered = [&](const std::string& word) { return name.starts_with(word) && is_digits(name.substr(word.size())); };
    if (!std::all_of(name.begin(), name.end(), [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; })) exit_error(table + ": " + cell + ": use letters, digits and _ in sample names", Exit::input);
    if (std::count(RESERVED_NAMES.begin(), RESERVED_NAMES.end(), name) || std::any_of(NUMBERED_NAMES.begin(), NUMBERED_NAMES.end(), numbered)) exit_error(table + ": " + cell + " is a name kinasm uses itself; rename the sample", Exit::input);
    return name;
}

SampleTable read_sample_table(const std::string& file, bool needs_child) {
    SampleTable table;
    table.file = file;
    std::vector<std::string> pats, mats;
    std::set<std::string> names;
    table.columns = read_table(file, {"sample"}, [&](const auto& field) {
        const auto cell = [&](const std::string& column) { return field(column) == "." ? std::string() : field(column); };
        Row row{read_sample_name(field("sample"), file), cell("utg"), cell("ctg1"), cell("ctg2"), cell("vcf"), cell("hifi"), cell("hifi_bam"), cell("ont"), cell("ont_bam"), cell("hic_r1"), cell("hic_r2")};
        if (!names.insert(row.sample).second) exit_error(file + ": sample " + row.sample + " appears twice (':', ';', ',', '-' and '+' count as '_')", Exit::input);
        const Role role = parse_role(file, row.sample, field("role"));
        if (role == Role::pat) pats.push_back(row.sample);
        else if (role == Role::mat) mats.push_back(row.sample);
        else if (role == Role::child) table.family.children.push_back(row.sample);
        table.rows.push_back(std::move(row));
    }, TABLE_COLUMNS);
    if (table.rows.empty()) exit_error(file + ": no sample rows after the header", Exit::input);
    if (pats.empty() && mats.empty() && table.family.children.empty()) return table;
    if (pats.size() != 1 || mats.size() != 1) exit_error(file + ": a table with roles needs one pat and one mat (found " + std::to_string(pats.size()) + " pat, " + std::to_string(mats.size()) + " mat)", Exit::input);
    if (needs_child && table.family.children.empty()) exit_error(file + ": a table with roles needs a child row (role child)", Exit::input);
    table.family.pat = pats[0];
    table.family.mat = mats[0];
    return table;
}

}  // namespace table_reader
