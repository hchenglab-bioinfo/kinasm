#include "gfa_parser_AUX.hpp"
#include "sys.hpp"

#include <sstream>


// The byte after the value of the tag whose type byte is type_ptr, or nullptr for an unknown type
const uint8_t* GfaAuxParser::skip_tag_data_(const uint8_t* type_ptr, const uint8_t* end) {
    if (type_ptr >= end) return nullptr;
    const uint8_t* cur = type_ptr + 1;
    switch (static_cast<char>(*type_ptr)) {
        case 'A': return cur + 1;
        case 'i':
        case 'f': return cur + 4;
        case 'Z':
        case 'B':
        case 'H':
        case 'J': while (cur < end && *cur) ++cur; return cur < end ? cur + 1 : nullptr;
        default:  return nullptr;
    }
}

// The packed tags, up to the first i or f tag whose value is not one number, which goes to bad
std::vector<uint8_t> GfaAuxParser::parse_aux_string(std::string_view text, std::string_view& bad) {
    std::vector<uint8_t> out;
    auto push4 = [&](const auto v) { const uint8_t* p = reinterpret_cast<const uint8_t*>(&v); out.insert(out.end(), p, p + 4); };
    size_t beg = !text.empty() && text[0] == '\t' ? 1 : 0;
    while (beg < text.size()) {
        size_t end = text.find('\t', beg);
        if (end == std::string_view::npos) end = text.size();
        const std::string_view token = text.substr(beg, end - beg);
        beg = end + 1;
        if (token.size() < 5 || token[2] != ':' || token[4] != ':') continue;

        const char type = token[3];
        const std::string_view value = token.substr(5);
        out.push_back(static_cast<uint8_t>(token[0]));
        out.push_back(static_cast<uint8_t>(token[1]));
        out.push_back(static_cast<uint8_t>(type == 'A' || type == 'i' || type == 'f' || type == 'B' || type == 'H' || type == 'J' ? type : 'Z'));

        if (type == 'A') {
            out.push_back(value.empty() ? 0 : static_cast<uint8_t>(value[0]));
        } else if (int32_t number = 0; type == 'i') {
            if (!parse_number(value, number)) { bad = token; return out; }
            push4(number);
        } else if (float real = 0; type == 'f') {
            if (!parse_number(value, real)) { bad = token; return out; }
            push4(real);
        } else {
            out.insert(out.end(), value.begin(), value.end());
            out.push_back(0);
        }
    }
    return out;
}

// The type byte of a tag, or nullptr when the tag is absent
const uint8_t* GfaAuxParser::find_aux_tag(const std::vector<uint8_t>& aux_data, const char tag[2]) {
    const uint8_t* cur = aux_data.data();
    const uint8_t* end = aux_data.data() + aux_data.size();
    while (cur && cur + 3 <= end) {
        if (cur[0] == static_cast<uint8_t>(tag[0]) && cur[1] == static_cast<uint8_t>(tag[1])) return cur + 2;
        cur = skip_tag_data_(cur + 2, end);
    }
    return nullptr;
}

// Remove the tag whose type byte is type_ptr
void GfaAuxParser::delete_aux_tag(std::vector<uint8_t>& aux_data, const uint8_t* type_ptr) {
    if (!type_ptr) return;
    const uint8_t* tag_end = skip_tag_data_(type_ptr, aux_data.data() + aux_data.size());
    if (!tag_end) return;
    aux_data.erase(aux_data.begin() + (type_ptr - 2 - aux_data.data()), aux_data.begin() + (tag_end - aux_data.data()));
}

// Append a string tag: key, 'Z', the value and a closing 0
void GfaAuxParser::append_str_tag(std::vector<uint8_t>& aux_data, const char tag[2], const std::string& value) {
    aux_data.push_back(static_cast<uint8_t>(tag[0]));
    aux_data.push_back(static_cast<uint8_t>(tag[1]));
    aux_data.push_back(static_cast<uint8_t>('Z'));
    aux_data.insert(aux_data.end(), value.begin(), value.end());
    aux_data.push_back(0);
}

// The tags as GFA text, each starting with a tab
std::string GfaAuxParser::write_aux_as_text(const std::vector<uint8_t>& aux_data) {
    if (aux_data.empty()) return std::string();
    std::ostringstream oss;
    const uint8_t* cur = aux_data.data();
    const uint8_t* end = aux_data.data() + aux_data.size();
    while (cur && cur + 3 <= end) {
        const char type = static_cast<char>(cur[2]);
        oss << '\t' << char(cur[0]) << char(cur[1]) << ':' << type << ':';
        const uint8_t* value = cur + 3;
        if (type == 'A') {
            if (value < end) oss << char(*value);
        } else if (type == 'i') {
            if (value + 4 <= end) oss << read_le_i32(value);
        } else if (type == 'f') {
            if (value + 4 <= end) oss << read_le_f32_(value);
        } else {
            const uint8_t* stop = value;
            while (stop < end && *stop) ++stop;
            oss.write(reinterpret_cast<const char*>(value), stop - value);
        }
        cur = skip_tag_data_(cur + 2, end);
    }
    return oss.str();
}
