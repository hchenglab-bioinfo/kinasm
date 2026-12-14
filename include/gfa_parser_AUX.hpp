#pragma once
#include <algorithm>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

// Optional tags of a line (LN:i:6 ...), packed as [ key1 | key2 | type | value ] per tag; an int is 4 bytes, a string ends with 0
struct GfaAux {
    std::vector<uint8_t> aux_data;
};

// Reads and writes the packed tags of GfaAux
class GfaAuxParser {
public:
    static std::vector<uint8_t> parse_aux_string(std::string_view text, std::string_view& bad);
    static const uint8_t* find_aux_tag(const std::vector<uint8_t>& aux_data, const char tag[2]);
    static void delete_aux_tag(std::vector<uint8_t>& aux_data, const uint8_t* type_ptr);
    static void append_str_tag(std::vector<uint8_t>& aux_data, const char tag[2], const std::string& value);
    static std::string write_aux_as_text(const std::vector<uint8_t>& aux_data);

    static int32_t read_le_i32(const uint8_t* p) {
        int32_t v;
        std::copy_n(p, 4, reinterpret_cast<uint8_t*>(&v));
        return v;
    }

private:
    static const uint8_t* skip_tag_data_(const uint8_t* type_ptr, const uint8_t* end);
    static float read_le_f32_(const uint8_t* p) {
        float f;
        std::copy_n(p, 4, reinterpret_cast<uint8_t*>(&f));
        return f;
    }
};
