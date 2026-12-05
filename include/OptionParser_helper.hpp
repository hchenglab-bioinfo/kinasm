#pragma once

#include "logger.hpp"
#include "gfa_name_check.hpp"

#include <algorithm>
#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

static inline bool is_flag_(const char* s) { return s && s[0] == '-'; }

static inline std::string trim_copy_(const std::string& s) {
    const size_t first = s.find_first_not_of(" \t\n\r\f\v");
    if (first == std::string::npos) return "";
    const size_t last = s.find_last_not_of(" \t\n\r\f\v");
    return s.substr(first, last - first + 1);
}

static inline std::string lower_copy_(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

static inline bool is_size_unit_token_(const char* arg) {
    const std::string unit = lower_copy_(trim_copy_(arg ? arg : ""));
    return unit == "b" || unit == "k" || unit == "kb" || unit == "m" || unit == "mb" || unit == "g" || unit == "gb";
}

static inline std::string join_size_arg_(const char* arg, int argc, char** argv, int& optind) {
    std::string s(arg ? arg : "");
    if (optind < argc && !is_flag_(argv[optind]) && is_size_unit_token_(argv[optind])) {
        s += " ";
        s += argv[optind];
        ++optind;
    }
    return s;
}

// A number option value read by convert (std::stoi, std::stod, ...); a value that is not exactly one number stops with an error
template <typename T, typename Convert>
static inline T parse_number_arg_(const char* arg, const char* opt_name, const char* expected, Convert convert) {
    const std::string s = trim_copy_(arg ? arg : "");
    size_t used = 0;
    T value{};
    try { value = convert(s, &used); } catch (...) { used = 0; }
    if (s.empty() || used != s.size()) {
        error_stream() << "invalid " << opt_name << ", expected " << expected << ", got: " << s << "\n";
        std::exit(1);
    }
    return value;
}

static inline int parse_int_arg_(const char* arg, const char* opt_name) {
    return parse_number_arg_<int>(arg, opt_name, "integer", [](const std::string& s, size_t* used) { return std::stoi(s, used); });
}

static inline double parse_double_arg_(const char* arg, const char* opt_name) {
    return parse_number_arg_<double>(arg, opt_name, "number", [](const std::string& s, size_t* used) { return std::stod(s, used); });
}

static inline uint64_t parse_size_arg_(const char* arg, const char* opt_name) {
    std::string s(arg ? arg : "");
    auto die = [&]() {
        error_stream() << "invalid " << opt_name << ", expected non-negative number with optional unit " << "(k/kb/m/mb/g/gb), got: " << s << "\n";
        std::exit(1);
    };

    s = trim_copy_(s);
    if (s.empty()) die();

    errno = 0;
    char* end = nullptr;
    const long double value = std::strtold(s.c_str(), &end);
    if (end == s.c_str() || errno == ERANGE || !std::isfinite(value) || value < 0) die();

    while (*end && std::isspace(static_cast<unsigned char>(*end))) ++end;
    const std::string unit = lower_copy_(trim_copy_(std::string(end)));

    long double multiplier = 1.0L;
    if (unit.empty() || unit == "b") {
        multiplier = 1.0L;
    } else if (unit == "k" || unit == "kb") {
        multiplier = 1000.0L;
    } else if (unit == "m" || unit == "mb") {
        multiplier = 1000000.0L;
    } else if (unit == "g" || unit == "gb") {
        multiplier = 1000000000.0L;
    } else {
        die();
    }

    const long double scaled = value * multiplier;
    const long double rounded = std::floor(scaled + 0.5L);
    if (!std::isfinite(scaled) ||
        rounded > static_cast<long double>(std::numeric_limits<uint64_t>::max()) ||
        std::fabs(scaled - rounded) > 1e-6L) {
        die();
    }

    return static_cast<uint64_t>(rounded);
}

static inline uint64_t parse_size_arg_u64_(const char* arg, int argc, char** argv, int& optind, const char* opt_name) {
    const std::string s = join_size_arg_(arg, argc, argv, optind);
    return parse_size_arg_(s.c_str(), opt_name);
}

static inline uint32_t parse_size_arg_u32_(const char* arg, int argc, char** argv, int& optind, const char* opt_name) {
    const uint64_t value = parse_size_arg_u64_(arg, argc, argv, optind, opt_name);
    if (value > std::numeric_limits<uint32_t>::max()) {
        error_stream() << opt_name << " is too large: " << value << " (max " << std::numeric_limits<uint32_t>::max() << ")\n";
        std::exit(1);
    }
    return static_cast<uint32_t>(value);
}

static inline uint16_t parse_size_arg_u16_(const char* arg, int argc, char** argv, int& optind, const char* opt_name) {
    const uint64_t value = parse_size_arg_u64_(arg, argc, argv, optind, opt_name);
    if (value > std::numeric_limits<uint16_t>::max()) {
        error_stream() << opt_name << " is too large: " << value << " (max " << std::numeric_limits<uint16_t>::max() << ")\n";
        std::exit(1);
    }
    return static_cast<uint16_t>(value);
}

static inline std::vector<uint32_t> parse_size_list_u32_(const std::string& s, const char* opt_name) {
    std::vector<uint32_t> out;
    std::stringstream ss(s);
    std::string tok;

    while (std::getline(ss, tok, ',')) {
        tok = trim_copy_(tok);
        if (tok.empty()) continue;

        const uint64_t value = parse_size_arg_(tok.c_str(), opt_name);
        if (value > std::numeric_limits<uint32_t>::max()) {
            error_stream() << opt_name << " is too large: " << value << " (max " << std::numeric_limits<uint32_t>::max() << ")\n";
            std::exit(1);
        }
        out.push_back(static_cast<uint32_t>(value));
    }

    return out;
}

template <typename Opts>
static inline void parse_repeat_mask_(const std::string& s, Opts& opt) {
    const std::vector<uint32_t> values = parse_size_list_u32_(s, "--repeat_mask");
    if (values.size() != 3) {
        error_stream() << "--repeat_mask expects MIN_LEN,MAX_PERIOD,MAX_MISMATCH, e.g. --repeat_mask 24,6,2\n";
        std::exit(1);
    }
    if (values[1] > values[0]) {
        error_stream() << "--repeat_mask MAX_PERIOD should be <= MIN_LEN\n";
        std::exit(1);
    }
    opt.repeat_mask_min_len = values[0];
    opt.repeat_mask_max_period = values[1];
    opt.repeat_mask_max_mismatch = values[2];
}

static inline void parse_abnormal_cut_(const std::string& s, CollapseOpts& opt) {
    const std::vector<uint32_t> values = parse_size_list_u32_(s, "--abnormal_cut");
    if (values.size() != 2) {
        error_stream() << "invalid --abnormal_cut, expected LEN,COUNT, got: " << s << "\n";
        std::exit(1);
    }
    opt.abnormal_cut_len = values[0];
    opt.abnormal_cut_count = values[1];
}

static inline std::string format_size_arg_(uint64_t value) {
    if (value < 1000) return std::to_string(value);

    uint64_t divisor = 1000;
    const char* unit = "kb";
    if (value >= 1000000000ULL) {
        divisor = 1000000000ULL;
        unit = "Gb";
    } else if (value >= 1000000ULL) {
        divisor = 1000000ULL;
        unit = "Mb";
    }

    std::ostringstream oss;
    if (value % divisor == 0) {
        oss << (value / divisor);
    } else {
        oss << std::fixed << std::setprecision(2)
            << (static_cast<long double>(value) / static_cast<long double>(divisor));
        std::string s = oss.str();
        while (!s.empty() && s.back() == '0') s.pop_back();
        if (!s.empty() && s.back() == '.') s.pop_back();
        s += unit;
        return s;
    }
    oss << unit;
    return oss.str();
}

static inline std::string join_sizes_(const std::vector<uint32_t>& xs) {
    std::string out;
    for (size_t i = 0; i < xs.size(); ++i) {
        if (i) out += ",";
        out += format_size_arg_(xs[i]);
    }
    return out;
}

static inline std::string join_ints_(const std::vector<int>& xs) {
    std::string out;
    for (size_t i = 0; i < xs.size(); ++i) {
        if (i) out += ",";
        out += std::to_string(xs[i]);
    }
    return out;
}

// The value of a list option and the following non-option arguments, joined by commas, so a list may use commas or spaces
static inline std::string read_list_arg_(const char* arg, int argc, char** argv, int& optind) {
    std::string values = arg ? arg : "";
    while (optind < argc && !is_flag_(argv[optind])) values += std::string(",") + argv[optind++];
    return values;
}

// Add the names of a list option to names in their order, split at commas
static inline void read_name_list_(const char* arg, int argc, char** argv, int& optind, std::vector<std::string>& names) {
    std::stringstream list(read_list_arg_(arg, argc, argv, optind));
    for (std::string name; std::getline(list, name, ',');) {
        name = trim_copy_(name);
        if (!name.empty()) names.push_back(name);
    }
}

// Add the samples of a list option to samples, sorted, each sample once
static inline void parse_sample_list_(const char* arg, int argc, char** argv, int& optind, std::vector<std::string>& samples) {
    read_name_list_(arg, argc, argv, optind, samples);
    for (std::string& sample : samples) sample = gfa_name_check::normalize_name(sample);
    std::sort(samples.begin(), samples.end());
    samples.erase(std::unique(samples.begin(), samples.end()), samples.end());
}

static inline std::vector<double> parse_double_list_(const std::string& s, const char* opt_name) {
    std::vector<double> out;
    std::stringstream ss(s);
    std::string tok;

    while (std::getline(ss, tok, ',')) {
        if (!trim_copy_(tok).empty()) out.push_back(parse_double_arg_(tok.c_str(), opt_name));
    }

    return out;
}

static inline std::string join_doubles_(const std::vector<double>& xs) {
    std::ostringstream oss;
    for (size_t i = 0; i < xs.size(); ++i) {
        if (i) oss << ",";
        oss << xs[i];
    }
    return oss.str();
}

static inline std::string format_double_(double x) {
    std::ostringstream oss;
    oss << x;
    return oss.str();
}

// Help lines in three columns (option, type, description), each column its longest entry plus gap spaces; printed when it goes out of scope
class HelpPrinter {
public:
    explicit HelpPrinter(std::ostream& out) : out_(out) {}

    ~HelpPrinter() {
        int opt_width = 0, type_width = 0;
        for (const Row& row : rows_) {
            if (row.plain) continue;
            opt_width = std::max(opt_width, static_cast<int>(row.opt.size()));
            type_width = std::max(type_width, static_cast<int>(row.type.size()));
        }
        opt_width += gap_;
        if (type_width != 0) type_width += gap_;
        for (const Row& row : rows_) {
            if (row.plain) out_ << row.opt << "\n";
            else out_ << "  " << std::left << std::setw(opt_width) << row.opt << std::setw(type_width) << row.type << row.desc << "\n";
        }
    }

    void section(const std::string& title) {
        rows_.push_back({title + ":", "", "", true});
    }

    void line(const std::string& opt, const std::string& type, const std::string& desc) {
        rows_.push_back({opt, type, desc, false});
    }

    void note(const std::string& desc) {
        line("", "", desc);
    }

    void blank() {
        rows_.push_back({"", "", "", true});
    }

private:
    struct Row {
        std::string opt, type, desc;
        bool plain;  // a section title or a blank line, printed as is
    };

    static constexpr int gap_ = 4;  // spaces after the longest option and after the longest type
    std::ostream& out_;
    std::vector<Row> rows_;
};
