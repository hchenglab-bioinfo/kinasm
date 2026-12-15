#pragma once

#include "logger.hpp"
#include "gfa_name_check.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <iterator>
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
    if (s.empty() || used != s.size()) exit_error("invalid " + std::string(opt_name) + ", expected " + expected + ", got: " + s, Exit::usage);
    return value;
}

static inline int parse_int_arg_(const char* arg, const char* opt_name) {
    return parse_number_arg_<int>(arg, opt_name, "integer", [](const std::string& s, size_t* used) { return std::stoi(s, used); });
}

static inline double parse_double_arg_(const char* arg, const char* opt_name) {
    return parse_number_arg_<double>(arg, opt_name, "number", [](const std::string& s, size_t* used) { return std::stod(s, used); });
}

static inline double parse_finite_arg_(const char* arg, const char* opt_name) {
    const double value = parse_double_arg_(arg, opt_name);
    if (!std::isfinite(value)) exit_error("invalid " + std::string(opt_name) + ", expected a finite number, got: " + trim_copy_(arg), Exit::usage);
    return value;
}

static inline double parse_fraction_arg_(const char* arg, const char* opt_name) {
    const double value = parse_double_arg_(arg, opt_name);
    if (!(value >= 0 && value <= 1)) exit_error("invalid " + std::string(opt_name) + ", expected a number in [0,1], got: " + trim_copy_(arg), Exit::usage);
    return value;
}

static inline std::string parse_file_arg_(const char* arg, const char* opt_name) {
    if (*arg == '\0') exit_error(std::string(opt_name) + " needs a file name, got an empty one", Exit::usage);
    return arg;
}

static inline uint64_t parse_size_arg_(const char* arg, const char* opt_name) {
    const std::string s = trim_copy_(arg ? arg : "");
    const char* syntax = "a non-negative integer with optional unit (k/kb/m/mb/g/gb)";
    auto die = [&](const char* expected) { exit_error("invalid " + std::string(opt_name) + ", expected " + expected + ", got: " + s, Exit::usage); };
    auto too_large = [&]() { exit_error(std::string(opt_name) + " is too large: " + s + " (max " + std::to_string(UINT64_MAX) + ")", Exit::usage); };
    const auto digit = [](char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; };

    const char* p = s.c_str();
    const bool negative = *p == '-';
    if (*p == '+' || *p == '-') ++p;
    std::string digits;
    int64_t shift = 0;
    for (; digit(*p); ++p) digits += *p;
    if (*p == '.') for (++p; digit(*p); ++p) digits += *p, --shift;
    if (digits.empty()) die(syntax);
    if ((*p == 'e' || *p == 'E') && (digit(p[1]) || ((p[1] == '+' || p[1] == '-') && digit(p[2])))) {
        const bool minus = *++p == '-';
        if (*p == '+' || *p == '-') ++p;
        int64_t exp = 0;
        for (; digit(*p); ++p) exp = std::min<int64_t>(exp * 10 + (*p - '0'), INT32_MAX);
        shift += minus ? -exp : exp;
    }
    while (std::isspace(static_cast<unsigned char>(*p))) ++p;
    const std::string unit = lower_copy_(p);
    if (unit == "k" || unit == "kb") shift += 3;
    else if (unit == "m" || unit == "mb") shift += 6;
    else if (unit == "g" || unit == "gb") shift += 9;
    else if (!unit.empty() && unit != "b") die(syntax);

    digits.erase(0, digits.find_first_not_of('0'));
    if (digits.empty()) return 0;
    if (negative) die(syntax);
    if (shift < 0) {
        if (static_cast<uint64_t>(-shift) >= digits.size() || digits.find_first_not_of('0', digits.size() + shift) != std::string::npos)
            die("a non-negative integer after unit scaling");
        digits.resize(digits.size() + shift);
        shift = 0;
    }
    uint64_t value = 0;
    for (char c : digits) {
        if (value > (UINT64_MAX - (c - '0')) / 10) too_large();
        value = value * 10 + (c - '0');
    }
    for (; shift > 0; --shift) {
        if (value > UINT64_MAX / 10) too_large();
        value *= 10;
    }
    return value;
}

template <typename T>
static inline T parse_bounded_size_(const char* arg, const std::string& opt_name, uint64_t min = 0, uint64_t max = std::numeric_limits<T>::max()) {
    const uint64_t value = parse_size_arg_(arg, opt_name.c_str());
    if (value < min) exit_error(opt_name + " is too small: " + std::to_string(value) + " (min " + std::to_string(min) + ")", Exit::usage);
    if (value > max) exit_error(opt_name + " is too large: " + std::to_string(value) + " (max " + std::to_string(max) + ")", Exit::usage);
    return static_cast<T>(value);
}

static inline uint64_t parse_size_arg_u64_(const char* arg, int argc, char** argv, int& optind, const char* opt_name, uint64_t min = 0, uint64_t max = UINT64_MAX) {
    return parse_bounded_size_<uint64_t>(join_size_arg_(arg, argc, argv, optind).c_str(), opt_name, min, max);
}

static inline uint32_t parse_size_arg_u32_(const char* arg, int argc, char** argv, int& optind, const char* opt_name, uint64_t min = 0, uint64_t max = std::numeric_limits<uint32_t>::max()) {
    return parse_bounded_size_<uint32_t>(join_size_arg_(arg, argc, argv, optind).c_str(), opt_name, min, max);
}

static inline uint16_t parse_size_arg_u16_(const char* arg, int argc, char** argv, int& optind, const char* opt_name) {
    return parse_bounded_size_<uint16_t>(join_size_arg_(arg, argc, argv, optind).c_str(), opt_name);
}

static inline std::vector<uint32_t> parse_size_list_u32_(const std::string& s, const char* opt_name) {
    std::vector<uint32_t> out;
    std::stringstream ss(s);
    std::string tok;

    while (std::getline(ss, tok, ',')) out.push_back(parse_bounded_size_<uint32_t>(trim_copy_(tok).c_str(), opt_name));
    if (s.empty() || s.back() == ',') out.push_back(parse_bounded_size_<uint32_t>("", opt_name));

    return out;
}

template <typename Opts>
static inline void parse_repeat_mask_(const std::string& s, Opts& opt) {
    const std::vector<uint32_t> values = parse_size_list_u32_(s, "--repeat_mask");
    if (values.size() != 3) exit_error("--repeat_mask expects MIN_LEN,MAX_PERIOD,MAX_MISMATCH, e.g. --repeat_mask 24,6,2", Exit::usage);
    if (values[1] > values[0]) exit_error("--repeat_mask MAX_PERIOD should be <= MIN_LEN", Exit::usage);
    opt.repeat_mask_min_len = values[0];
    opt.repeat_mask_max_period = values[1];
    opt.repeat_mask_max_mismatch = values[2];
}

static inline void parse_abnormal_cut_(const std::string& s, CollapseOpts& opt) {
    const std::vector<uint32_t> values = parse_size_list_u32_(s, "--abnormal_cut");
    if (values.size() != 2) exit_error("invalid --abnormal_cut, expected LEN,COUNT, got: " + s, Exit::usage);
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

template <typename T, typename U>
static inline void add_list_(std::vector<T>& list, const std::vector<U>& values, bool again) {
    if (!again) list.clear();
    list.insert(list.end(), values.begin(), values.end());
}

// The value of a list option and the following non-option arguments, joined by commas, so a list may use commas or spaces
static inline std::string read_list_arg_(const char* arg, int argc, char** argv, int& optind) {
    std::string values = arg ? arg : "";
    for (; optind < argc && !is_flag_(argv[optind]); ++optind) values += (*argv[optind] && (values.ends_with(',') || argv[optind][0] == ',') ? "" : ",") + std::string(argv[optind]);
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

    while (std::getline(ss, tok, ',')) out.push_back(parse_double_arg_(tok.c_str(), opt_name));
    if (s.empty() || s.back() == ',') out.push_back(parse_double_arg_("", opt_name));

    return out;
}

static inline void parse_reads_arg_(const std::string& s, const char* opt_name, std::initializer_list<uint32_t*> ints, double* vaf) {
    std::string expected;
    for (size_t i = 0; i < ints.size(); ++i) expected += i ? ",INT" : "INT";
    if (vaf) expected += ",FLOAT";
    const size_t n = ints.size() + (vaf != nullptr);
    std::vector<std::string> values;
    std::stringstream ss(s);
    for (std::string tok; std::getline(ss, tok, ',');) values.push_back(trim_copy_(tok));
    if (values.size() != n || s.back() == ',' || std::count(values.begin(), values.end(), "")) exit_error("invalid " + std::string(opt_name) + ", expected " + expected + ", got: " + s, Exit::usage);
    for (size_t i = 0; i < n; ++i) {
        const std::string field = std::string(opt_name) + " field " + std::to_string(i + 1);
        if (i < ints.size()) *std::data(ints)[i] = parse_bounded_size_<uint32_t>(values[i].c_str(), field);
        else *vaf = parse_fraction_arg_(values[i].c_str(), field.c_str());
    }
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
    struct Row {
        std::string opt, type, desc;
        bool plain;
    };

    HelpPrinter() = default;
    explicit HelpPrinter(std::ostream& out) : out_(&out) {}

    ~HelpPrinter() {
        if (!out_) return;
        size_t opt_width = 0, type_width = 0;
        for (const Row& row : rows_) {
            if (row.plain) continue;
            opt_width = std::max(opt_width, row.opt.size());
            type_width = std::max(type_width, row.type.size());
        }
        opt_width += GAP;
        if (type_width != 0) type_width += GAP;
        for (const Row& row : rows_) {
            if (row.plain) *out_ << row.opt << "\n";
            else *out_ << "  " << std::left << std::setw(static_cast<int>(opt_width)) << row.opt << std::setw(static_cast<int>(type_width)) << row.type << row.desc << "\n";
        }
    }

    const std::vector<Row>& rows() const {
        return rows_;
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
    static constexpr size_t GAP = 4;
    std::ostream* out_ = nullptr;
    std::vector<Row> rows_;
};
