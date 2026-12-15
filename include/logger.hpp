#pragma once
#include <iostream>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <algorithm>

#include <sys/resource.h>

inline bool DEBUG_ENABLED = false;

inline void set_debug(bool on) { DEBUG_ENABLED = on; }

inline std::ostream& diagnostic_stream() { return std::cerr; }
inline std::ostream& output_stream() { return std::cout; }

enum class Exit : int { usage = 1, input = 2, io = 3, memory = 4, program = 5, internal = 6 };

namespace logger_detail {
inline std::vector<std::pair<std::string, std::string>> option_names;
inline const auto start_wall = std::chrono::steady_clock::now();
inline const bool line_buffered = (std::setvbuf(stderr, nullptr, _IOLBF, BUFSIZ), std::cerr.unsetf(std::ios::unitbuf), true);

// The name of the function in a signature, also of a lambda inside it ("f(int)::<lambda()>" gives f), padded to 10 with '.'
inline std::string format_function(std::string_view signature) {
    signature = signature.substr(0, signature.find('('));
    std::string text(signature.substr(signature.find_last_of(": ") + 1, 10));
    text.resize(10, '.');
    return text;
}

inline std::string format_number(double number, std::size_t width) {
    std::string text(std::to_string(number));
    width = std::max(width, std::min(text.find('.'), text.size()));
    text.resize(width, '.');
    return text;
}

inline double cputime() {
    rusage s, c;
    getrusage(RUSAGE_SELF, &s);
    getrusage(RUSAGE_CHILDREN, &c);
    return s.ru_utime.tv_sec + s.ru_stime.tv_sec + c.ru_utime.tv_sec + c.ru_stime.tv_sec
         + 1e-6 * (s.ru_utime.tv_usec + s.ru_stime.tv_usec + c.ru_utime.tv_usec + c.ru_stime.tv_usec);
}

inline long peakrss() {
    rusage s, c;
    getrusage(RUSAGE_SELF, &s);
    getrusage(RUSAGE_CHILDREN, &c);
    return (s.ru_maxrss > c.ru_maxrss ? s.ru_maxrss : c.ru_maxrss) * 1024;
}

inline const double start_cpu = cputime();

// Write "[L::function::wall*cpu] " to the diagnostic stream.
inline std::ostream& write_prefix(char level, const char* signature) {
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_wall).count();
    double cpu = wall > 0.0 ? (cputime() - start_cpu) / wall : 0.0;
    return diagnostic_stream() << '[' << level << "::" << format_function(signature) << "::" << format_number(wall, 6) << '*' << format_number(cpu, 4) << "] ";
}

class NullBuffer : public std::streambuf {
    int_type overflow(int_type c) override { return traits_type::not_eof(c); }
};

inline std::ostream& null_stream() {
    static NullBuffer buffer;
    static std::ostream stream(&buffer);
    return stream;
}

// text with each whole option token `from` replaced by `to`, e.g. a step option by its pipeline name
inline std::string rename_options(std::string text, const std::vector<std::pair<std::string, std::string>>& names) {
    const auto in_token = [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' || c == '.' || c == '/'; };
    for (const auto& [from, to] : names) {
        for (size_t at = text.find(from); at != std::string::npos; at = text.find(from, at + 1)) {
            const size_t end = at + from.size();
            if ((at > 0 && in_token(text[at - 1])) || (end < text.size() && in_token(text[end]) && text[end] != '.')) continue;
            text.replace(at, from.size(), to);
            at += to.size() - 1;
        }
    }
    return text;
}

inline void write_lines(char level, const char* signature, const std::vector<std::string>& lines) {
    for (const std::string& line : lines) write_prefix(level, signature) << line << '\n';
}

[[noreturn]] inline void write_error_exit(const char* signature, const std::string& message, Exit code) {
    static std::mutex lock;
    lock.lock();
    write_prefix('E', signature) << rename_options(message, option_names) << '\n';
    std::fflush(nullptr);
    std::_Exit(static_cast<int>(code));
}

// A kseq_read() result below -1: -3 a read error, -4 out of memory, else a truncated record
[[noreturn]] inline void write_kseq_exit(const char* signature, const std::string& file, int ret) {
    if (ret == -3) write_error_exit(signature, file + ": read error", Exit::io);
    if (ret == -4) write_error_exit(signature, file + ": out of memory", Exit::memory);
    write_error_exit(signature, file + ": a truncated record or a quality string of another length than its sequence", Exit::input);
}
}

// A bordered log table; each align has a letter per column, for the header and for the rows: 'l' left, 'c' centre, 'r' right, 'n' numbers right-aligned and centred as a block
inline std::vector<std::string> format_table(const std::vector<std::string>& header, const std::vector<std::vector<std::string>>& rows, const std::string& header_align, const std::string& row_align) {
    std::vector<size_t> width(header.size()), block(header.size(), 0);
    for (size_t k = 0; k < header.size(); ++k) {
        for (const std::vector<std::string>& row : rows) block[k] = std::max(block[k], row[k].size());
        width[k] = std::max(block[k], header[k].size());
    }
    std::string border = "  +";
    for (size_t w : width) border += std::string(w + 2, '-') + '+';
    auto format_line = [&](const std::vector<std::string>& cells, const std::string& align) {
        std::string line = "  |";
        for (size_t k = 0; k < cells.size(); ++k) {
            const size_t space = width[k] - cells[k].size(), wide = std::max(block[k], cells[k].size());
            const size_t before = align[k] == 'l' ? 0 : align[k] == 'r' ? space : align[k] == 'c' ? space / 2 : (width[k] - wide) / 2 + wide - cells[k].size();
            line += ' ' + std::string(before, ' ') + cells[k] + std::string(space - before, ' ') + " |";
        }
        return line;
    };
    std::vector<std::string> lines{border, format_line(header, header_align), border};
    for (const std::vector<std::string>& row : rows) lines.push_back(format_line(row, row_align));
    lines.push_back(border);
    return lines;
}

#define log_stream() logger_detail::write_prefix('M', __PRETTY_FUNCTION__)
#define stage_stream() (diagnostic_stream().put('\n'), logger_detail::write_prefix('M', __PRETTY_FUNCTION__))
#define warning_stream() logger_detail::write_prefix('W', __PRETTY_FUNCTION__)
#define error_stream() logger_detail::write_prefix('E', __PRETTY_FUNCTION__)
#define debug_stream() (DEBUG_ENABLED ? logger_detail::write_prefix('D', __PRETTY_FUNCTION__) : logger_detail::null_stream())
#define log_lines(lines) logger_detail::write_lines('M', __PRETTY_FUNCTION__, lines)
#define exit_error(message, code) logger_detail::write_error_exit(__PRETTY_FUNCTION__, message, code)
#define exit_kseq_error(file, ret) logger_detail::write_kseq_exit(__PRETTY_FUNCTION__, file, ret)
#define exit_file_error(file) do { const int file_errno_ = errno; exit_error((file) + std::string(": ") + std::strerror(file_errno_), Exit::io); } while (0)
