#include "../include/GZ_chunk_reader.hpp"
#include "../include/logger.hpp"
#include "../include/ThreadPool.hpp"

#include <cstring>
#include <htslib/bgzf.h>

GzChunkReader::GzChunkReader(const std::string& file_path, uint32_t threads)
    : file_path_(file_path) {
    file_ = bgzf_open(file_path_.c_str(), "r");
    if (!file_) {
        error_stream() << file_path_ << ": No such file or directory\n";
        std::exit(1);
    }
    if (threads > 1) bgzf_mt(file_, std::min<uint32_t>(threads, HTS_MAX_THREADS), 0);
}

GzChunkReader::~GzChunkReader() {
    close();
}

bool GzChunkReader::readLine(std::string& line) {
    line.clear();
    while (true) {
        if (buffer_pos_ == buffer_end_ && !readChunk()) return !line.empty();
        const char* begin = buffer_.get() + buffer_pos_;
        const char* end = static_cast<const char*>(memchr(begin, '\n', buffer_end_ - buffer_pos_));
        if (end) {
            line.append(begin, end - begin);
            buffer_pos_ += static_cast<size_t>(end - begin) + 1;
            return true;
        }
        line.append(begin, buffer_end_ - buffer_pos_);
        buffer_pos_ = buffer_end_;
    }
}

void GzChunkReader::close() {
    if (file_) bgzf_close(file_);
    file_ = nullptr;
}

bool GzChunkReader::readChunk() {
    const ssize_t n = bgzf_read(file_, buffer_.get(), chunk_size_);
    if (n < 0) {
        error_stream() << file_path_ << ": read error\n";
        std::exit(1);
    }
    buffer_pos_ = 0;
    buffer_end_ = static_cast<size_t>(n);
    return n > 0;
}
