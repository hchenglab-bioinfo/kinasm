#include "../include/save.hpp"
#include "../include/logger.hpp"
#include "../include/ThreadPool.hpp"

#include <htslib/bgzf.h>

/*------------------------------------------------------------*/
/*                       constructor                         */
/*------------------------------------------------------------*/
SAVE::SAVE(const std::string& outFileName, uint32_t threads)
    : outputFileName_(outFileName) {
    if (outputFileName_.ends_with(".gz")) {
        bgzfO_ = bgzf_open(outputFileName_.c_str(), "w");
        if (!bgzfO_) {
            error_stream() << outputFileName_ << ": No such file or directory\n";
            std::exit(1);
        }
        if (threads > 1) bgzf_mt(bgzfO_, std::min<uint32_t>(threads, HTS_MAX_THREADS), 0);
    } else if (!outputFileName_.empty()) {
        fpO.open(outputFileName_, std::ios::out);
        if (!fpO) {
            error_stream() << outputFileName_ << ": No such file or directory\n";
            std::exit(1);
        }
    }

    buffer_.reserve(cache_size_);
}

/*------------------------------------------------------------*/
/*                         destructor                         */
/*------------------------------------------------------------*/
SAVE::~SAVE() {
    flush();
    if (bgzfO_ && bgzf_close(bgzfO_) < 0) {
        error_stream() << outputFileName_ << ": write error\n";
        std::exit(1);
    }
}

/*------------------------------------------------------------*/
/*                          flush                             */
/*------------------------------------------------------------*/
void SAVE::flush() {
    if (buffer_.empty()) return;

    if (bgzfO_) {
        if (bgzf_write(bgzfO_, buffer_.data(), buffer_.size()) < 0) {
            error_stream() << outputFileName_ << ": write error\n";
            std::exit(1);
        }
    } else if (!outputFileName_.empty()) {
        fpO.write(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
    } else {
        output_stream().write(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
    }
    buffer_.clear();
}

/*------------------------------------------------------------*/
/*                           save                             */
/*------------------------------------------------------------*/
int SAVE::save(const std::string& outTxt) {
    if (outTxt.empty()) return 0;

    buffer_.append(outTxt);

    if (buffer_.size() >= cache_size_) flush();
    return 0;
}
