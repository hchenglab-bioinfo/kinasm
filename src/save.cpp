#include "save.hpp"
#include "logger.hpp"
#include "ThreadPool.hpp"

#include <htslib/bgzf.h>

/*------------------------------------------------------------*/
/*                       constructor                         */
/*------------------------------------------------------------*/
SAVE::SAVE(const std::string& outFileName, uint32_t threads)
    : outputFileName_(outFileName == "-" ? std::string() : outFileName) {
    if (outputFileName_.ends_with(".gz")) {
        bgzfO_ = bgzf_open(outputFileName_.c_str(), "w");
        if (!bgzfO_) exit_file_error(outputFileName_);
        if (threads > 1) bgzf_mt(bgzfO_, std::min<uint32_t>(threads, HTS_MAX_THREADS), 0);
    } else if (!outputFileName_.empty()) {
        fpO.open(outputFileName_, std::ios::out);
        if (!fpO) exit_file_error(outputFileName_);
    }

    buffer_.reserve(cache_size_);
}

/*------------------------------------------------------------*/
/*                         destructor                         */
/*------------------------------------------------------------*/
SAVE::~SAVE() {
    flush();
    bool failed = false;
    if (bgzfO_) {
        failed = bgzf_close(bgzfO_) < 0;
    } else if (!outputFileName_.empty()) {
        fpO.close();
        failed = !fpO;
    } else {
        failed = !output_stream().flush();
    }
    if (failed) exit_error((outputFileName_.empty() ? "stdout" : outputFileName_) + ": write error", Exit::io);
}

/*------------------------------------------------------------*/
/*                       write, flush                         */
/*------------------------------------------------------------*/
void SAVE::write_(std::string_view txt) {
    bool failed = false;
    if (bgzfO_) {
        failed = bgzf_write(bgzfO_, txt.data(), txt.size()) < 0;
    } else if (!outputFileName_.empty()) {
        failed = !fpO.write(txt.data(), static_cast<std::streamsize>(txt.size()));
    } else {
        failed = !output_stream().write(txt.data(), static_cast<std::streamsize>(txt.size()));
    }
    if (failed) exit_error((outputFileName_.empty() ? "stdout" : outputFileName_) + ": write error", Exit::io);
}

void SAVE::flush() {
    if (buffer_.empty()) return;
    write_(buffer_);
    buffer_.clear();
}

/*------------------------------------------------------------*/
/*                           save                             */
/*------------------------------------------------------------*/
int SAVE::save(std::string_view outTxt) {
    if (outTxt.empty()) return 0;
    if (outTxt.size() >= cache_size_) {
        flush();
        write_(outTxt);
        return 0;
    }

    buffer_.append(outTxt);

    if (buffer_.size() >= cache_size_) flush();
    return 0;
}
