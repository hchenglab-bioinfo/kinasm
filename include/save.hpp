#ifndef SAVE_HPP
#define SAVE_HPP

#include <cstdint>
#include <fstream>
#include <string>

struct BGZF;

class SAVE
{
private:
    std::string outputFileName_;

    std::ofstream fpO;
    BGZF* bgzfO_{nullptr};

    std::string buffer_;
    static constexpr size_t cache_size_{10 << 20};     // 10 MB

    SAVE(const SAVE&) = delete;
    SAVE& operator=(const SAVE&) = delete;

    void flush();
public:
    explicit SAVE(const std::string& outFileName, uint32_t threads = 1);
    ~SAVE();

    int save(const std::string& outTxt);
};

#endif
