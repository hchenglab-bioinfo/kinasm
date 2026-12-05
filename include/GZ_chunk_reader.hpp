#ifndef GZCHUNKREADER_HPP
#define GZCHUNKREADER_HPP

#include <cstdint>
#include <memory>
#include <string>

struct BGZF;

class GzChunkReader {
public:
    explicit GzChunkReader(const std::string& file_path, uint32_t threads = 1);
    ~GzChunkReader();

    GzChunkReader(const GzChunkReader&) = delete;
    GzChunkReader& operator=(const GzChunkReader&) = delete;

    bool readLine(std::string& line);
    void close();

private:
    bool readChunk();

    static constexpr size_t chunk_size_{1 << 20};
    std::string file_path_;
    std::unique_ptr<char[]> buffer_{new char[chunk_size_]};
    size_t buffer_pos_{0};
    size_t buffer_end_{0};
    BGZF* file_{nullptr};
};

#endif
