#pragma once

#include "CommandOptions.hpp"

#include <array>
#include <cstdint>
#include <string>
#include <string_view>

// A sequence is chrX (chrY) when X-only (Y-only) k-mer hits cover this share of it more than Y-only (X-only) ones
inline constexpr double SEXCHR_SHARE = 0.25;

// src/chm13v2.0_sexchr_kmers.inc, written by liftasm sexkmers
const char* sexchr_kmers_library();

// bp of a sequence covered by the built-in X-only and Y-only k-mers, a hit covering one library spacing: {chrX, chrY}
std::array<uint32_t, 2> count_sexchr_bp(std::string_view sequence);

// Writes a library of the canonical 31-mers found only on chrX, or only on chrY, of the given FASTAs (sexkmers)
void write_sexchr_kmers(const SexKmersOpts& options, const std::string& command_line);
