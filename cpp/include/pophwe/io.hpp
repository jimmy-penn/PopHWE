#pragma once

#include "pophwe/core.hpp"

#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <string>
#include <string_view>
#include <vector>

namespace pophwe {

struct RunResult {
    bool ok{true};
    std::string error;
};

struct HweOptions {
    std::size_t min_pop_size{10};
    double min_maf{0.01};
};

struct HweRunInfo {
    std::uint64_t groups{};
    std::uint64_t rows_read{};
    std::uint64_t rows_written{};
};

struct MetaValues {
    GenotypeCounts total;
    bool het_excess{};
    double zm{};
    double zm2{};
    double p_value{};
};

[[nodiscard]] std::string format_fixed(double value, int precision);
[[nodiscard]] std::string format_scientific(double value, int precision);

// Counts columns are written as "VariantID" followed by "AncID_<label>".
void write_counts_header(std::ostream& out, const std::vector<std::string>& labels);
void write_counts_row(std::ostream& out, std::string_view variant_id,
                      const std::vector<GenotypeCounts>& counts);

void write_hwe_header(std::ostream& out);
void write_hwe_row(std::ostream& out, std::string_view variant_id, const HweValues& values);

void write_meta_header(std::ostream& out);
void write_meta_row(std::ostream& out, std::string_view variant_id, const MetaValues& values);
void write_meta_strata_header(std::ostream& out);
void write_meta_strata_row(std::ostream& out, std::string_view variant_id,
                           std::string_view group, const GenotypeCounts& counts,
                           double exact_p, double z);

// Streams a counts TSV through HweAccumulator and writes the 14-column HWE TSV.
[[nodiscard]] RunResult run_hwe(const std::string& counts_file, const std::string& output_file,
                                const HweOptions& options, HweRunInfo& info);

// Streams a counts TSV, runs the per-stratum exact HWE test, and writes the
// Stouffer meta-analysis summary.  When strata_file is non-empty, per-stratum
// exact p-values and signed z-values are also written there.
[[nodiscard]] RunResult run_meta(const std::string& counts_file,
                                 const std::string& output_file,
                                 const HweOptions& options,
                                 const std::string& strata_file, HweRunInfo& info);

}  // namespace pophwe
