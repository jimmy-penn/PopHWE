#pragma once

#include "pophwe/io.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace pophwe {

struct CountsOptions {
    bool use_sub_anc{};
    int num_mix_groups{1};
    bool use_groups{};
    std::string merge_list;
};

struct GroupSize {
    std::string label;
    std::uint64_t samples{};
};

struct CountsRunInfo {
    std::size_t vcf_samples{};
    std::size_t pop_table_samples{};
    std::size_t unassigned_vcf_samples{};
    std::size_t excluded_samples{};
    std::size_t groups{};

    std::uint64_t variants_read{};
    std::uint64_t variants_written{};
    bool output_written{};

    std::vector<GroupSize> group_sizes;
};

// Validates a VCF (.vcf.gz) or PLINK 1 binary genotype set (.bed/.bim/.fam)
// and the sample table, builds the group plan, and optionally writes the
// counts TSV (only when options.use_groups is true).
[[nodiscard]] RunResult run_counts(const std::string& genotype_file,
                                   const std::string& sample_pop_file,
                                   const std::string& output_file,
                                   const CountsOptions& options,
                                   CountsRunInfo& info);

}  // namespace pophwe
