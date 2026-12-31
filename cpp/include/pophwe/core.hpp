#pragma once

#include <cstdint>

namespace pophwe {

struct GenotypeCounts {
    std::uint64_t aa{};
    std::uint64_t ab{};
    std::uint64_t bb{};

    [[nodiscard]] std::uint64_t total() const noexcept {
        return aa + ab + bb;
    }
};

struct GenotypeValues {
    double aa{};
    double ab{};
    double bb{};

    [[nodiscard]] double total() const noexcept {
        return aa + ab + bb;
    }
};

struct HweCalculation {
    double expected_aa{};
    double expected_ab{};
    double expected_bb{};
    double chi2{};
};

struct HweValues {
    GenotypeCounts total;
    GenotypeValues stratified_expected;
    bool het_excess{};
    double c_chi2{};
    double e_chi2{};
    double d_chi2{};
    double p_chi2{};
    double z_p{};
    double p_value{};
};

// Pearson HWE calculation. The observable values may be integer counts or
// floating-point sums such as S; the legacy behavior returns a zero statistic
// when any expected count is non-positive.
[[nodiscard]] HweCalculation hwe_calculation(double aa, double ab, double bb) noexcept;
[[nodiscard]] HweCalculation hwe_calculation(const GenotypeCounts& counts) noexcept;

[[nodiscard]] double normal_two_sided_p(double z) noexcept;

// Standard-normal quantile (inverse CDF) for p in (0, 1).
[[nodiscard]] double normal_quantile(double p) noexcept;

// Two-sided exact HWE test conditional on the observed allele counts
// (Wigginton et al. 2005 recurrence; matches PLINK's exact test).
[[nodiscard]] double exact_hwe_pvalue(std::uint64_t aa, std::uint64_t ab,
                                      std::uint64_t bb);

// Exact HWE p-value converted to a signed z value.  Heterozygote excess
// (observed ab > HWE expectation) is negative, matching the paper's
// Stouffer meta-analysis sign convention.
[[nodiscard]] double hwe_exact_signed_z(std::uint64_t aa, std::uint64_t ab,
                                        std::uint64_t bb);

struct ExactHweResult {
    double p_value{1.0};
    double z{};
};

// Computes the exact two-sided p-value and its signed z value together.
[[nodiscard]] ExactHweResult exact_hwe_test(std::uint64_t aa, std::uint64_t ab,
                                            std::uint64_t bb);

// Stouffer weighted combination: sum(z_i * sqrt(N_i)) / sqrt(sum(N_i)).
class StoufferAccumulator {
public:
    void add(double z, std::uint64_t n) noexcept;
    [[nodiscard]] double finish() const noexcept;

private:
    double weighted_sum_{};
    double total_n_{};
};

class HweAccumulator {
public:
    void add(const GenotypeCounts& group) noexcept;
    [[nodiscard]] HweValues finish() const noexcept;

private:
    GenotypeCounts total_{};
    GenotypeValues s_{};
    double score_variance_{};
};

}  // namespace pophwe
