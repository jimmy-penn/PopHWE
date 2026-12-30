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
