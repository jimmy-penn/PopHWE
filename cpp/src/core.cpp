#include "pophwe/core.hpp"

#include <cmath>
#include <cstdint>

namespace pophwe {
namespace {

// Mirrors the body of Python CalcHwe for tot > 0. The evaluation order of the
// expected counts and of the chi-square sum is kept the same as in the legacy
// script so that the floating-point rounding is comparable.
HweCalculation calc_hwe_positive(double aa, double ab, double bb, double total) noexcept {
    const double p = (2.0 * aa + ab) / (2.0 * total);
    const double q = 1.0 - p;

    HweCalculation result;
    const double p2 = p * p;
    const double q2 = q * q;
    result.expected_aa = total * p2;
    result.expected_ab = ((total * p) * q) * 2.0;
    result.expected_bb = total * q2;

    if (result.expected_aa * result.expected_ab * result.expected_bb > 0.0) {
        const double aa_diff = aa - result.expected_aa;
        const double ab_diff = ab - result.expected_ab;
        const double bb_diff = bb - result.expected_bb;
        const double term_aa = (aa_diff * aa_diff) / result.expected_aa;
        const double term_ab = (ab_diff * ab_diff) / result.expected_ab;
        const double term_bb = (bb_diff * bb_diff) / result.expected_bb;
        result.chi2 = term_aa + term_ab + term_bb;
    }

    return result;
}

}  // namespace

HweCalculation hwe_calculation(double aa, double ab, double bb) noexcept {
    const double total = aa + ab + bb;
    if (!(total > 0.0)) {
        return HweCalculation{};
    }
    return calc_hwe_positive(aa, ab, bb, total);
}

HweCalculation hwe_calculation(const GenotypeCounts& counts) noexcept {
    return hwe_calculation(static_cast<double>(counts.aa),
                           static_cast<double>(counts.ab),
                           static_cast<double>(counts.bb));
}

double normal_two_sided_p(double z) noexcept {
    return std::erfc(std::abs(z) / std::sqrt(2.0));
}

void HweAccumulator::add(const GenotypeCounts& group) noexcept {
    total_.aa += group.aa;
    total_.ab += group.ab;
    total_.bb += group.bb;

    const std::uint64_t n = group.total();
    if (n > 0) {
        const double ni = static_cast<double>(n);
        const double p =
            (static_cast<double>(group.aa) + 0.5 * static_cast<double>(group.ab)) / ni;
        const double q = 1.0 - p;
        const double p2 = p * p;
        const double q2 = q * q;

        // Same accumulation order as ComputePopHWE.py: Saa, Sab, Sbb, var_sum.
        s_.aa += ni * p2;
        s_.ab += ((ni * 2.0) * p) * q;
        s_.bb += ni * q2;
        score_variance_ += (ni * p2) * q2;
    }
}

HweValues HweAccumulator::finish() const noexcept {
    const HweCalculation pooled = hwe_calculation(total_);

    HweValues result;
    result.total = total_;
    result.stratified_expected = s_;
    // HetExc is relative to the pooled H0C expectation; equality is True.
    result.het_excess = static_cast<double>(total_.ab) >= pooled.expected_ab;
    result.c_chi2 = pooled.chi2;

    // S is passed as the observed vector to the same chi-square helper.
    const HweCalculation stratified = hwe_calculation(s_.aa, s_.ab, s_.bb);
    result.e_chi2 = stratified.chi2;
    result.d_chi2 = result.c_chi2 - result.e_chi2;

    // z_p and p_chi2 stay zero unless every stratified expectation is positive.
    if (s_.aa * s_.ab * s_.bb > 0.0) {
        result.z_p =
            (static_cast<double>(total_.aa) - s_.aa) / std::sqrt(score_variance_);
        result.p_chi2 = result.z_p * result.z_p;
    }

    // Always computed from the final z_p, so a degenerate z_p of zero gives 1.
    result.p_value = normal_two_sided_p(result.z_p);
    return result;
}

}  // namespace pophwe
