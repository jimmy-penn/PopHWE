#include "pophwe/core.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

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

double normal_quantile(double p) noexcept {
    if (!(p > 0.0)) {
        return -std::numeric_limits<double>::infinity();
    }
    if (!(p < 1.0)) {
        return std::numeric_limits<double>::infinity();
    }

    // Peter Acklam's rational approximation to the inverse normal CDF.
    static constexpr double a[] = {
        -3.969683028665376e+01, 2.209460984245205e+02,
        -2.759285104469687e+02, 1.383577518672690e+02,
        -3.066479806614716e+01, 2.506628277459239e+00};
    static constexpr double b[] = {
        -5.447609879822406e+01, 1.615858368580409e+02,
        -1.556989798598866e+02, 6.680131188771972e+01,
        -1.328068155288572e+01};
    static constexpr double c[] = {
        -7.784894002430293e-03, -3.223964580411365e-01,
        -2.400758277161838e+00, -2.549732539343734e+00,
        4.374664141464968e+00, 2.938163982698783e+00};
    static constexpr double d[] = {
        7.784695709041462e-03, 3.224671290700398e-01,
        2.445134137142996e+00, 3.754408661907416e+00};

    constexpr double kLow = 0.02425;
    constexpr double kHigh = 1.0 - kLow;
    double x = 0.0;
    if (p < kLow) {
        const double q = std::sqrt(-2.0 * std::log(p));
        x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q +
             c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    } else if (p <= kHigh) {
        const double q = p - 0.5;
        const double r = q * q;
        x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r +
             a[5]) *
            q /
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r +
             1.0);
    } else {
        const double q = std::sqrt(-2.0 * std::log(1.0 - p));
        x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q +
              c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    }

    // One Halley refinement step using erfc makes the result accurate to
    // nearly double precision, including in the tails.
    const double cdf = 0.5 * std::erfc(-x / std::sqrt(2.0));
    const double error = cdf - p;
    if (error != 0.0 && x * x < 1400.0) {
        constexpr double kSqrtTwoPi = 2.5066282746310005024;
        const double u = error * kSqrtTwoPi * std::exp(0.5 * x * x);
        x -= u / (1.0 + 0.5 * x * u);
    }
    return x;
}

double exact_hwe_pvalue(std::uint64_t aa, std::uint64_t ab, std::uint64_t bb) {
    const std::uint64_t n = aa + ab + bb;
    if (n == 0) {
        return 1.0;
    }
    const std::uint64_t n_a = 2 * aa + ab;
    const std::uint64_t n_b = 2 * n - n_a;
    const std::uint64_t h_min = n_a & 1u;
    const std::uint64_t h_max = n_a < n_b ? n_a : n_b;

    // Start at the mode of the conditional heterozygote distribution.
    const long double expected =
        static_cast<long double>(n_a) * static_cast<long double>(n_b) /
        (2.0L * static_cast<long double>(n));
    std::uint64_t mode = static_cast<std::uint64_t>(expected);
    if (mode < h_min) {
        mode = h_min;
    }
    if (mode > h_max) {
        mode = h_max;
    }
    if (((mode - h_min) & 1u) != 0) {
        if (mode < h_max) {
            ++mode;
        } else {
            --mode;
        }
    }
    while (mode + 2 <= h_max) {
        const long double up =
            static_cast<long double>(n_a - mode) *
            static_cast<long double>(n_b - mode) /
            (static_cast<long double>(mode + 2) *
             static_cast<long double>(mode + 1));
        if (up <= 1.0L) {
            break;
        }
        mode += 2;
    }
    while (mode >= h_min + 2) {
        const long double down =
            static_cast<long double>(mode) *
            static_cast<long double>(mode - 1) /
            (static_cast<long double>(n_a - mode + 2) *
             static_cast<long double>(n_b - mode + 2));
        if (down <= 1.0L) {
            break;
        }
        mode -= 2;
    }

    const std::size_t size =
        static_cast<std::size_t>((h_max - h_min) / 2 + 1);
    const std::size_t mode_index =
        static_cast<std::size_t>((mode - h_min) / 2);
    std::vector<long double> weights(size, 0.0L);
    weights[mode_index] = 1.0L;

    // P(h - 2) / P(h) = h (h - 1) / ((n_a - h + 2) (n_b - h + 2)).
    for (std::size_t k = mode_index; k-- > 0;) {
        const std::uint64_t h = h_min + 2 * static_cast<std::uint64_t>(k);
        const long double ratio =
            static_cast<long double>(h + 2) *
            static_cast<long double>(h + 1) /
            (static_cast<long double>(n_a - h) *
             static_cast<long double>(n_b - h));
        weights[k] = weights[k + 1] * ratio;
    }
    // P(h + 2) / P(h) = (n_a - h) (n_b - h) / ((h + 2) (h + 1)).
    for (std::size_t k = mode_index + 1; k < size; ++k) {
        const std::uint64_t h = h_min + 2 * static_cast<std::uint64_t>(k);
        const long double ratio =
            static_cast<long double>(n_a - h + 2) *
            static_cast<long double>(n_b - h + 2) /
            (static_cast<long double>(h) *
             static_cast<long double>(h - 1));
        weights[k] = weights[k - 1] * ratio;
    }

    long double total = 0.0L;
    for (const long double weight : weights) {
        total += weight;
    }
    if (!(total > 0.0L)) {
        return 1.0;
    }
    const std::size_t observed_index =
        static_cast<std::size_t>((ab - h_min) / 2);
    const long double observed = weights[observed_index];
    const long double threshold = observed * (1.0L + 1e-12L);
    long double tail = 0.0L;
    for (const long double weight : weights) {
        if (weight <= threshold) {
            tail += weight;
        }
    }
    long double p = tail / total;
    if (!(p >= 0.0L)) {
        p = 0.0L;
    }
    if (p > 1.0L) {
        p = 1.0L;
    }
    return static_cast<double>(p);
}

ExactHweResult exact_hwe_test(std::uint64_t aa, std::uint64_t ab, std::uint64_t bb) {
    const double p = exact_hwe_pvalue(aa, ab, bb);
    const double z_abs = -normal_quantile(p * 0.5);
    if (z_abs == 0.0) {
        return ExactHweResult{p, 0.0};
    }
    const std::uint64_t n = aa + ab + bb;
    const double ni = static_cast<double>(n);
    const double allele_p =
        (static_cast<double>(aa) + 0.5 * static_cast<double>(ab)) / ni;
    const double expected_ab = ni * 2.0 * allele_p * (1.0 - allele_p);
    // The paper's meta-analysis assigns the negative sign to heterozygote
    // excess (HetExc).
    const double z = static_cast<double>(ab) > expected_ab ? -z_abs : z_abs;
    return ExactHweResult{p, z};
}

double hwe_exact_signed_z(std::uint64_t aa, std::uint64_t ab, std::uint64_t bb) {
    return exact_hwe_test(aa, ab, bb).z;
}

void StoufferAccumulator::add(double z, std::uint64_t n) noexcept {
    if (n == 0) {
        return;
    }
    const double ni = static_cast<double>(n);
    weighted_sum_ += z * std::sqrt(ni);
    total_n_ += ni;
}

double StoufferAccumulator::finish() const noexcept {
    if (!(total_n_ > 0.0)) {
        return 0.0;
    }
    return weighted_sum_ / std::sqrt(total_n_);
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
