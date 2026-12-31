// Self-contained unit tests for the PopHWE numeric core.
// No third-party test framework is used; failures are reported to stderr and
// the process exits non-zero if any check fails.

#include "pophwe/core.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

static int g_checks = 0;
static int g_failures = 0;

#define CHECK(condition)                                                          \
    do {                                                                          \
        ++g_checks;                                                               \
        if (!(condition)) {                                                       \
            ++g_failures;                                                         \
            std::fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__,          \
                         #condition);                                             \
        }                                                                         \
    } while (false)

#define CHECK_NEAR(actual, expected, tolerance)                                   \
    do {                                                                          \
        ++g_checks;                                                               \
        const double actual_value_ = (actual);                                    \
        const double expected_value_ = (expected);                                \
        const double tolerance_value_ = (tolerance);                              \
        if (!(std::fabs(actual_value_ - expected_value_) <= tolerance_value_)) { \
            ++g_failures;                                                         \
            std::fprintf(stderr,                                                  \
                         "FAIL %s:%d: %s = %.17g, expected %.17g (tol %.3g)\n",  \
                         __FILE__, __LINE__, #actual, actual_value_,              \
                         expected_value_, tolerance_value_);                      \
        }                                                                         \
    } while (false)

namespace {

double round4(double value) {
    return std::round(value * 1e4) / 1e4;
}

void test_hwe_calculation() {
    // Worked single-group example: expected counts and Pearson chi-square.
    const pophwe::HweCalculation r = pophwe::hwe_calculation(393, 952, 1159);
    CHECK_NEAR(r.expected_aa, 301.5818690095847, 1e-9);
    CHECK_NEAR(r.expected_ab, 1134.8362619808306, 1e-9);
    CHECK_NEAR(r.expected_bb, 1067.5818690095844, 1e-9);
    CHECK_NEAR(r.chi2, 64.99689089959729, 1e-9);

    // The GenotypeCounts overload must produce the same values.
    const pophwe::GenotypeCounts counts{393, 952, 1159};
    const pophwe::HweCalculation from_counts = pophwe::hwe_calculation(counts);
    CHECK(from_counts.expected_aa == r.expected_aa);
    CHECK(from_counts.expected_ab == r.expected_ab);
    CHECK(from_counts.expected_bb == r.expected_bb);
    CHECK(from_counts.chi2 == r.chi2);

    // total <= 0: expected counts and chi-square are all zero.
    const pophwe::HweCalculation zero = pophwe::hwe_calculation(0.0, 0.0, 0.0);
    CHECK_NEAR(zero.expected_aa, 0.0, 0.0);
    CHECK_NEAR(zero.expected_ab, 0.0, 0.0);
    CHECK_NEAR(zero.expected_bb, 0.0, 0.0);
    CHECK_NEAR(zero.chi2, 0.0, 0.0);

    const pophwe::HweCalculation negative =
        pophwe::hwe_calculation(-1.0, 0.0, 0.0);
    CHECK_NEAR(negative.expected_aa, 0.0, 0.0);
    CHECK_NEAR(negative.expected_ab, 0.0, 0.0);
    CHECK_NEAR(negative.expected_bb, 0.0, 0.0);
    CHECK_NEAR(negative.chi2, 0.0, 0.0);

    // Fixed allele: expected counts are still computed, but their product is
    // zero, so the chi-square statistic is zero rather than NaN/infinity.
    const pophwe::HweCalculation all_aa = pophwe::hwe_calculation(5.0, 0.0, 0.0);
    CHECK_NEAR(all_aa.expected_aa, 5.0, 0.0);
    CHECK_NEAR(all_aa.expected_ab, 0.0, 0.0);
    CHECK_NEAR(all_aa.expected_bb, 0.0, 0.0);
    CHECK_NEAR(all_aa.chi2, 0.0, 0.0);

    const pophwe::HweCalculation all_bb = pophwe::hwe_calculation(0.0, 0.0, 5.0);
    CHECK_NEAR(all_bb.expected_aa, 0.0, 0.0);
    CHECK_NEAR(all_bb.expected_ab, 0.0, 0.0);
    CHECK_NEAR(all_bb.expected_bb, 5.0, 0.0);
    CHECK_NEAR(all_bb.chi2, 0.0, 0.0);

    // Only heterozygotes: a nondegenerate case with product of expectations > 0.
    const pophwe::HweCalculation only_heterozygotes =
        pophwe::hwe_calculation(0.0, 10.0, 0.0);
    CHECK_NEAR(only_heterozygotes.expected_aa, 2.5, 0.0);
    CHECK_NEAR(only_heterozygotes.expected_ab, 5.0, 0.0);
    CHECK_NEAR(only_heterozygotes.expected_bb, 2.5, 0.0);
    CHECK_NEAR(only_heterozygotes.chi2, 10.0, 1e-12);
}

void test_fixture_row() {
    // The 22 group cells of chr1_817341_A_G from
    // medium_testing/output/TgpAncSnps1kCntsSp.txt, hardcoded here so the test
    // is self-contained.
    const pophwe::GenotypeCounts cells[] = {
        {123, 69, 7},     {86, 77, 15},    {42, 49, 8},      {78, 73, 21},
        {1, 30, 51},      {1, 7, 13},      {2, 54, 142},     {3, 61, 146},
        {7, 53, 98},      {2, 22, 41},     {1, 19, 34},      {8, 57, 71},
        {3, 24, 49},      {6, 45, 53},     {3, 41, 52},      {3, 48, 63},
        {2, 75, 107},     {0, 1, 5},       {5, 53, 50},      {11, 57, 88},
        {4, 21, 31},      {2, 16, 14},
    };

    pophwe::HweAccumulator acc;
    for (const pophwe::GenotypeCounts& cell : cells) {
        acc.add(cell);
    }
    const pophwe::HweValues r = acc.finish();

    CHECK(r.total.aa == 393);
    CHECK(r.total.ab == 952);
    CHECK(r.total.bb == 1159);

    CHECK_NEAR(r.stratified_expected.aa, 425.35220094367696, 1e-9);
    CHECK_NEAR(r.stratified_expected.ab, 887.2955981126462, 1e-9);
    CHECK_NEAR(r.stratified_expected.bb, 1191.3522009436767, 1e-9);

    // HetExc is anchored to the pooled H0C expectation (Enab ~= 1134.836);
    // Nab = 952 is below it, so HetExc is false. Zp is anchored to H0P and is
    // also negative, but for a different reason (Naa < Saa).
    CHECK(!r.het_excess);
    CHECK(r.z_p < 0.0);

    CHECK_NEAR(r.c_chi2, 64.99689089959729, 1e-9);
    CHECK_NEAR(r.e_chi2, 119.14093883727966, 1e-9);
    CHECK_NEAR(r.d_chi2, -54.14404793768237, 1e-9);
    CHECK_NEAR(r.p_chi2, 12.958610546375612, 1e-9);
    CHECK_NEAR(r.z_p, -3.5998070151572863, 1e-12);
    CHECK_NEAR(r.p_value, 0.00031845343796904087, 1e-15);

    // Values as emitted by the legacy TSV format (4 decimals, p-value .2e).
    CHECK_NEAR(round4(r.c_chi2), 64.9969, 1e-9);
    CHECK_NEAR(round4(r.e_chi2), 119.1409, 1e-9);
    CHECK_NEAR(round4(r.d_chi2), -54.1440, 1e-9);
    CHECK_NEAR(round4(r.p_chi2), 12.9586, 1e-9);
    CHECK_NEAR(round4(r.z_p), -3.5998, 1e-9);
    CHECK(r.p_value >= 3.175e-4);
    CHECK(r.p_value < 3.185e-4);
}

void test_one_group_invariants() {
    pophwe::HweAccumulator acc;
    acc.add({393, 952, 1159});
    const pophwe::HweValues r = acc.finish();

    CHECK(r.total.aa == 393);
    CHECK(r.total.ab == 952);
    CHECK(r.total.bb == 1159);
    CHECK(!r.het_excess);
    CHECK(r.z_p > 0.0);  // Naa > Saa for this single group.

    CHECK_NEAR(r.stratified_expected.aa, 301.5818690095847, 1e-9);
    CHECK_NEAR(r.stratified_expected.ab, 1134.8362619808306, 1e-9);
    CHECK_NEAR(r.stratified_expected.bb, 1067.5818690095844, 1e-9);

    // For one group, the H0P expectations equal the H0C expectations
    // mathematically, up to the second chi-square call's round-off.
    CHECK_NEAR(r.e_chi2, 0.0, 1e-9);
    CHECK_NEAR(r.d_chi2, r.c_chi2, 1e-9);
    CHECK_NEAR(r.p_chi2, r.c_chi2, 1e-9);
    CHECK_NEAR(r.z_p * r.z_p, r.p_chi2, 1e-12);
    CHECK_NEAR(r.c_chi2, 64.99689089959729, 1e-9);
    CHECK(r.p_value > 0.0);
    CHECK(r.p_value < 1.0);

    // A zero-count group contributes nothing to S, totals, or variance.
    pophwe::HweAccumulator with_zero;
    with_zero.add({0, 0, 0});
    with_zero.add({393, 952, 1159});
    const pophwe::HweValues rz = with_zero.finish();
    CHECK(rz.total.aa == r.total.aa);
    CHECK(rz.total.ab == r.total.ab);
    CHECK(rz.total.bb == r.total.bb);
    CHECK_NEAR(rz.stratified_expected.aa, r.stratified_expected.aa, 0.0);
    CHECK_NEAR(rz.stratified_expected.ab, r.stratified_expected.ab, 0.0);
    CHECK_NEAR(rz.stratified_expected.bb, r.stratified_expected.bb, 0.0);
    CHECK_NEAR(rz.c_chi2, r.c_chi2, 0.0);
    CHECK_NEAR(rz.e_chi2, r.e_chi2, 0.0);
    CHECK_NEAR(rz.d_chi2, r.d_chi2, 0.0);
    CHECK_NEAR(rz.p_chi2, r.p_chi2, 0.0);
    CHECK_NEAR(rz.z_p, r.z_p, 0.0);
    CHECK_NEAR(rz.p_value, r.p_value, 0.0);
    CHECK(rz.het_excess == r.het_excess);
}

void test_degenerate_and_het_excess_equality() {
    // All aa: pooled Nab == Enab == 0, so the equality rule makes HetExc true.
    {
        pophwe::HweAccumulator acc;
        acc.add({5, 0, 0});
        const pophwe::HweValues r = acc.finish();
        CHECK(r.total.aa == 5);
        CHECK(r.total.ab == 0);
        CHECK(r.total.bb == 0);
        CHECK_NEAR(r.stratified_expected.aa, 5.0, 0.0);
        CHECK_NEAR(r.stratified_expected.ab, 0.0, 0.0);
        CHECK_NEAR(r.stratified_expected.bb, 0.0, 0.0);
        CHECK(r.het_excess);
        CHECK_NEAR(r.c_chi2, 0.0, 0.0);
        CHECK_NEAR(r.e_chi2, 0.0, 0.0);
        CHECK_NEAR(r.d_chi2, 0.0, 0.0);
        CHECK_NEAR(r.z_p, 0.0, 0.0);
        CHECK_NEAR(r.p_chi2, 0.0, 0.0);
        CHECK_NEAR(r.p_value, 1.0, 0.0);
    }

    // All bb: fixed allele, degenerate product of expectations, Nab == Enab == 0.
    {
        pophwe::HweAccumulator acc;
        acc.add({0, 0, 5});
        const pophwe::HweValues r = acc.finish();
        CHECK(r.total.aa == 0);
        CHECK(r.total.ab == 0);
        CHECK(r.total.bb == 5);
        CHECK_NEAR(r.stratified_expected.aa, 0.0, 0.0);
        CHECK_NEAR(r.stratified_expected.ab, 0.0, 0.0);
        CHECK_NEAR(r.stratified_expected.bb, 5.0, 0.0);
        CHECK(r.het_excess);
        CHECK_NEAR(r.c_chi2, 0.0, 0.0);
        CHECK_NEAR(r.e_chi2, 0.0, 0.0);
        CHECK_NEAR(r.d_chi2, 0.0, 0.0);
        CHECK_NEAR(r.z_p, 0.0, 0.0);
        CHECK_NEAR(r.p_chi2, 0.0, 0.0);
        CHECK_NEAR(r.p_value, 1.0, 0.0);
    }

    // Empty accumulator and an all-zero group: totals and S are zero; equality
    // 0 >= 0 yields HetExc true; z_p stays zero so the p-value is erfc(0) = 1.
    {
        pophwe::HweAccumulator empty;
        const pophwe::HweValues before = empty.finish();
        empty.add({0, 0, 0});
        const pophwe::HweValues r = empty.finish();

        CHECK(before.total.aa == 0);
        CHECK(before.total.ab == 0);
        CHECK(before.total.bb == 0);
        CHECK(before.het_excess);
        CHECK_NEAR(before.c_chi2, 0.0, 0.0);
        CHECK_NEAR(before.e_chi2, 0.0, 0.0);
        CHECK_NEAR(before.d_chi2, 0.0, 0.0);
        CHECK_NEAR(before.z_p, 0.0, 0.0);
        CHECK_NEAR(before.p_chi2, 0.0, 0.0);
        CHECK_NEAR(before.p_value, 1.0, 0.0);

        CHECK(r.total.aa == 0);
        CHECK(r.total.ab == 0);
        CHECK(r.total.bb == 0);
        CHECK(r.het_excess);
        CHECK_NEAR(r.c_chi2, 0.0, 0.0);
        CHECK_NEAR(r.e_chi2, 0.0, 0.0);
        CHECK_NEAR(r.d_chi2, 0.0, 0.0);
        CHECK_NEAR(r.z_p, 0.0, 0.0);
        CHECK_NEAR(r.p_chi2, 0.0, 0.0);
        CHECK_NEAR(r.p_value, 1.0, 0.0);
    }

    // Nonzero equality: {1, 2, 1} is exactly in HWE, so Nab == Enab == 2.0.
    {
        pophwe::HweAccumulator acc;
        acc.add({1, 2, 1});
        const pophwe::HweValues r = acc.finish();
        CHECK(r.het_excess);
        CHECK_NEAR(r.c_chi2, 0.0, 1e-12);
        CHECK_NEAR(r.e_chi2, 0.0, 1e-12);
        CHECK_NEAR(r.d_chi2, 0.0, 1e-12);
        CHECK_NEAR(r.z_p, 0.0, 0.0);
        CHECK_NEAR(r.p_chi2, 0.0, 0.0);
        CHECK_NEAR(r.p_value, 1.0, 0.0);
    }

    // All heterozygotes: nondegenerate S with z_p < 0, CChi2 == PChi2 == 10.
    {
        pophwe::HweAccumulator acc;
        acc.add({0, 10, 0});
        const pophwe::HweValues r = acc.finish();
        CHECK(r.het_excess);  // Nab = 10 >= Enab = 5.
        CHECK_NEAR(r.stratified_expected.aa, 2.5, 0.0);
        CHECK_NEAR(r.stratified_expected.ab, 5.0, 0.0);
        CHECK_NEAR(r.stratified_expected.bb, 2.5, 0.0);
        CHECK_NEAR(r.c_chi2, 10.0, 1e-12);
        CHECK_NEAR(r.e_chi2, 0.0, 1e-12);
        CHECK_NEAR(r.d_chi2, 10.0, 1e-12);
        CHECK_NEAR(r.p_chi2, 10.0, 1e-12);
        CHECK(r.z_p < 0.0);
        CHECK_NEAR(r.z_p, -3.1622776601683795, 1e-12);
    }
}

void test_normal_two_sided_p() {
    // z = 0 and -0 must both give exactly one.
    CHECK_NEAR(pophwe::normal_two_sided_p(0.0), 1.0, 0.0);
    CHECK_NEAR(pophwe::normal_two_sided_p(-0.0), 1.0, 0.0);

    // Positive z values against independently computed erfc values.
    CHECK_NEAR(pophwe::normal_two_sided_p(1.0), 0.31731050786291415, 1e-15);
    CHECK_NEAR(pophwe::normal_two_sided_p(1.96), 0.04999579029644087, 1e-15);

    // Symmetry and monotonic decay of the two-sided tail.
    CHECK_NEAR(pophwe::normal_two_sided_p(-1.0),
               pophwe::normal_two_sided_p(1.0), 0.0);
    CHECK(pophwe::normal_two_sided_p(1.0) > 0.0);
    CHECK(pophwe::normal_two_sided_p(1.0) < 1.0);
    CHECK(pophwe::normal_two_sided_p(2.0) < pophwe::normal_two_sided_p(1.0));
}

void test_normal_quantile() {
    CHECK_NEAR(pophwe::normal_quantile(0.5), 0.0, 1e-15);
    CHECK_NEAR(pophwe::normal_quantile(0.975), 1.959963984540054, 1e-9);
    CHECK_NEAR(pophwe::normal_quantile(0.025), -1.959963984540054, 1e-9);
    const double z = pophwe::normal_quantile(1e-16);
    CHECK_NEAR(z, -8.222082216130435, 1e-7);
    // Round-trip through the normal two-sided tail.
    for (const double p : {0.5, 0.05, 0.001, 1e-12}) {
        const double quantile = -pophwe::normal_quantile(p * 0.5);
        CHECK_NEAR(pophwe::normal_two_sided_p(quantile), p,
                   std::max(1e-15, p * 1e-7));
    }
}

void test_exact_hwe() {
    // Values from the shipped PLINK .hwe file (same exact-test definition).
    CHECK_NEAR(pophwe::exact_hwe_pvalue(393, 952, 1159), 1.168167e-15, 1e-20);
    CHECK_NEAR(pophwe::exact_hwe_pvalue(16, 145, 2336), 2.93678e-8, 1e-12);
    CHECK_NEAR(pophwe::exact_hwe_pvalue(158, 646, 1693), 1.54798e-15, 1e-20);
    CHECK_NEAR(pophwe::exact_hwe_pvalue(0, 3, 2501), 1.0, 0.0);

    // Symmetry and degenerate/monomorphic cases.
    CHECK_NEAR(pophwe::exact_hwe_pvalue(100, 50, 80),
               pophwe::exact_hwe_pvalue(80, 50, 100), 1e-15);
    CHECK_NEAR(pophwe::exact_hwe_pvalue(0, 0, 100), 1.0, 0.0);
    CHECK_NEAR(pophwe::exact_hwe_pvalue(100, 0, 0), 1.0, 0.0);
    CHECK_NEAR(pophwe::exact_hwe_pvalue(0, 0, 0), 1.0, 0.0);
    CHECK_NEAR(pophwe::exact_hwe_pvalue(10, 20, 10), 1.0, 1e-12);

    // Sign convention: HetDef is positive, HetExc is negative.
    const pophwe::ExactHweResult deficit = pophwe::exact_hwe_test(393, 952, 1159);
    CHECK_NEAR(deficit.p_value, 1.168167e-15, 1e-20);
    CHECK(deficit.z > 0.0);
    CHECK_NEAR(deficit.z, 8.00776, 1e-4);
    const pophwe::ExactHweResult excess = pophwe::exact_hwe_test(10, 30, 10);
    CHECK(excess.z < 0.0);
    const pophwe::ExactHweResult balanced = pophwe::exact_hwe_test(10, 20, 10);
    CHECK_NEAR(balanced.z, 0.0, 0.0);
}

void test_stouffer() {
    pophwe::StoufferAccumulator acc;
    acc.add(1.0, 100);
    acc.add(-1.0, 100);
    CHECK_NEAR(acc.finish(), 0.0, 1e-15);

    pophwe::StoufferAccumulator combined;
    combined.add(1.0, 100);
    combined.add(2.0, 100);
    CHECK_NEAR(combined.finish(), 3.0 / std::sqrt(2.0), 1e-12);

    pophwe::StoufferAccumulator zero_weight;
    zero_weight.add(5.0, 0);
    CHECK_NEAR(zero_weight.finish(), 0.0, 0.0);
}

}  // namespace

int main() {
    test_hwe_calculation();
    test_fixture_row();
    test_one_group_invariants();
    test_degenerate_and_het_excess_equality();
    test_normal_two_sided_p();
    test_normal_quantile();
    test_exact_hwe();
    test_stouffer();

    std::printf("core tests: %d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
