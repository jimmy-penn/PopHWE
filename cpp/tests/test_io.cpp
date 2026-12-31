#include "pophwe/io.hpp"

#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace {

using pophwe::format_fixed;
using pophwe::format_scientific;

constexpr std::string_view kHweHeader =
    "VariantID\tNaa\tNab\tNbb\tSaa\tSab\tSbb\tHetExc\tCChi2\tEChi2\tDChi2\tPChi2\tZp\tp-value";

int g_checks = 0;
int g_failures = 0;

void report_failure(const std::string& message, const char* file, int line) {
    ++g_failures;
    std::cerr << "FAIL " << file << ":" << line << ": " << message << '\n';
}

void check_true(bool condition, const char* expression, const char* file, int line) {
    ++g_checks;
    if (!condition) {
        report_failure(std::string("condition failed: ") + expression, file, line);
    }
}

template <typename Actual, typename Expected>
void check_equal(const Actual& actual, const Expected& expected, const char* description,
                 const char* file, int line) {
    ++g_checks;
    if (!(actual == expected)) {
        std::ostringstream message;
        message << description << "\n  expected: " << expected << "\n  actual:   " << actual;
        report_failure(message.str(), file, line);
    }
}

void check_close(double actual, double expected, double tolerance, const char* description,
                 const char* file, int line) {
    ++g_checks;
    if (!(std::abs(actual - expected) <= tolerance)) {
        std::ostringstream message;
        message << description << " (expected " << expected << ", actual " << actual
                << ", tolerance " << tolerance << ")";
        report_failure(message.str(), file, line);
    }
}

#define CHECK(expression) check_true((expression), #expression, __FILE__, __LINE__)
#define CHECK_EQ(actual, expected) \
    check_equal((actual), (expected), #actual " == " #expected, __FILE__, __LINE__)
#define CHECK_CLOSE(actual, expected, tolerance) \
    check_close((actual), (expected), (tolerance), #actual " ~= " #expected, __FILE__, __LINE__)

// RAII temporary directory under the platform's temp directory.
class TempDir {
public:
    TempDir() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp = static_cast<unsigned long long>(
            std::chrono::steady_clock::now().time_since_epoch().count());
        std::error_code ec;
        for (int attempt = 0; attempt < 1000; ++attempt) {
            auto candidate = base / ("pophwe_io_test_" + std::to_string(stamp) + "_" +
                                     std::to_string(attempt));
            if (std::filesystem::create_directory(candidate, ec)) {
                path_ = std::move(candidate);
                return;
            }
            if (ec) {
                throw std::runtime_error("cannot create temporary directory under '" +
                                         base.string() + "': " + ec.message());
            }
        }
        throw std::runtime_error("cannot create a unique temporary directory");
    }

    ~TempDir() {
        std::error_code ec;
        std::filesystem::remove_all(path_, ec);
    }

    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;

    [[nodiscard]] const std::filesystem::path& path() const noexcept { return path_; }

private:
    std::filesystem::path path_;
};

void write_text_file(const std::filesystem::path& file, std::string_view content) {
    std::ofstream out(file, std::ios::binary | std::ios::trunc);
    if (!out) {
        throw std::runtime_error("cannot open '" + file.string() + "' for writing");
    }
    out.write(content.data(), static_cast<std::streamsize>(content.size()));
    out.close();
    if (!out) {
        throw std::runtime_error("failed while writing '" + file.string() + "'");
    }
}

// Returns lines without the trailing '\r' so LF and CRLF outputs compare equal.
std::vector<std::string> read_lines(const std::filesystem::path& file) {
    std::ifstream in(file, std::ios::binary);
    if (!in) {
        throw std::runtime_error("cannot open '" + file.string() + "' for reading");
    }
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        lines.push_back(line);
    }
    if (in.bad()) {
        throw std::runtime_error("failed while reading '" + file.string() + "'");
    }
    return lines;
}

std::vector<std::string> split_tabs(std::string_view line) {
    std::vector<std::string> fields;
    std::size_t start = 0;
    while (true) {
        const std::size_t tab = line.find('\t', start);
        if (tab == std::string_view::npos) {
            fields.emplace_back(line.substr(start));
            break;
        }
        fields.emplace_back(line.substr(start, tab - start));
        start = tab + 1;
    }
    return fields;
}

bool parse_double_field(std::string_view text, double& value) {
    double parsed{};
    const auto [ptr, ec] = std::from_chars(text.data(), text.data() + text.size(), parsed);
    if (ec != std::errc{} || ptr != text.data() + text.size()) {
        return false;
    }
    value = parsed;
    return true;
}

// Walk up from the working directory, the test executable and the source file
// so the test works both via CTest (build directory) and a direct compile from
// the repository root.
std::filesystem::path find_repo_file(const std::string& relative, int argc, char** argv) {
    std::vector<std::filesystem::path> starts;
    std::error_code ec;
    const auto cwd = std::filesystem::current_path(ec);
    if (!ec) {
        starts.push_back(cwd);
    }
    if (argc > 0 && argv != nullptr && argv[0] != nullptr) {
        std::error_code exe_ec;
        const auto exe = std::filesystem::absolute(std::filesystem::path(argv[0]), exe_ec);
        if (!exe_ec) {
            starts.push_back(exe.parent_path());
        }
    }
    {
        std::error_code source_ec;
        const auto source = std::filesystem::absolute(std::filesystem::path(__FILE__), source_ec);
        if (!source_ec) {
            starts.push_back(source.parent_path());
        }
    }

    for (const auto& start : starts) {
        auto directory = start;
        for (int depth = 0; depth < 10; ++depth) {
            const auto candidate = directory / relative;
            std::error_code exists_ec;
            if (std::filesystem::is_regular_file(candidate, exists_ec) && !exists_ec) {
                return candidate;
            }
            const auto parent = directory.parent_path();
            if (parent.empty() || parent == directory) {
                break;
            }
            directory = parent;
        }
    }
    return {};
}

void test_formatting_and_writers() {
    // format_fixed matches Python's f"{value:.{precision}f}".
    CHECK_EQ(format_fixed(0.0, 2), std::string("0.00"));
    CHECK_EQ(format_fixed(123.456, 2), std::string("123.46"));
    CHECK_EQ(format_fixed(-0.125, 2), std::string("-0.12"));  // ties-to-even
    CHECK_EQ(format_fixed(2.675, 2), std::string("2.67"));    // double is just below 2.675
    CHECK_EQ(format_fixed(1.005, 2), std::string("1.00"));
    CHECK_EQ(format_fixed(1.0 / 3.0, 4), std::string("0.3333"));
    CHECK_EQ(format_fixed(-54.1440, 4), std::string("-54.1440"));
    CHECK_EQ(format_fixed(64.9969, 4), std::string("64.9969"));
    CHECK_EQ(format_fixed(1e20, 2), std::string("100000000000000000000.00"));
    CHECK_EQ(format_fixed(0.0, 0), std::string("0"));

    // format_scientific matches Python's f"{value:.{precision}e}".
    CHECK_EQ(format_scientific(3.18e-4, 2), std::string("3.18e-04"));
    CHECK_EQ(format_scientific(0.0, 2), std::string("0.00e+00"));
    CHECK_EQ(format_scientific(-0.0, 2), std::string("-0.00e+00"));
    CHECK_EQ(format_scientific(1.0, 2), std::string("1.00e+00"));
    CHECK_EQ(format_scientific(1234.5, 2), std::string("1.23e+03"));
    CHECK_EQ(format_scientific(9.999e-5, 2), std::string("1.00e-04"));
    CHECK_EQ(format_scientific(0.000123456, 4), std::string("1.2346e-04"));
    CHECK_EQ(format_scientific(1.0, 0), std::string("1e+00"));

    // Counts header: "VariantID" plus one "AncID_<label>" per group.
    {
        std::ostringstream out;
        pophwe::write_counts_header(out, {"Pop101", "Pop102"});
        CHECK_EQ(out.str(), std::string("VariantID\tAncID_Pop101\tAncID_Pop102\n"));
    }
    {
        std::ostringstream out;
        pophwe::write_counts_header(out, {});
        CHECK_EQ(out.str(), std::string("VariantID\n"));
    }
    {
        std::ostringstream out;
        pophwe::write_counts_header(out, {"", "Pop2"});
        CHECK_EQ(out.str(), std::string("VariantID\tAncID_\tAncID_Pop2\n"));
    }

    // Counts row: trimmed variant ID followed by aa/ab/bb cells.
    {
        std::ostringstream out;
        const std::vector<pophwe::GenotypeCounts> counts = {
            {1, 2, 3}, {0, 0, 0}, {18446744073709551615ULL, 0, 7}};
        pophwe::write_counts_row(out, "chr1_1_A_G", counts);
        CHECK_EQ(out.str(), std::string("chr1_1_A_G\t1/2/3\t0/0/0\t"
                                        "18446744073709551615/0/7\n"));
    }
    {
        // Writers must not depend on the stream's formatting flags/locale.
        std::ostringstream out;
        out << std::hex << std::setprecision(1) << std::scientific;
        pophwe::write_counts_row(out, "v1", {{1, 2, 3}});
        pophwe::write_hwe_header(out);
        CHECK_EQ(out.str(), std::string("v1\t1/2/3\n") + std::string(kHweHeader) + "\n");
    }

    // HWE header is exactly the frozen 14-column contract.
    {
        std::ostringstream out;
        pophwe::write_hwe_header(out);
        CHECK_EQ(out.str(), std::string(kHweHeader) + "\n");
        CHECK_EQ(split_tabs(kHweHeader).size(), std::size_t{14});
    }

    // HWE row: exact field order and per-column formatting.
    {
        pophwe::HweValues values;
        values.total = {393, 952, 1159};
        values.stratified_expected = {425.35, 887.30, 1191.35};
        values.het_excess = false;
        values.c_chi2 = 64.9969;
        values.e_chi2 = 119.1409;
        values.d_chi2 = -54.1440;
        values.p_chi2 = 12.9586;
        values.z_p = -3.5998;
        values.p_value = 3.18e-4;

        std::ostringstream out;
        pophwe::write_hwe_row(out, "chr1_817341_A_G", values);
        CHECK_EQ(out.str(),
                 std::string("chr1_817341_A_G\t393\t952\t1159\t425.35\t887.30\t1191.35\tFalse\t"
                             "64.9969\t119.1409\t-54.1440\t12.9586\t-3.5998\t3.18e-04\n"));

        values.het_excess = true;
        values.z_p = 0.0;
        values.p_value = 0.0;
        std::ostringstream out_true;
        pophwe::write_hwe_row(out_true, "v_true", values);
        CHECK_EQ(out_true.str(),
                 std::string("v_true\t393\t952\t1159\t425.35\t887.30\t1191.35\tTrue\t"
                             "64.9969\t119.1409\t-54.1440\t12.9586\t0.0000\t0.00e+00\n"));
    }
}

void test_small_hwe_run_and_filters() {
    TempDir temp;
    const auto input = temp.path() / "small_counts.tsv";
    const auto output = temp.path() / "small_hwe.tsv";

    write_text_file(input,
                    "VariantID\tAncID_G1\n"
                    "keep1\t10/20/10\n"
                    "too_small\t2/3/4\n"
                    "exact_min\t3/4/3\n"
                    "low_maf\t99/2/0\n"
                    "maf_equal\t0/4/196\n"
                    "just_pass_maf\t96/2/0\n"
                    "keep2\t20/40/20\n");

    pophwe::HweOptions options;  // defaults: min_pop_size 10, min_MAF 0.01
    CHECK_EQ(options.min_pop_size, std::size_t{10});
    CHECK_CLOSE(options.min_maf, 0.01, 1e-15);

    pophwe::HweRunInfo info;
    const pophwe::RunResult result =
        pophwe::run_hwe(input.string(), output.string(), options, info);
    CHECK(result.ok);
    if (!result.ok) {
        std::cerr << "  run_hwe error: " << result.error << '\n';
        return;
    }

    CHECK_EQ(info.groups, std::uint64_t{1});
    CHECK_EQ(info.rows_read, std::uint64_t{7});
    // too_small (N=9), low_maf (MAF ~0.0099) and maf_equal (p=4/400=0.01, so
    // MAF is exactly the 0.01 double and fails the strict > comparison) are
    // omitted. exact_min (N=10) and just_pass_maf (MAF ~0.0102) are kept.
    CHECK_EQ(info.rows_written, std::uint64_t{4});

    const auto lines = read_lines(output);
    CHECK_EQ(lines.size(), std::size_t{5});
    if (lines.size() != 5) {
        return;
    }
    CHECK_EQ(lines[0], std::string(kHweHeader));

    const std::vector<std::string> output_ids = {"keep1", "exact_min", "just_pass_maf", "keep2"};
    for (std::size_t i = 0; i < output_ids.size(); ++i) {
        const auto fields = split_tabs(lines[i + 1]);
        CHECK_EQ(fields.size(), std::size_t{14});
        if (!fields.empty()) {
            CHECK_EQ(fields[0], output_ids[i]);
        }
    }

    // One group with balanced frequencies reduces to the pooled test.
    CHECK_EQ(lines[1], std::string("keep1\t10\t20\t10\t10.00\t20.00\t10.00\tTrue\t0.0000\t"
                                   "0.0000\t0.0000\t0.0000\t0.0000\t1.00e+00"));
    // 3/4/3: S = (2.5, 5, 2.5), CChi2 = PChi2 = 0.4, Zp = +0.6325,
    // p = 0.527089... -> 5.27e-01, HetExc = False (4 < 5 expected AB).
    CHECK_EQ(lines[2], std::string("exact_min\t3\t4\t3\t2.50\t5.00\t2.50\tFalse\t0.4000\t"
                                   "0.0000\t0.4000\t0.4000\t0.6325\t5.27e-01"));
    CHECK_EQ(lines[4], std::string("keep2\t20\t40\t20\t20.00\t40.00\t20.00\tTrue\t0.0000\t"
                                   "0.0000\t0.0000\t0.0000\t0.0000\t1.00e+00"));

    // just_pass_maf (96/2/0) is the boundary row just above the MAF filter.
    {
        const auto fields = split_tabs(lines[3]);
        CHECK_EQ(fields.size(), std::size_t{14});
        if (fields.size() == 14) {
            CHECK_EQ(fields[1], std::string("96"));
            CHECK_EQ(fields[2], std::string("2"));
            CHECK_EQ(fields[3], std::string("0"));
            double p_chi2 = 0.0;
            double c_chi2 = 0.0;
            CHECK(parse_double_field(fields[8], c_chi2));
            CHECK(parse_double_field(fields[11], p_chi2));
            CHECK_CLOSE(p_chi2, c_chi2, 5e-5);  // one-group invariant, rounded to 4 decimals
        }
    }
}

void test_small_meta_run() {
    TempDir temp;
    const auto input = temp.path() / "meta_counts.tsv";
    const auto output = temp.path() / "meta.tsv";
    const auto strata = temp.path() / "meta_strata.tsv";

    write_text_file(input,
                    "VariantID\tAncID_G1\tAncID_G2\n"
                    "row1\t393/952/1159\t10/20/10\n"
                    "row2\t3/4/3\t4/3/3\n"
                    "row3\t10/20/10\t0/0/0\n"
                    "too_small\t2/3/4\t0/0/0\n"
                    "low_maf\t99/2/0\t99/1/0\n");

    pophwe::HweOptions options;  // defaults: min_pop_size 10, min_MAF 0.01
    pophwe::HweRunInfo info;
    const pophwe::RunResult result = pophwe::run_meta(
        input.string(), output.string(), options, strata.string(), info);
    CHECK(result.ok);
    if (!result.ok) {
        std::cerr << "  run_meta error: " << result.error << '\n';
        return;
    }
    CHECK_EQ(info.groups, std::uint64_t{2});
    CHECK_EQ(info.rows_read, std::uint64_t{5});
    CHECK_EQ(info.rows_written, std::uint64_t{3});

    const auto lines = read_lines(output);
    CHECK_EQ(lines.size(), std::size_t{4});
    if (lines.size() == 4) {
        CHECK_EQ(lines[0], std::string("VariantID\tNaa\tNab\tNbb\tHetExc\tZm\tZm2\tp-value"));
        CHECK_EQ(lines[1], std::string("row1\t403\t972\t1169\tFalse\t7.9446\t63.1160\t1.95e-15"));
        CHECK_EQ(lines[2], std::string("row2\t7\t7\t6\tFalse\t1.2296\t1.5118\t2.19e-01"));
        CHECK_EQ(lines[3], std::string("row3\t10\t20\t10\tTrue\t0.0000\t0.0000\t1.00e+00"));
    }

    const auto strata_lines = read_lines(strata);
    CHECK_EQ(strata_lines.size(), std::size_t{6});
    if (strata_lines.size() == 6) {
        CHECK_EQ(strata_lines[0], std::string("VariantID\tGroup\tNaa\tNab\tNbb\tExactP\tZ"));
        CHECK_EQ(strata_lines[1],
                 std::string("row1\tAncID_G1\t393\t952\t1159\t1.168167e-15\t8.007760"));
        CHECK_EQ(strata_lines[2],
                 std::string("row1\tAncID_G2\t10\t20\t10\t1.000000e+00\t0.000000"));
        CHECK_EQ(strata_lines[5],
                 std::string("row3\tAncID_G1\t10\t20\t10\t1.000000e+00\t0.000000"));
    }
}

void test_invalid_group_cells_contribute_zero() {
    TempDir temp;
    const auto input = temp.path() / "invalid_cells.tsv";
    const auto output = temp.path() / "invalid_hwe.tsv";

    // Each row has group A as the malformed cell and group B as valid 10/20/10,
    // except where noted. Malformed A must contribute zero; leading zeros and
    // surrounding whitespace are valid because the cell is trimmed and digits
    // are parsed as decimal.
    write_text_file(
        input,
        "VariantID\tAncID_A\tAncID_B\n"
        "bad_digits\tfoo\t10/20/10\n"
        "two_parts\t1/2\t10/20/10\n"
        "four_parts\t1/2/3/4\t10/20/10\n"
        "empty_part\t1//3\t10/20/10\n"
        "negative\t-1/2/3\t10/20/10\n"
        "plus_sign\t+10/20/10\t10/20/10\n"
        "inner_space\t1 /2/3\t10/20/10\n"
        "slash_only\t///\t10/20/10\n"
        "zero_group\t0/0/0\t10/20/10\n"
        "leading_zero\t010/020/010\t10/20/10\n"
        "trimmed_cell\t 10/20/10 \t 10/20/10 \n"
        "empty_group\t\t10/20/10\n");

    pophwe::HweRunInfo info;
    const pophwe::RunResult result =
        pophwe::run_hwe(input.string(), output.string(), pophwe::HweOptions{}, info);
    CHECK(result.ok);
    if (!result.ok) {
        std::cerr << "  run_hwe error: " << result.error << '\n';
        return;
    }

    const std::vector<std::string> expected_ids = {
        "bad_digits", "two_parts", "four_parts", "empty_part", "negative", "plus_sign",
        "inner_space", "slash_only", "zero_group", "leading_zero", "trimmed_cell",
        "empty_group"};
    // The two rows with both cells valid pool to 20/40/20; all others pool to
    // 10/20/10 because the malformed cell contributes nothing.
    const std::vector<std::string> expected_n = {"10/20/10", "10/20/10", "10/20/10", "10/20/10",
                                                 "10/20/10", "10/20/10", "10/20/10", "10/20/10",
                                                 "10/20/10", "20/40/20", "20/40/20", "10/20/10"};

    CHECK_EQ(info.groups, std::uint64_t{2});
    CHECK_EQ(info.rows_read, std::uint64_t{12});
    CHECK_EQ(info.rows_written, std::uint64_t{12});
    const auto lines = read_lines(output);
    CHECK_EQ(lines.size(), std::size_t{13});
    if (lines.size() != 13) {
        return;
    }
    CHECK_EQ(lines[0], std::string(kHweHeader));

    for (std::size_t i = 0; i < expected_ids.size(); ++i) {
        const auto fields = split_tabs(lines[i + 1]);
        CHECK_EQ(fields.size(), std::size_t{14});
        if (fields.size() != 14) {
            continue;
        }
        CHECK_EQ(fields[0], expected_ids[i]);
        CHECK_EQ(fields[1] + "/" + fields[2] + "/" + fields[3], expected_n[i]);
    }

    // bad_digits has the same pooled counts and the same single contributing
    // group as a plain 10/20/10 row, so its statistics must match keep1.
    const auto bad_fields = split_tabs(lines[1]);
    CHECK_EQ(bad_fields[4], std::string("10.00"));
    CHECK_EQ(bad_fields[5], std::string("20.00"));
    CHECK_EQ(bad_fields[6], std::string("10.00"));
    CHECK_EQ(bad_fields[7], std::string("True"));
    CHECK_EQ(bad_fields[13], std::string("1.00e+00"));
}

void test_error_handling() {
    TempDir temp;

    // Missing input file.
    {
        pophwe::HweRunInfo info;
        const auto result = pophwe::run_hwe((temp.path() / "missing.tsv").string(),
                                            (temp.path() / "missing_out.tsv").string(),
                                            pophwe::HweOptions{}, info);
        CHECK(!result.ok);
        CHECK(result.error.find("missing.tsv") != std::string::npos);
        CHECK(result.error.find("cannot open counts file") != std::string::npos);
    }

    // Too few fields on data line 2 (physical line 3): a useful error, no exit().
    {
        const auto input = temp.path() / "few_fields.tsv";
        const auto output = temp.path() / "few_fields_out.tsv";
        write_text_file(input,
                        "VariantID\tAncID_A\tAncID_B\n"
                        "v1\t1/2/3\t4/5/6\n"
                        "v2\t1/2/3\n");
        pophwe::HweRunInfo info;
        const auto result =
            pophwe::run_hwe(input.string(), output.string(), pophwe::HweOptions{}, info);
        CHECK(!result.ok);
        CHECK(result.error.find("few_fields.tsv") != std::string::npos);
        CHECK(result.error.find("line 3") != std::string::npos);
        CHECK(result.error.find("has 2 tab-separated fields, expected 3") != std::string::npos);
        CHECK_EQ(info.groups, std::uint64_t{2});
        CHECK_EQ(info.rows_read, std::uint64_t{2});
        CHECK_EQ(info.rows_written, std::uint64_t{1});
    }

    // Too many fields.
    {
        const auto input = temp.path() / "extra_field.tsv";
        write_text_file(input,
                        "VariantID\tAncID_A\n"
                        "v1\t1/2/3\textra\n");
        pophwe::HweRunInfo info;
        const auto result = pophwe::run_hwe(input.string(),
                                            (temp.path() / "extra_field_out.tsv").string(),
                                            pophwe::HweOptions{}, info);
        CHECK(!result.ok);
        CHECK(result.error.find("line 2") != std::string::npos);
        CHECK(result.error.find("has 3 tab-separated fields, expected 2") != std::string::npos);
    }

    // A blank data line has one empty field, so it is a structural error.
    {
        const auto input = temp.path() / "blank_line.tsv";
        write_text_file(input,
                        "VariantID\tAncID_A\tAncID_B\n"
                        "v1\t1/2/3\t4/5/6\n"
                        "\n");
        pophwe::HweRunInfo info;
        const auto result = pophwe::run_hwe(input.string(),
                                            (temp.path() / "blank_line_out.tsv").string(),
                                            pophwe::HweOptions{}, info);
        CHECK(!result.ok);
        CHECK(result.error.find("line 3 has 1 tab-separated fields, expected 3") !=
              std::string::npos);
    }

    // A counts digit string that cannot fit in 64 bits is an error, not a wrap.
    {
        const auto input = temp.path() / "overflow.tsv";
        write_text_file(input,
                        "VariantID\tAncID_A\n"
                        "v1\t18446744073709551616/1/1\n");
        pophwe::HweRunInfo info;
        const auto result = pophwe::run_hwe(input.string(),
                                            (temp.path() / "overflow_out.tsv").string(),
                                            pophwe::HweOptions{}, info);
        CHECK(!result.ok);
        CHECK(result.error.find("line 2") != std::string::npos);
        CHECK(result.error.find("too large") != std::string::npos);
    }

    // Empty file: missing header.
    {
        const auto input = temp.path() / "empty.tsv";
        const auto output = temp.path() / "empty_out.tsv";
        write_text_file(input, "");
        pophwe::HweRunInfo info;
        const auto result =
            pophwe::run_hwe(input.string(), output.string(), pophwe::HweOptions{}, info);
        CHECK(!result.ok);
        CHECK(result.error.find("empty") != std::string::npos);
        CHECK(!std::filesystem::exists(output));
    }

    // Unwritable output path (missing parent directory).
    {
        const auto input = temp.path() / "valid.tsv";
        write_text_file(input,
                        "VariantID\tAncID_A\n"
                        "v1\t10/20/10\n");
        const auto output = temp.path() / "no_such_directory" / "out.tsv";
        pophwe::HweRunInfo info;
        const auto result =
            pophwe::run_hwe(input.string(), output.string(), pophwe::HweOptions{}, info);
        CHECK(!result.ok);
        CHECK(result.error.find("cannot open output file") != std::string::npos);
        CHECK(result.error.find("no_such_directory") != std::string::npos);
    }

    // Header-only file: success with zero data rows and a header-only output.
    {
        const auto input = temp.path() / "header_only.tsv";
        const auto output = temp.path() / "header_only_out.tsv";
        write_text_file(input, "VariantID\tAncID_Pop101\tAncID_Pop102\n");
        pophwe::HweRunInfo info;
        const auto result =
            pophwe::run_hwe(input.string(), output.string(), pophwe::HweOptions{}, info);
        CHECK(result.ok);
        CHECK_EQ(info.groups, std::uint64_t{2});
        CHECK_EQ(info.rows_read, std::uint64_t{0});
        CHECK_EQ(info.rows_written, std::uint64_t{0});
        const auto lines = read_lines(output);
        CHECK_EQ(lines.size(), std::size_t{1});
        if (!lines.empty()) {
            CHECK_EQ(lines[0], std::string(kHweHeader));
        }
    }

    // A header with no group columns is legal; with the default filter every
    // data row is omitted because N=0 < min_pop_size.
    {
        const auto input = temp.path() / "zero_groups.tsv";
        const auto output = temp.path() / "zero_groups_out.tsv";
        write_text_file(input,
                        "VariantID\n"
                        "v1\n");
        pophwe::HweRunInfo info;
        const auto result =
            pophwe::run_hwe(input.string(), output.string(), pophwe::HweOptions{}, info);
        CHECK(result.ok);
        CHECK_EQ(info.groups, std::uint64_t{0});
        CHECK_EQ(info.rows_read, std::uint64_t{1});
        CHECK_EQ(info.rows_written, std::uint64_t{0});
        CHECK_EQ(read_lines(output).size(), std::size_t{1});
    }
}

void test_baseline_22_groups(int argc, char** argv) {
    const auto input =
        find_repo_file("medium_testing/output/TgpAncSnps1kCntsSp.txt", argc, argv);
    CHECK(!input.empty());
    if (input.empty()) {
        std::cerr << "  cannot locate medium_testing/output/TgpAncSnps1kCntsSp.txt by walking up "
                     "from the working directory\n";
        return;
    }
    const auto baseline =
        find_repo_file("medium_testing/output/TgpAncSnps1kMrg10Hwe.txt", argc, argv);
    CHECK(!baseline.empty());
    if (baseline.empty()) {
        std::cerr << "  cannot locate medium_testing/output/TgpAncSnps1kMrg10Hwe.txt\n";
        return;
    }

    TempDir temp;
    const auto output = temp.path() / "baseline_hwe.tsv";
    pophwe::HweRunInfo info;
    const pophwe::RunResult result =
        pophwe::run_hwe(input.string(), output.string(), pophwe::HweOptions{}, info);
    CHECK(result.ok);
    if (!result.ok) {
        std::cerr << "  run_hwe error: " << result.error << '\n';
        return;
    }

    CHECK_EQ(info.groups, std::uint64_t{22});
    // The 22-group input has 1000 data rows; 946 pass the default filters.
    CHECK_EQ(info.rows_read, std::uint64_t{1000});
    CHECK_EQ(info.rows_written, std::uint64_t{946});

    const auto actual_lines = read_lines(output);
    const auto baseline_lines = read_lines(baseline);
    CHECK_EQ(baseline_lines.size(), std::size_t{947});
    CHECK_EQ(actual_lines.size(), std::size_t{947});
    if (actual_lines.size() != 947 || baseline_lines.size() != 947) {
        return;
    }

    CHECK_EQ(actual_lines[0], baseline_lines[0]);
    CHECK_EQ(actual_lines[0], std::string(kHweHeader));

    // The baseline row is the worked example from the porting plan.
    CHECK_EQ(baseline_lines[1].substr(0, 16), std::string("chr1_817341_A_G\t"));
    CHECK_EQ(actual_lines[1], baseline_lines[1]);

    const auto fields = split_tabs(actual_lines[1]);
    CHECK_EQ(fields.size(), std::size_t{14});
    if (fields.size() == 14) {
        const std::vector<std::string> expected_fields = {
            "chr1_817341_A_G", "393",   "952",    "1159",   "425.35",  "887.30", "1191.35",
            "False",          "64.9969", "119.1409", "-54.1440", "12.9586", "-3.5998", "3.18e-04"};
        for (std::size_t i = 0; i < expected_fields.size(); ++i) {
            CHECK_EQ(fields[i], expected_fields[i]);
        }
        // Explicit numeric checks independent of the exact text.
        double c_chi2 = 0.0;
        double e_chi2 = 0.0;
        double d_chi2 = 0.0;
        double p_chi2 = 0.0;
        double z_p = 0.0;
        double p_value = 0.0;
        CHECK(parse_double_field(fields[8], c_chi2));
        CHECK(parse_double_field(fields[9], e_chi2));
        CHECK(parse_double_field(fields[10], d_chi2));
        CHECK(parse_double_field(fields[11], p_chi2));
        CHECK(parse_double_field(fields[12], z_p));
        CHECK(parse_double_field(fields[13], p_value));
        CHECK_CLOSE(c_chi2, 64.9969, 1e-4);
        CHECK_CLOSE(e_chi2, 119.1409, 1e-4);
        CHECK_CLOSE(d_chi2, -54.1440, 1e-4);
        CHECK_CLOSE(p_chi2, 12.9586, 1e-4);
        CHECK_CLOSE(z_p, -3.5998, 1e-4);
        CHECK_CLOSE(p_value, 3.18e-4, 5e-7);
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        test_formatting_and_writers();
        test_small_hwe_run_and_filters();
        test_small_meta_run();
        test_invalid_group_cells_contribute_zero();
        test_error_handling();
        test_baseline_22_groups(argc, argv);
    } catch (const std::exception& ex) {
        std::cerr << "FATAL: " << ex.what() << '\n';
        return 1;
    }

    std::cout << (g_failures == 0 ? "PASS" : "FAIL") << ": " << (g_checks - g_failures) << "/"
              << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
