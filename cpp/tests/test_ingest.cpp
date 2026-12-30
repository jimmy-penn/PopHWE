#include "pophwe/ingest.hpp"

#if __has_include(<zlib.h>)
#include <zlib.h>
#define POPHWE_TEST_HAVE_ZLIB 1
#else
#define POPHWE_TEST_HAVE_ZLIB 0
#endif

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace {

using pophwe::CountsOptions;
using pophwe::CountsRunInfo;
using pophwe::GroupSize;
using pophwe::RunResult;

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

#define CHECK(expression) check_true((expression), #expression, __FILE__, __LINE__)
#define CHECK_EQ(actual, expected) \
    check_equal((actual), (expected), #actual " == " #expected, __FILE__, __LINE__)

std::string visible_snippet(std::string_view text) {
    std::string result;
    result.reserve(text.size() * 2);
    for (const char ch : text) {
        switch (ch) {
            case '\r':
                result += "\\r";
                break;
            case '\n':
                result += "\\n";
                break;
            case '\t':
                result += "\\t";
                break;
            default:
                if (static_cast<unsigned char>(ch) < 0x20 ||
                    static_cast<unsigned char>(ch) >= 0x7f) {
                    result += "\\x";
                    constexpr char kHex[] = "0123456789abcdef";
                    result.push_back(kHex[(static_cast<unsigned char>(ch) >> 4) & 0x0f]);
                    result.push_back(kHex[static_cast<unsigned char>(ch) & 0x0f]);
                } else {
                    result.push_back(ch);
                }
                break;
        }
    }
    return result;
}

void check_bytes_equal(const std::string& actual, const std::string& expected,
                       const char* description, const char* file, int line) {
    ++g_checks;
    if (actual == expected) {
        return;
    }

    const std::size_t limit = std::min(actual.size(), expected.size());
    std::size_t offset = 0;
    while (offset < limit && actual[offset] == expected[offset]) {
        ++offset;
    }
    const std::size_t context_begin = offset >= 24 ? offset - 24 : 0;
    const std::size_t actual_end = std::min(actual.size(), offset + 24);
    const std::size_t expected_end = std::min(expected.size(), offset + 24);
    std::ostringstream message;
    message << description << "\n  byte offset: " << offset
            << "\n  actual size: " << actual.size()
            << "\n  expected size: " << expected.size()
            << "\n  actual:   \""
            << visible_snippet(std::string_view(actual).substr(
                   context_begin, actual_end - context_begin))
            << "\"\n  expected: \""
            << visible_snippet(std::string_view(expected).substr(
                   context_begin, expected_end - context_begin))
            << "\"";
    report_failure(message.str(), file, line);
}

#define CHECK_BYTES(actual, expected, description) \
    check_bytes_equal((actual), (expected), (description), __FILE__, __LINE__)

// RAII temporary directory under the platform's temp directory.
class TempDir {
public:
    TempDir() {
        const auto base = std::filesystem::temp_directory_path();
        const auto stamp = static_cast<unsigned long long>(
            std::chrono::steady_clock::now().time_since_epoch().count());
        std::error_code error;
        for (int attempt = 0; attempt < 1000; ++attempt) {
            auto candidate = base / ("pophwe_ingest_test_" + std::to_string(stamp) + "_" +
                                     std::to_string(attempt));
            if (std::filesystem::create_directory(candidate, error)) {
                path_ = std::move(candidate);
                return;
            }
            if (error) {
                throw std::runtime_error("cannot create temporary directory under '" +
                                         base.string() + "': " + error.message());
            }
        }
        throw std::runtime_error("cannot create a unique temporary directory");
    }

    ~TempDir() {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }

    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;

    [[nodiscard]] const std::filesystem::path& path() const noexcept { return path_; }

private:
    std::filesystem::path path_;
};

// Walk up from the working directory, the executable, and the source file so
// the test works both from the repository root and through CTest.
std::filesystem::path find_repo_file(const std::string& relative, int argc, char** argv) {
    std::vector<std::filesystem::path> starts;
    std::error_code error;
    const auto cwd = std::filesystem::current_path(error);
    if (!error) {
        starts.push_back(cwd);
    }
    if (argc > 0 && argv != nullptr && argv[0] != nullptr) {
        std::error_code executable_error;
        const auto executable =
            std::filesystem::absolute(std::filesystem::path(argv[0]), executable_error);
        if (!executable_error) {
            starts.push_back(executable.parent_path());
        }
    }
    {
        std::error_code source_error;
        const auto source =
            std::filesystem::absolute(std::filesystem::path(__FILE__), source_error);
        if (!source_error) {
            starts.push_back(source.parent_path());
        }
    }

    for (const auto& start : starts) {
        auto directory = start;
        for (int depth = 0; depth < 10; ++depth) {
            const auto candidate = directory / relative;
            std::error_code exists_error;
            if (std::filesystem::is_regular_file(candidate, exists_error) &&
                !exists_error) {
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

bool read_file_bytes(const std::filesystem::path& file, std::string& bytes) {
    std::ifstream input(file, std::ios::binary);
    if (!input) {
        return false;
    }
    std::ostringstream buffer;
    buffer << input.rdbuf();
    if (input.bad()) {
        return false;
    }
    bytes = buffer.str();
    return true;
}

bool read_lines(const std::filesystem::path& file, std::vector<std::string>& lines) {
    std::ifstream input(file, std::ios::binary);
    if (!input) {
        return false;
    }
    lines.clear();
    std::string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        lines.push_back(line);
    }
    if (input.bad()) {
        return false;
    }
    return true;
}

bool write_file_bytes(const std::filesystem::path& file, std::string_view bytes) {
    std::ofstream output(file, std::ios::binary | std::ios::trunc);
    if (!output) {
        return false;
    }
    output.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    output.close();
    return static_cast<bool>(output);
}

#if !POPHWE_TEST_HAVE_ZLIB
std::uint32_t crc32_value(std::string_view bytes) {
    std::uint32_t crc = 0xffffffffu;
    for (const char ch : bytes) {
        crc ^= static_cast<unsigned char>(ch);
        for (int bit = 0; bit < 8; ++bit) {
            crc = (crc >> 1) ^ (0xedb88320u & (0u - (crc & 1u)));
        }
    }
    return crc ^ 0xffffffffu;
}

void append_little_endian_16(std::string& output, std::uint16_t value) {
    output.push_back(static_cast<char>(value & 0xffu));
    output.push_back(static_cast<char>((value >> 8) & 0xffu));
}

void append_little_endian_32(std::string& output, std::uint32_t value) {
    output.push_back(static_cast<char>(value & 0xffu));
    output.push_back(static_cast<char>((value >> 8) & 0xffu));
    output.push_back(static_cast<char>((value >> 16) & 0xffu));
    output.push_back(static_cast<char>((value >> 24) & 0xffu));
}

// Minimal gzip writer using stored deflate blocks.  This fallback is used
// when the test is built by a CMake target that does not propagate zlib's
// include directory to the test executable.
std::string gzip_stored(std::string_view bytes) {
    std::string output;
    output.reserve(bytes.size() + 32);
    output.push_back(static_cast<char>(0x1f));
    output.push_back(static_cast<char>(0x8b));
    output.push_back(static_cast<char>(0x08));
    output.push_back(static_cast<char>(0x00));
    append_little_endian_32(output, 0);
    output.push_back(static_cast<char>(0x00));
    output.push_back(static_cast<char>(0xff));

    std::size_t offset = 0;
    for (;;) {
        const std::size_t remaining = bytes.size() - offset;
        const std::size_t chunk = remaining > 65535 ? 65535 : remaining;
        const bool final_block = offset + chunk == bytes.size();
        output.push_back(final_block ? static_cast<char>(0x01)
                                     : static_cast<char>(0x00));
        const auto length = static_cast<std::uint16_t>(chunk);
        append_little_endian_16(output, length);
        append_little_endian_16(output, static_cast<std::uint16_t>(~length));
        output.append(bytes.data() + offset, chunk);
        offset += chunk;
        if (final_block) {
            break;
        }
    }

    append_little_endian_32(output, crc32_value(bytes));
    append_little_endian_32(output, static_cast<std::uint32_t>(bytes.size()));
    return output;
}
#endif

// Return one complete gzip member (with its CRC/ISIZE trailer) for bytes.
// Concatenating several results builds a valid multi-member gzip stream, and
// prefixes of a result simulate truncated input.
std::string gzip_member(std::string_view bytes) {
#if POPHWE_TEST_HAVE_ZLIB
    z_stream stream{};
    if (deflateInit2(&stream, Z_DEFAULT_COMPRESSION, Z_DEFLATED, 15 + 16, 8,
                     Z_DEFAULT_STRATEGY) != Z_OK) {
        return {};
    }
    const char* data = bytes.empty() ? "" : bytes.data();
    stream.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(data));
    stream.avail_in = static_cast<uInt>(bytes.size());
    std::string output;
    std::array<unsigned char, 4096> buffer{};
    int result = Z_OK;
    do {
        stream.next_out = buffer.data();
        stream.avail_out = static_cast<uInt>(buffer.size());
        result = deflate(&stream, Z_FINISH);
        if (result == Z_STREAM_ERROR) {
            (void)deflateEnd(&stream);
            return {};
        }
        output.append(reinterpret_cast<const char*>(buffer.data()),
                      buffer.size() - stream.avail_out);
    } while (result != Z_STREAM_END);
    (void)deflateEnd(&stream);
    return output;
#else
    return gzip_stored(bytes);
#endif
}

bool write_gzip_file(const std::filesystem::path& file, std::string_view bytes) {
#if POPHWE_TEST_HAVE_ZLIB
    gzFile handle = gzopen(file.string().c_str(), "wb");
    if (handle == nullptr) {
        return false;
    }

    std::size_t written = 0;
    while (written < bytes.size()) {
        const std::size_t remaining = bytes.size() - written;
        const unsigned chunk = static_cast<unsigned>(
            remaining > (1u << 20) ? (1u << 20) : remaining);
        const int count = gzwrite(handle, bytes.data() + written, chunk);
        if (count <= 0) {
            (void)gzclose(handle);
            return false;
        }
        written += static_cast<std::size_t>(count);
    }
    return gzclose(handle) == Z_OK;
#else
    return write_file_bytes(file, gzip_stored(bytes));
#endif
}

// Build a SNP-major PLINK .bed payload from per-variant two-bit genotype
// codes.  Unused padding bits in the final byte of each variant are set so
// the decoder is tested for ignoring them.
std::string plink_bed_bytes(
    std::size_t sample_count,
    const std::vector<std::vector<unsigned char>>& variants) {
    const std::size_t bytes_per_variant = (sample_count + 3) / 4;
    std::string bytes;
    bytes.reserve(3 + variants.size() * bytes_per_variant);
    bytes.push_back(static_cast<char>(0x6c));
    bytes.push_back(static_cast<char>(0x1b));
    bytes.push_back(static_cast<char>(0x01));
    for (const auto& codes : variants) {
        const std::size_t offset = bytes.size();
        bytes.resize(offset + bytes_per_variant, '\0');
        for (std::size_t i = 0; i < sample_count; ++i) {
            const unsigned code = i < codes.size() ? codes[i] : 1u;
            const unsigned char packed =
                static_cast<unsigned char>(code << (2 * (i % 4)));
            bytes[offset + i / 4] =
                static_cast<char>(static_cast<unsigned char>(bytes[offset + i / 4]) |
                                  packed);
        }
        const std::size_t remaining = sample_count % 4;
        if (remaining != 0) {
            const unsigned mask = ~((1u << (remaining * 2)) - 1u) & 0xffu;
            bytes[offset + bytes_per_variant - 1] = static_cast<char>(
                static_cast<unsigned char>(bytes[offset + bytes_per_variant - 1]) |
                static_cast<unsigned char>(mask));
        }
    }
    return bytes;
}

bool write_plink_set(const std::filesystem::path& base, std::string_view fam_text,
                     std::string_view bim_text, std::string_view bed_bytes) {
    return write_file_bytes(base.string() + ".fam", fam_text) &&
           write_file_bytes(base.string() + ".bim", bim_text) &&
           write_file_bytes(base.string() + ".bed", bed_bytes);
}

bool labels_and_sizes_match(const CountsRunInfo& info,
                            const std::vector<std::string>& labels,
                            const std::vector<std::uint64_t>& sizes) {
    if (info.group_sizes.size() != labels.size() || labels.size() != sizes.size()) {
        return false;
    }
    for (std::size_t i = 0; i < labels.size(); ++i) {
        if (info.group_sizes[i].label != labels[i] ||
            info.group_sizes[i].samples != sizes[i]) {
            return false;
        }
    }
    return true;
}

void test_grafanc_merge5_byte_exact(const std::filesystem::path& root,
                                    const std::filesystem::path& temp) {
    const auto vcf = root / "medium_testing/input/TgpAncSnps1k.vcf.gz";
    const auto populations = root / "medium_testing/input/Tgp282k_pops.txt";
    const auto merge_list = root / "medium_testing/input/MergeList01.txt";
    const auto expected_file =
        root / "medium_testing/output/TgpAncSnps1kMrg10Cnts.txt";
    const auto output = temp / "grafanc_merge5_counts.tsv";

    CountsOptions options;
    options.num_mix_groups = 5;
    options.use_groups = true;
    options.merge_list = merge_list.string();

    CountsRunInfo info;
    const RunResult result =
        pophwe::run_counts(vcf.string(), populations.string(), output.string(), options,
                           info);
    CHECK(result.ok);
    if (!result.ok) {
        report_failure("GrafAnc merge-5 run failed: " + result.error, __FILE__, __LINE__);
        return;
    }

    CHECK_EQ(info.groups, std::size_t{10});
    CHECK_EQ(info.vcf_samples, std::size_t{2504});
    CHECK_EQ(info.pop_table_samples, std::size_t{2504});
    CHECK_EQ(info.unassigned_vcf_samples, std::size_t{0});
    CHECK_EQ(info.excluded_samples, std::size_t{0});
    CHECK_EQ(info.variants_read, std::uint64_t{1000});
    CHECK_EQ(info.variants_written, std::uint64_t{1000});
    CHECK(info.output_written);

    const std::vector<std::string> expected_labels = {
        "10000", "10705", "30000", "40000", "50000",
        "60101", "60102", "60201", "60303", "80000"};
    bool labels_match = info.group_sizes.size() == expected_labels.size();
    if (labels_match) {
        for (std::size_t i = 0; i < expected_labels.size(); ++i) {
            if (info.group_sizes[i].label != expected_labels[i]) {
                labels_match = false;
                break;
            }
        }
    }
    CHECK(labels_match);

    std::uint64_t sample_total = 0;
    for (const auto& group : info.group_sizes) {
        sample_total += group.samples;
    }
    CHECK_EQ(sample_total, std::uint64_t{2504});

    std::string actual;
    std::string expected;
    CHECK(read_file_bytes(output, actual));
    CHECK(read_file_bytes(expected_file, expected));
    // Python's text writer emits CRLF on Windows and LF elsewhere; compare the
    // logical TSV content so this fixture is portable across hosts.
    actual.erase(std::remove(actual.begin(), actual.end(), '\r'), actual.end());
    expected.erase(std::remove(expected.begin(), expected.end(), '\r'), expected.end());
    CHECK_BYTES(actual, expected,
                "GrafAnc merge-5 counts must equal the legacy baseline line content");
}

void test_generic_merge(const std::filesystem::path& root,
                        const std::filesystem::path& temp) {
    const auto vcf = root / "medium_testing/input/TgpAncSnps1k.vcf.gz";
    const auto populations = root / "medium_testing/input/TgpSmpPops.txt";
    const auto merge_list = root / "medium_testing/input/MergeList03.txt";
    const auto expected_file =
        root / "medium_testing/output/TgpAncSnps1kCntsSp.txt";
    const auto output = temp / "generic_merge_counts.tsv";

    CountsOptions options;
    options.use_groups = true;
    options.merge_list = merge_list.string();

    CountsRunInfo info;
    const RunResult result =
        pophwe::run_counts(vcf.string(), populations.string(), output.string(), options,
                           info);
    CHECK(result.ok);
    if (!result.ok) {
        report_failure("generic merge run failed: " + result.error, __FILE__, __LINE__);
        return;
    }

    CHECK_EQ(info.groups, std::size_t{22});
    CHECK_EQ(info.vcf_samples, std::size_t{2504});
    CHECK_EQ(info.pop_table_samples, std::size_t{2504});
    CHECK_EQ(info.unassigned_vcf_samples, std::size_t{0});
    CHECK_EQ(info.excluded_samples, std::size_t{0});
    CHECK_EQ(info.variants_read, std::uint64_t{1000});
    CHECK_EQ(info.variants_written, std::uint64_t{1000});
    CHECK(info.output_written);
    CHECK_EQ(info.group_sizes.size(), std::size_t{22});

    std::uint64_t sample_total = 0;
    for (const auto& group : info.group_sizes) {
        sample_total += group.samples;
    }
    CHECK_EQ(sample_total, std::uint64_t{2504});

    std::vector<std::string> actual_lines;
    std::vector<std::string> expected_lines;
    CHECK(read_lines(output, actual_lines));
    CHECK(read_lines(expected_file, expected_lines));
    CHECK(actual_lines == expected_lines);
}

void test_synthetic_missing_samples_and_gt_subfield(
    const std::filesystem::path& temp) {
    const auto vcf = temp / "synthetic.vcf.gz";
    const auto populations = temp / "synthetic.pops.txt";
    const auto output = temp / "synthetic_counts.tsv";
    const auto preview_output = temp / "synthetic_preview.tsv";

    // CRLF is intentional: it exercises the gzip line reader's CRLF support.
    // S2 and S4 have no population row; their genotypes must not shift S3/S5.
    // GT is first in one variant, second in another, and first in FORMAT-only
    // on the third variant; unsupported and missing genotypes must be skipped.
    const std::string vcf_text =
        "##fileformat=VCFv4.2\r\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tS5\r\n"
        "1\t100\trs123\tA\tG\t.\t.\t.\tDP:GT:AD\t10:0/0:1,2\t20:0/1:1,2\t"
        "30:1/1:0,2\t40:0/1:1,1\t50:0/0:2,2\r\n"
        "1\t200\t.\tC\tT\t.\t.\t.\tDP:GT\t10:0/1\t20:1/1\t30:./.\t40:0|1\t"
        "50:1/0\r\n"
        "1\t300\t.\tG\tA\t.\t.\t.\tGT\t0/2\t.\t1/1\t0/0\t1/1\r\n";
    const std::string population_text =
        "Sample\tPopulation\r\nS1\tPopA\r\nS3\tPopB\r\nS5\tPopA\r\n";

    CHECK(write_gzip_file(vcf, vcf_text));
    CHECK(write_file_bytes(populations, population_text));

    CountsOptions options;
    options.use_groups = true;

    CountsRunInfo info;
    const RunResult result =
        pophwe::run_counts(vcf.string(), populations.string(), output.string(), options,
                           info);
    CHECK(result.ok);
    if (!result.ok) {
        report_failure("synthetic run failed: " + result.error, __FILE__, __LINE__);
        return;
    }

    CHECK_EQ(info.vcf_samples, std::size_t{5});
    CHECK_EQ(info.pop_table_samples, std::size_t{3});
    CHECK_EQ(info.unassigned_vcf_samples, std::size_t{2});
    CHECK_EQ(info.excluded_samples, std::size_t{0});
    CHECK_EQ(info.groups, std::size_t{2});
    CHECK_EQ(info.variants_read, std::uint64_t{3});
    CHECK_EQ(info.variants_written, std::uint64_t{3});
    CHECK(info.output_written);

    const std::vector<std::string> expected_labels = {"PopA", "PopB"};
    const std::vector<std::uint64_t> expected_sizes = {2, 1};
    CHECK(labels_and_sizes_match(info, expected_labels, expected_sizes));

    const std::vector<std::string> expected_lines = {
        "VariantID\tAncID_PopA\tAncID_PopB",
        "rs123\t2/0/0\t0/0/1",
        "1_200_C_T\t0/2/0\t0/0/0",
        "1_300_G_A\t0/0/1\t0/0/1"};
    std::vector<std::string> actual_lines;
    CHECK(read_lines(output, actual_lines));
    CHECK(actual_lines == expected_lines);

    // Preview mode computes the same plan but stops after the header and
    // sample-table validation: it never reads variant records and creates no
    // file.
    CountsOptions preview_options;
    preview_options.use_groups = false;
    CountsRunInfo preview_info;
    const RunResult preview_result =
        pophwe::run_counts(vcf.string(), populations.string(),
                           preview_output.string(), preview_options, preview_info);
    CHECK(preview_result.ok);
    if (!preview_result.ok) {
        report_failure("synthetic preview run failed: " + preview_result.error, __FILE__,
                       __LINE__);
        return;
    }
    CHECK_EQ(preview_info.groups, std::size_t{2});
    CHECK_EQ(preview_info.variants_read, std::uint64_t{0});
    CHECK_EQ(preview_info.variants_written, std::uint64_t{0});
    CHECK(!preview_info.output_written);
    CHECK(!std::filesystem::exists(preview_output));
}

void test_validation_errors(const std::filesystem::path& temp) {
    const auto vcf = temp / "validation.vcf.gz";
    const auto populations = temp / "validation.pops.txt";
    const auto duplicate_populations = temp / "validation_duplicate.pops.txt";
    const auto merge_duplicate = temp / "validation_duplicate_merge.txt";
    const auto merge_unknown_target = temp / "validation_unknown_target.txt";
    const auto output = temp / "validation_counts.tsv";

    const std::string vcf_text =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\n";
    const std::string population_text =
        "Sample\tPopulation\nS1\tPopA\nS2\tPopB\n";
    const std::string duplicate_population_text =
        "Sample\tPopulation\nS1\tPopA\nS1\tPopB\nS2\tPopB\n";
    const std::string duplicate_merge_text =
        "Ancestries\tMergeTo\nPopA\tPopB\nPopA\tPopB\n";
    const std::string unknown_target_text =
        "Ancestries\tMergeTo\nPopA\tPopMissing\n";

    CHECK(write_gzip_file(vcf, vcf_text));
    CHECK(write_file_bytes(populations, population_text));
    CHECK(write_file_bytes(duplicate_populations, duplicate_population_text));
    CHECK(write_file_bytes(merge_duplicate, duplicate_merge_text));
    CHECK(write_file_bytes(merge_unknown_target, unknown_target_text));

    CountsOptions options;
    options.use_groups = false;

    // Duplicate sample IDs in the population table are an error.
    {
        CountsRunInfo duplicate_info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), duplicate_populations.string(),
                               output.string(), options, duplicate_info);
        CHECK(!result.ok);
        CHECK(result.error.find("Duplicate sample ID") != std::string::npos);
    }

    // Each source group may appear only once in a merge list.
    {
        CountsOptions merge_options = options;
        merge_options.merge_list = merge_duplicate.string();
        CountsRunInfo merge_info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               merge_options, merge_info);
        CHECK(!result.ok);
        CHECK(result.error.find("already assigned") != std::string::npos);
    }

    // A non-exclusion merge target must exist in the current group set.
    {
        CountsOptions merge_options = options;
        merge_options.merge_list = merge_unknown_target.string();
        CountsRunInfo merge_info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               merge_options, merge_info);
        CHECK(!result.ok);
        CHECK(result.error.find("not found in the current ancestry groups") !=
              std::string::npos);
    }

    // --num_mix_groups is constrained to 1..100.
    {
        CountsOptions mix_options = options;
        mix_options.num_mix_groups = 0;
        CountsRunInfo mix_info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               mix_options, mix_info);
        CHECK(!result.ok);
    }
    {
        CountsOptions mix_options = options;
        mix_options.num_mix_groups = 101;
        CountsRunInfo mix_info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               mix_options, mix_info);
        CHECK(!result.ok);
    }

    CHECK(!std::filesystem::exists(output));
}

void test_gzip_validation(const std::filesystem::path& temp) {
    const auto populations = temp / "gzip.pops.txt";
    const auto single_output = temp / "gzip_single_counts.tsv";
    const auto multi_output = temp / "gzip_multi_counts.tsv";

    const std::string header =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n";
    std::string vcf_text = header;
    for (int i = 0; i < 12; ++i) {
        vcf_text += "1\t" + std::to_string(100 + i) + "\trs" +
                    std::to_string(i + 1) + "\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\t1/1\n";
    }
    const std::string population_text =
        "Sample\tPopulation\nS1\tPopA\nS2\tPopA\nS3\tPopB\n";
    CHECK(write_file_bytes(populations, population_text));

    const auto valid_vcf = temp / "gzip_single.vcf.gz";
    CHECK(write_gzip_file(valid_vcf, vcf_text));

    CountsOptions options;
    options.use_groups = true;

    CountsRunInfo single_info;
    const RunResult single_result =
        pophwe::run_counts(valid_vcf.string(), populations.string(),
                           single_output.string(), options, single_info);
    CHECK(single_result.ok);
    if (!single_result.ok) {
        report_failure("valid single-member gzip failed: " + single_result.error,
                       __FILE__, __LINE__);
        return;
    }
    CHECK_EQ(single_info.variants_read, std::uint64_t{12});
    CHECK_EQ(single_info.variants_written, std::uint64_t{12});
    CHECK_EQ(single_info.groups, std::size_t{2});
    CHECK(single_info.output_written);

    const std::string gzip_bytes = gzip_member(vcf_text);
    if (gzip_bytes.size() < 32) {
        report_failure("could not build a gzip fixture for truncation tests",
                       __FILE__, __LINE__);
        return;
    }

    // Concatenated gzip members (two content members plus an empty final
    // member), as written by BGZF-style writers.
    const std::size_t split = vcf_text.size() / 2;
    const std::string first_member =
        gzip_member(std::string_view(vcf_text).substr(0, split));
    const std::string second_member =
        gzip_member(std::string_view(vcf_text).substr(split));
    const std::string multi_bytes =
        first_member + second_member + gzip_member(std::string_view{});
    const auto multi_vcf = temp / "gzip_multi.vcf.gz";
    CHECK(write_file_bytes(multi_vcf, multi_bytes));

    CountsRunInfo multi_info;
    const RunResult multi_result =
        pophwe::run_counts(multi_vcf.string(), populations.string(),
                           multi_output.string(), options, multi_info);
    CHECK(multi_result.ok);
    if (!multi_result.ok) {
        report_failure("concatenated multi-member gzip failed: " + multi_result.error,
                       __FILE__, __LINE__);
        return;
    }
    CHECK_EQ(multi_info.variants_read, single_info.variants_read);
    CHECK_EQ(multi_info.variants_written, single_info.variants_written);
    CHECK_EQ(multi_info.groups, single_info.groups);
    std::string single_output_bytes;
    std::string multi_output_bytes;
    CHECK(read_file_bytes(single_output, single_output_bytes));
    CHECK(read_file_bytes(multi_output, multi_output_bytes));
    CHECK_BYTES(multi_output_bytes, single_output_bytes,
                "multi-member gzip counts must equal single-member gzip counts");

    // Zero padding between members or after the final member is accepted,
    // matching Python gzip and the old gzread path.  Non-zero trailing garbage
    // (with or without preceding zeros) and leading zeros are still errors.
    {
        const auto run_extra = [&](const std::string& name, const std::string& bytes,
                                   bool expected_ok) {
            const auto vcf = temp / (name + ".vcf.gz");
            const auto out = temp / (name + ".tsv");
            CHECK(write_file_bytes(vcf, bytes));
            CountsRunInfo extra_info;
            const RunResult extra_result =
                pophwe::run_counts(vcf.string(), populations.string(), out.string(),
                                   options, extra_info);
            CHECK_EQ(extra_result.ok, expected_ok);
            if (extra_result.ok) {
                CHECK_EQ(extra_info.variants_read, single_info.variants_read);
                std::string extra_output_bytes;
                CHECK(read_file_bytes(out, extra_output_bytes));
                CHECK_BYTES(extra_output_bytes, single_output_bytes,
                            "zero-padded gzip counts must match the unpadded stream");
            } else {
                CHECK(extra_result.error.find("gzip") != std::string::npos);
            }
        };

        run_extra("gzip_trailing_zeros", multi_bytes + std::string(4, '\0'), true);
        run_extra("gzip_between_zeros",
                  first_member + std::string(4, '\0') + second_member, true);
        run_extra("gzip_trailing_garbage", multi_bytes + "junk", false);
        run_extra("gzip_zeros_then_garbage",
                  multi_bytes + std::string(4, '\0') + "junk", false);
        run_extra("gzip_leading_zeros", std::string(4, '\0') + gzip_bytes, false);
    }

    struct TruncationCase {
        std::string name;
        std::string bytes;
    };
    const std::string mid_member = first_member +
                                   second_member.substr(0, second_member.size() / 2);
    const std::vector<TruncationCase> truncations = {
        {"ninety_percent", gzip_bytes.substr(0, gzip_bytes.size() * 9 / 10)},
        {"before_trailer", gzip_bytes.substr(0, gzip_bytes.size() - 8)},
        {"mid_stream", gzip_bytes.substr(0, gzip_bytes.size() / 2)},
        {"multi_member_mid_record", mid_member},
    };

    for (const auto& truncation : truncations) {
        const auto truncated_vcf =
            temp / ("truncated_" + truncation.name + ".vcf.gz");
        const auto truncated_output =
            temp / ("truncated_" + truncation.name + ".tsv");
        CHECK(write_file_bytes(truncated_vcf, truncation.bytes));
        CountsRunInfo truncated_info;
        const RunResult truncated_result =
            pophwe::run_counts(truncated_vcf.string(), populations.string(),
                               truncated_output.string(), options, truncated_info);
        CHECK(!truncated_result.ok);
        if (truncated_result.ok) {
            report_failure("truncated gzip '" + truncation.name +
                               "' was accepted as a complete VCF",
                           __FILE__, __LINE__);
            continue;
        }
        CHECK(truncated_result.error.find("gzip") != std::string::npos);
        CHECK(truncated_result.error.find("truncated") != std::string::npos);
        CHECK(truncated_result.error.find(truncated_vcf.string()) !=
              std::string::npos);
    }

    // A corrupted CRC32 in an otherwise present trailer must fail.
    {
        std::string corrupt = gzip_bytes;
        const std::size_t crc_offset = corrupt.size() - 8;
        corrupt[crc_offset] = static_cast<char>(
            static_cast<unsigned char>(corrupt[crc_offset]) ^ 0xffu);
        const auto corrupt_vcf = temp / "corrupt_trailer.vcf.gz";
        CHECK(write_file_bytes(corrupt_vcf, corrupt));
        CountsRunInfo corrupt_info;
        const RunResult corrupt_result =
            pophwe::run_counts(corrupt_vcf.string(), populations.string(),
                               (temp / "corrupt_trailer.tsv").string(), options,
                               corrupt_info);
        CHECK(!corrupt_result.ok);
        CHECK(corrupt_result.error.find("gzip") != std::string::npos);
    }

    // Plain text with a .vcf.gz suffix must be rejected, not read via zlib's
    // transparent (gzdirect) fallback.
    {
        const auto plain_vcf = temp / "plain_text.vcf.gz";
        CHECK(write_file_bytes(plain_vcf, vcf_text));
        CountsRunInfo plain_info;
        const RunResult plain_result =
            pophwe::run_counts(plain_vcf.string(), populations.string(),
                               (temp / "plain_text.tsv").string(), options,
                               plain_info);
        CHECK(!plain_result.ok);
        CHECK(plain_result.error.find("gzip") != std::string::npos);
    }
}

void test_preview_does_not_read_records(const std::filesystem::path& temp) {
    const auto vcf = temp / "preview_malformed.vcf.gz";
    const auto populations = temp / "preview_malformed.pops.txt";
    const auto preview_output = temp / "preview_malformed_preview.tsv";
    const auto write_output = temp / "preview_malformed_write.tsv";

    const std::string vcf_text =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0\n";
    const std::string population_text =
        "Sample\tPopulation\nS1\tPopA\nS2\tPopB\n";
    CHECK(write_gzip_file(vcf, vcf_text));
    CHECK(write_file_bytes(populations, population_text));

    CountsOptions preview_options;
    preview_options.use_groups = false;
    CountsRunInfo preview_info;
    const RunResult preview_result =
        pophwe::run_counts(vcf.string(), populations.string(),
                           preview_output.string(), preview_options, preview_info);
    CHECK(preview_result.ok);
    if (!preview_result.ok) {
        report_failure("preview read a malformed variant record: " +
                           preview_result.error,
                       __FILE__, __LINE__);
        return;
    }
    CHECK_EQ(preview_info.variants_read, std::uint64_t{0});
    CHECK_EQ(preview_info.variants_written, std::uint64_t{0});
    CHECK(!preview_info.output_written);
    CHECK_EQ(preview_info.groups, std::size_t{2});
    CHECK(!std::filesystem::exists(preview_output));

    CountsOptions write_options;
    write_options.use_groups = true;
    CountsRunInfo write_info;
    const RunResult write_result =
        pophwe::run_counts(vcf.string(), populations.string(), write_output.string(),
                           write_options, write_info);
    CHECK(!write_result.ok);
    CHECK(write_result.error.find("expected exactly") != std::string::npos);
}

void test_grafanc_numeric_validation(const std::filesystem::path& temp) {
    const auto vcf = temp / "grafanc_numeric.vcf.gz";
    const auto populations = temp / "grafanc_numeric.pops.txt";
    const auto output = temp / "grafanc_numeric_counts.tsv";

    const std::string vcf_text =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "1\t10\trs1\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\t1/1\n";
    CHECK(write_gzip_file(vcf, vcf_text));

    std::vector<std::string> columns = {"Sample", "Pop", "GD1"};
    for (int i = 0; i < 20; ++i) {
        columns.push_back("Filler" + std::to_string(i));
    }
    columns.push_back("RawPf");
    columns.push_back("RawPa");
    columns.push_back("RawPe");
    columns.push_back("AncGroupID");
    CHECK(columns.size() > 26);

    const auto make_table = [&](const std::string& s1_anc, const std::string& s1_pf,
                                const std::string& s1_pa, const std::string& s2_anc,
                                const std::string& s2_pf, const std::string& s2_pa,
                                const std::string& s3_anc, const std::string& s3_pf,
                                const std::string& s3_pa) {
        std::string text;
        for (const auto& column : columns) {
            text += column;
            text.push_back('\t');
        }
        text.back() = '\n';
        const auto append_row = [&](const std::string& sample,
                                    const std::string& anc, const std::string& pf,
                                    const std::string& pa) {
            text += sample;
            text += "\tPop\tGD1";
            for (int i = 0; i < 20; ++i) {
                text += "\tFiller" + std::to_string(i);
            }
            text += "\t" + pf + "\t" + pa + "\tRawPe\t" + anc + "\n";
        };
        append_row("S1", s1_anc, s1_pf, s1_pa);
        append_row("S2", s2_anc, s2_pf, s2_pa);
        append_row("S3", s3_anc, s3_pf, s3_pa);
        return text;
    };

    // AncGroupID must parse for every row, even in preview mode.
    {
        CHECK(write_file_bytes(
            populations,
            make_table("abc", "0.5", "0.5", "100", "0.5", "0.5", "100", "0.5",
                       "0.5")));
        CountsOptions options;
        options.use_groups = true;
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               options, info);
        CHECK(!result.ok);
        CHECK(result.error.find("AncGroupID") != std::string::npos);
        CHECK(result.error.find("S1") != std::string::npos);
        CHECK(result.error.find("row 1") != std::string::npos);
        CHECK(result.error.find(populations.string()) != std::string::npos);
    }

    // With splitting enabled, RawPf is required for 107/601 and RawPa for 603.
    {
        CHECK(write_file_bytes(
            populations,
            make_table("107", "0.5", "0.5", "107", "notafloat", "0.5", "100",
                       "0.5", "0.5")));
        CountsOptions options;
        options.use_groups = false;
        options.num_mix_groups = 5;
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               options, info);
        CHECK(!result.ok);
        CHECK(result.error.find("RawPf") != std::string::npos);
        CHECK(result.error.find("S2") != std::string::npos);
        CHECK(result.error.find("row 2") != std::string::npos);
        CHECK(result.error.find(populations.string()) != std::string::npos);
    }
    {
        CHECK(write_file_bytes(
            populations,
            make_table("100", "0.5", "0.5", "100", "0.5", "0.5", "603", "0.5",
                       "badpa")));
        CountsOptions options;
        options.use_groups = false;
        options.num_mix_groups = 5;
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               options, info);
        CHECK(!result.ok);
        CHECK(result.error.find("RawPa") != std::string::npos);
        CHECK(result.error.find("S3") != std::string::npos);
        CHECK(result.error.find("row 3") != std::string::npos);
    }

    // Group 602 never consults a raw score: irrelevant invalid RawPf/RawPa
    // cells must not matter for it, and it keeps the legacy 602 -> 60201 offset.
    {
        CHECK(write_file_bytes(
            populations,
            make_table("602", "notafloat", "notafloat", "100", "notafloat",
                       "notafloat", "100", "notafloat", "notafloat")));
        CountsOptions options;
        options.use_groups = false;
        options.num_mix_groups = 5;
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               options, info);
        CHECK(result.ok);
        if (!result.ok) {
            report_failure("valid 602 split failed: " + result.error, __FILE__,
                           __LINE__);
        } else {
            const std::vector<std::string> expected_labels = {"10000", "60201"};
            const std::vector<std::uint64_t> expected_sizes = {2, 1};
            CHECK(labels_and_sizes_match(info, expected_labels, expected_sizes));
        }
    }

    // A syntactically valid but unrepresentable scaled AncGroupID is an error,
    // not a silently unassigned sample.
    {
        CHECK(write_file_bytes(
            populations,
            make_table("9223372036854775807", "0.5", "0.5", "100", "0.5", "0.5",
                       "100", "0.5", "0.5")));
        CountsOptions options;
        options.use_groups = false;
        options.num_mix_groups = 5;
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               options, info);
        CHECK(!result.ok);
        CHECK(result.error.find("AncGroupID") != std::string::npos);
        CHECK(result.error.find("overflow") != std::string::npos);
    }

    // Valid 107/601/603 splits still parse and count.
    {
        CHECK(write_file_bytes(
            populations,
            make_table("107", "50", "0", "601", "50", "0", "603", "0", "50")));
        CountsOptions options;
        options.use_groups = true;
        options.num_mix_groups = 5;
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               options, info);
        CHECK(result.ok);
        if (!result.ok) {
            report_failure("valid GrafAnc split failed: " + result.error, __FILE__,
                           __LINE__);
        } else {
            const std::vector<std::string> expected_labels = {"10703", "60103",
                                                              "60303"};
            const std::vector<std::uint64_t> expected_sizes = {1, 1, 1};
            CHECK(labels_and_sizes_match(info, expected_labels, expected_sizes));
            CHECK_EQ(info.variants_read, std::uint64_t{1});
        }
    }
}

void test_generic_empty_population(const std::filesystem::path& temp) {
    const auto vcf = temp / "generic_empty.vcf.gz";
    const auto populations = temp / "generic_empty.pops.txt";
    const auto output = temp / "generic_empty_counts.tsv";

    const std::string vcf_text =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\t1/1\n";
    const std::string population_text =
        "Sample\tPopulation\tExtra\n"
        "S1\tPopA\tx\n"
        "S2\t\tx\n"
        "S3\tPopB\tx\n";
    CHECK(write_gzip_file(vcf, vcf_text));
    CHECK(write_file_bytes(populations, population_text));

    CountsOptions options;
    options.use_groups = false;
    CountsRunInfo info;
    const RunResult result =
        pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                           options, info);
    CHECK(!result.ok);
    CHECK(result.error.find("Empty") != std::string::npos);
    CHECK(result.error.find("Population") != std::string::npos);
    CHECK(result.error.find("S2") != std::string::npos);
    CHECK(result.error.find("row 2") != std::string::npos);
    CHECK(result.error.find(populations.string()) != std::string::npos);
}

void test_vcf_sample_name_validation(const std::filesystem::path& temp) {
    const auto populations = temp / "sample_names.pops.txt";
    CHECK(write_file_bytes(populations,
                           "Sample\tPopulation\nS1\tPopA\nS2\tPopB\nS3\tPopA\n"));

    CountsOptions options;
    options.use_groups = false;

    // Zero sample columns in the #CHROM header.
    {
        const auto vcf = temp / "zero_samples.vcf.gz";
        CHECK(write_gzip_file(
            vcf,
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n"));
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(),
                               (temp / "zero_samples.tsv").string(), options, info);
        CHECK(!result.ok);
        CHECK(result.error.find("no sample columns") != std::string::npos);
    }

    // Empty sample name.
    {
        const auto vcf = temp / "empty_sample_name.vcf.gz";
        CHECK(write_gzip_file(
            vcf,
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\t\tS3\n"
            "1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\t1/1\n"));
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(),
                               (temp / "empty_sample_name.tsv").string(), options,
                               info);
        CHECK(!result.ok);
        CHECK(result.error.find("empty sample name") != std::string::npos);
        CHECK(result.error.find("column 11") != std::string::npos);
        CHECK(result.error.find(vcf.string()) != std::string::npos);
    }

    // Duplicate sample name.
    {
        const auto vcf = temp / "duplicate_sample_name.vcf.gz";
        CHECK(write_gzip_file(
            vcf,
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS1\n"
            "1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\t1/1\n"));
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(),
                               (temp / "duplicate_sample_name.tsv").string(),
                               options, info);
        CHECK(!result.ok);
        CHECK(result.error.find("Duplicate sample name 'S1'") != std::string::npos);
        CHECK(result.error.find(vcf.string()) != std::string::npos);
    }
}

void test_record_width_exact(const std::filesystem::path& temp) {
    const auto populations = temp / "record_width.pops.txt";
    CHECK(write_file_bytes(populations,
                           "Sample\tPopulation\nS1\tPopA\nS2\tPopB\n"));
    const std::string header =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";

    const auto run = [&](const std::string& name, const std::string& record,
                         bool expected_ok) {
        const auto vcf = temp / (name + ".vcf.gz");
        CHECK(write_gzip_file(vcf, header + record));
        CountsOptions options;
        options.use_groups = true;
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(),
                               (temp / (name + ".tsv")).string(), options, info);
        CHECK_EQ(result.ok, expected_ok);
        if (!result.ok) {
            CHECK(result.error.find("expected exactly") != std::string::npos);
        }
    };

    run("record_width_ok", "1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\n", true);
    run("record_width_short", "1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0\n", false);
    run("record_width_long", "1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/0\t0/1\t1/1\n",
        false);
}

void test_long_lines_and_buffer_boundaries(const std::filesystem::path& temp) {
    const auto populations = temp / "long_lines.pops.txt";
    CHECK(write_file_bytes(populations, "Sample\tPopulation\nS1\tPopA\nS2\tPopB\n"));

    const std::string header =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";
    const std::string record_prefix = "1\t10\t.\tA\tG\t.\t.\t";
    const std::string record_suffix = "\tGT\t0/0\t0/1\n";
    const std::size_t buffer_size = 1024u * 1024u;
    const std::size_t base = header.size() + record_prefix.size() + record_suffix.size();
    const std::size_t center = buffer_size - base;
    const std::vector<std::string> expected_lines = {
        "VariantID\tAncID_PopA\tAncID_PopB", "1_10_A_G\t1/0/0\t0/1/0"};

    const auto run = [&](const std::string& name, std::size_t padding) {
        std::string vcf_text = header + record_prefix;
        vcf_text.append(padding, 'N');
        vcf_text += record_suffix;

        const auto vcf = temp / (name + ".vcf.gz");
        const auto output = temp / (name + ".tsv");
        CHECK(write_gzip_file(vcf, vcf_text));

        CountsOptions options;
        options.use_groups = true;
        CountsRunInfo info;
        const RunResult result =
            pophwe::run_counts(vcf.string(), populations.string(), output.string(),
                               options, info);
        CHECK(result.ok);
        if (!result.ok) {
            report_failure(name + ": run failed: " + result.error, __FILE__, __LINE__);
            return;
        }
        CHECK_EQ(info.variants_read, std::uint64_t{1});
        CHECK_EQ(info.variants_written, std::uint64_t{1});
        std::vector<std::string> actual_lines;
        CHECK(read_lines(output, actual_lines));
        CHECK(actual_lines == expected_lines);
    };

    // Put the record's newline at, just before, and just after the end of one
    // decompression output buffer.
    for (std::size_t i = 0; i < 5; ++i) {
        run("long_line_boundary_" + std::to_string(i), center - 2 + i);
    }

    // A single record larger than the whole initial buffer must be kept
    // intact while the buffer grows.
    run("long_line_growth", buffer_size * 2 + 17);
}

void test_plink_counts(const std::filesystem::path& temp) {
    const auto base = temp / "synthetic_plink";
    const std::string fam_text =
        "F1 S1 0 0 0 -9\n"
        "F2 S2 0 0 0 -9\n"
        "F3 S3 0 0 0 -9\n"
        "F4 S4 0 0 0 -9\n"
        "F5 S5 0 0 0 -9\n";
    const std::string bim_text =
        "1\t.\t0\t100\tA\tG\n"
        "1\trs42\t0\t200\tC\tT\n"
        "2\t.\t0\t300\tG\tA\n";
    // PLINK codes: 0 = A1/A1, 1 = missing, 2 = A1/A2, 3 = A2/A2.
    const std::vector<std::vector<unsigned char>> variants = {
        {0, 1, 2, 3, 3}, {3, 2, 1, 0, 0}, {0, 0, 0, 0, 1}};
    CHECK(write_plink_set(base, fam_text, bim_text, plink_bed_bytes(5, variants)));

    const auto populations = temp / "synthetic_plink.pops.txt";
    CHECK(write_file_bytes(populations,
                           "Sample\tPopulation\n"
                           "S1\tPopA\nS2\tPopB\nS3\tPopA\nS4\tPopB\nS5\tPopA\n"));

    const std::vector<std::string> expected_lines = {
        "VariantID\tAncID_PopA\tAncID_PopB",
        "1_100_A_G\t1/1/1\t0/0/1",
        "rs42\t1/0/1\t1/1/0",
        "2_300_G_A\t2/0/0\t2/0/0"};

    for (const char* suffix : {".bed", ".bim", ".fam"}) {
        CountsOptions options;
        options.use_groups = true;
        CountsRunInfo info;
        const auto output =
            temp / (std::string("plink_output") + suffix + ".tsv");
        const RunResult result = pophwe::run_counts(
            base.string() + suffix, populations.string(), output.string(),
            options, info);
        CHECK(result.ok);
        if (!result.ok) {
            report_failure(std::string("PLINK ") + suffix + " run failed: " +
                               result.error,
                           __FILE__, __LINE__);
            continue;
        }
        CHECK_EQ(info.vcf_samples, std::size_t{5});
        CHECK_EQ(info.unassigned_vcf_samples, std::size_t{0});
        CHECK_EQ(info.groups, std::size_t{2});
        CHECK_EQ(info.variants_read, std::uint64_t{3});
        CHECK_EQ(info.variants_written, std::uint64_t{3});
        CHECK(info.output_written);
        std::vector<std::string> actual_lines;
        CHECK(read_lines(output, actual_lines));
        CHECK(actual_lines == expected_lines);
    }

    // Preview validates the PLINK set but writes no output and reads no
    // genotype records.
    {
        CountsOptions options;
        options.use_groups = false;
        CountsRunInfo info;
        const auto output = temp / "plink_preview.tsv";
        const RunResult result = pophwe::run_counts(
            base.string() + ".bed", populations.string(), output.string(),
            options, info);
        CHECK(result.ok);
        CHECK_EQ(info.groups, std::size_t{2});
        CHECK_EQ(info.variants_read, std::uint64_t{0});
        CHECK(!std::filesystem::exists(output));
    }

    // A sample missing from the population table must not shift the
    // assignments of later PLINK samples.
    {
        const auto partial_populations = temp / "synthetic_plink_partial.pops.txt";
        CHECK(write_file_bytes(partial_populations,
                               "Sample\tPopulation\n"
                               "S1\tPopA\nS3\tPopA\nS4\tPopB\nS5\tPopA\n"));
        CountsOptions options;
        options.use_groups = true;
        CountsRunInfo info;
        const auto output = temp / "plink_missing_sample.tsv";
        const RunResult result = pophwe::run_counts(
            base.string() + ".bed", partial_populations.string(),
            output.string(), options, info);
        CHECK(result.ok);
        CHECK_EQ(info.unassigned_vcf_samples, std::size_t{1});
        const std::vector<std::string> expected = {
            "VariantID\tAncID_PopA\tAncID_PopB",
            "1_100_A_G\t1/1/1\t0/0/1",
            "rs42\t1/0/1\t1/0/0",
            "2_300_G_A\t2/0/0\t1/0/0"};
        std::vector<std::string> actual_lines;
        CHECK(read_lines(output, actual_lines));
        CHECK(actual_lines == expected);
    }
}

void test_plink_validation(const std::filesystem::path& temp) {
    const auto populations = temp / "plink_validation.pops.txt";
    CHECK(write_file_bytes(populations, "Sample\tPopulation\nS1\tPopA\n"));
    const std::string fam = "F1 S1 0 0 0 -9\n";
    const std::string bim = "1\t.\t0\t10\tA\tG\n";
    const std::string valid_bed = plink_bed_bytes(1, {{0}});

    const auto expect_failure = [&](const std::string& name,
                                    const std::string& fam_text,
                                    const std::string& bim_text,
                                    const std::string& bed_bytes,
                                    const std::string& fragment) {
        const auto base = temp / name;
        CHECK(write_plink_set(base, fam_text, bim_text, bed_bytes));
        CountsOptions options;
        options.use_groups = true;
        CountsRunInfo info;
        const RunResult result = pophwe::run_counts(
            base.string() + ".bed", populations.string(),
            (temp / (name + ".tsv")).string(), options, info);
        CHECK(!result.ok);
        if (!result.ok) {
            CHECK(result.error.find(fragment) != std::string::npos);
        }
    };

    std::string bad_magic = valid_bed;
    bad_magic[0] = 'X';
    expect_failure("plink_bad_magic", fam, bim, bad_magic, "bad magic");

    std::string individual_major = valid_bed;
    individual_major[2] = static_cast<char>(0x00);
    expect_failure("plink_individual_major", fam, bim, individual_major,
                   "individual-major");

    std::string truncated = valid_bed;
    truncated.pop_back();
    expect_failure("plink_truncated_bed", fam, bim, truncated, "size is");

    expect_failure("plink_bad_bim", fam, "1\t.\t0\t10\tA\n", valid_bed,
                   "PLINK .bim");
    expect_failure("plink_bad_fam_fields", "F1 S1 0 0 0\n", bim, valid_bed,
                   "PLINK .fam");
    expect_failure("plink_duplicate_fam", fam + fam, bim, valid_bed,
                   "Duplicate sample name");

    // Missing sibling files are reported as errors.
    {
        const auto base = temp / "plink_missing";
        CHECK(write_file_bytes(base.string() + ".fam", fam));
        CHECK(write_file_bytes(base.string() + ".bim", bim));
        CountsOptions options;
        options.use_groups = true;
        CountsRunInfo info;
        const RunResult result = pophwe::run_counts(
            (temp / "plink_missing.bed").string(), populations.string(),
            (temp / "plink_missing.tsv").string(), options, info);
        CHECK(!result.ok);
        if (!result.ok) {
            CHECK(result.error.find("PLINK .bed") != std::string::npos);
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    const auto marker = find_repo_file("PopHWE4AI_Cpp_Port_Plan.md", argc, argv);
    if (marker.empty()) {
        std::cerr << "cannot locate the repository root; run this test from the "
                     "repository root\n";
        return 2;
    }
    const auto root = marker.parent_path();

    try {
        TempDir temp;

        test_grafanc_merge5_byte_exact(root, temp.path());
        test_generic_merge(root, temp.path());
        test_synthetic_missing_samples_and_gt_subfield(temp.path());
        test_validation_errors(temp.path());
        test_gzip_validation(temp.path());
        test_preview_does_not_read_records(temp.path());
        test_grafanc_numeric_validation(temp.path());
        test_generic_empty_population(temp.path());
        test_vcf_sample_name_validation(temp.path());
        test_record_width_exact(temp.path());
        test_long_lines_and_buffer_boundaries(temp.path());
        test_plink_counts(temp.path());
        test_plink_validation(temp.path());
    } catch (const std::exception& error) {
        std::cerr << "FAIL test setup: " << error.what() << '\n';
        return 1;
    }

    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    if (g_failures != 0) {
        return 1;
    }
    std::cout << "all ingest tests passed\n";
    return 0;
}
