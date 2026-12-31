#include "pophwe/io.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>

namespace pophwe {
namespace {

// Whitespace recognized by Python's str.strip() for ASCII text. The legacy
// scripts trim both whole cells and whole input lines, so keep the same set.
constexpr bool is_ascii_space(char ch) noexcept {
    switch (ch) {
        case ' ':
        case '\t':
        case '\n':
        case '\r':
        case '\v':
        case '\f':
            return true;
        default:
            return false;
    }
}

std::string_view trim_ascii(std::string_view text) noexcept {
    while (!text.empty() && is_ascii_space(text.front())) {
        text.remove_prefix(1);
    }
    while (!text.empty() && is_ascii_space(text.back())) {
        text.remove_suffix(1);
    }
    return text;
}

// Fixed/scientific formatting through std::to_chars: independent of the
// stream's and the global C++ locale, and correctly rounded (like Python's
// format mini-language). The iostream fallback is only used if a very large
// precision does not fit the stack buffer; it imbues the classic locale.
std::string format_real(double value, int precision, bool scientific) {
    if (precision < 0) {
        precision = 0;
    }

    std::array<char, 512> buffer{};
    const std::chars_format format =
        scientific ? std::chars_format::scientific : std::chars_format::fixed;
    const auto result =
        std::to_chars(buffer.data(), buffer.data() + buffer.size(), value, format, precision);
    if (result.ec == std::errc{}) {
        return std::string(buffer.data(), result.ptr);
    }

    std::ostringstream fallback;
    fallback.imbue(std::locale::classic());
    fallback << (scientific ? std::scientific : std::fixed) << std::setprecision(precision) << value;
    return fallback.str();
}

void append_unsigned(std::string& text, std::uint64_t value) {
    std::array<char, 24> buffer{};
    const auto result = std::to_chars(buffer.data(), buffer.data() + buffer.size(), value);
    // std::uint64_t has at most 20 decimal digits, so this always fits.
    text.append(buffer.data(), result.ptr);
}

bool add_checked(std::uint64_t& target, std::uint64_t value) noexcept {
    if (target > std::numeric_limits<std::uint64_t>::max() - value) {
        return false;
    }
    target += value;
    return true;
}

enum class CellStatus {
    valid,
    invalid,
    overflow,
};

// A group cell contributes counts only when it is exactly three '/'-separated
// non-empty ASCII-digit fields after trimming the whole cell. Anything else
// contributes zero (the legacy ComputePopHWE.py behavior). Digit strings that
// do not fit in 64 bits are reported separately so they cannot wrap silently.
CellStatus parse_group_cell(std::string_view cell, GenotypeCounts& counts) noexcept {
    counts = GenotypeCounts{};

    std::string_view parts[3];
    std::size_t part_count = 0;
    std::size_t start = 0;
    while (true) {
        const std::size_t slash = cell.find('/', start);
        if (part_count == 3) {
            return CellStatus::invalid;
        }
        parts[part_count++] =
            slash == std::string_view::npos ? cell.substr(start) : cell.substr(start, slash - start);
        if (slash == std::string_view::npos) {
            break;
        }
        start = slash + 1;
    }
    if (part_count != 3) {
        return CellStatus::invalid;
    }

    std::uint64_t values[3]{};
    for (std::size_t i = 0; i < 3; ++i) {
        const std::string_view part = parts[i];
        if (part.empty()) {
            return CellStatus::invalid;
        }
        for (const char ch : part) {
            if (ch < '0' || ch > '9') {
                return CellStatus::invalid;
            }
        }
        const auto [ptr, ec] =
            std::from_chars(part.data(), part.data() + part.size(), values[i]);
        if (ec != std::errc{} || ptr != part.data() + part.size()) {
            // Every character is a digit, so the only possible failure is
            // overflow of std::uint64_t.
            return CellStatus::overflow;
        }
    }

    counts = GenotypeCounts{values[0], values[1], values[2]};
    return CellStatus::valid;
}

std::string system_error_text(int error_number) {
    if (error_number == 0) {
        return {};
    }
    return std::error_code(error_number, std::generic_category()).message();
}

}  // namespace

std::string format_fixed(double value, int precision) {
    return format_real(value, precision, false);
}

std::string format_scientific(double value, int precision) {
    return format_real(value, precision, true);
}

void write_counts_header(std::ostream& out, const std::vector<std::string>& labels) {
    std::string line = "VariantID";
    for (const auto& label : labels) {
        line += "\tAncID_";
        line += label;
    }
    line += '\n';
    out.write(line.data(), static_cast<std::streamsize>(line.size()));
}

void write_counts_row(std::ostream& out, std::string_view variant_id,
                      const std::vector<GenotypeCounts>& counts) {
    std::string line;
    line.reserve(variant_id.size() + counts.size() * 24 + 1);
    line.append(variant_id);
    for (const auto& group : counts) {
        line += '\t';
        append_unsigned(line, group.aa);
        line += '/';
        append_unsigned(line, group.ab);
        line += '/';
        append_unsigned(line, group.bb);
    }
    line += '\n';
    out.write(line.data(), static_cast<std::streamsize>(line.size()));
}

void write_hwe_header(std::ostream& out) {
    static constexpr std::string_view header =
        "VariantID\tNaa\tNab\tNbb\tSaa\tSab\tSbb\tHetExc\tCChi2\tEChi2\tDChi2\tPChi2\tZp\tp-value\n";
    out.write(header.data(), static_cast<std::streamsize>(header.size()));
}

void write_hwe_row(std::ostream& out, std::string_view variant_id, const HweValues& values) {
    std::string line;
    line.reserve(variant_id.size() + 160);
    line.append(variant_id);

    line += '\t';
    append_unsigned(line, values.total.aa);
    line += '\t';
    append_unsigned(line, values.total.ab);
    line += '\t';
    append_unsigned(line, values.total.bb);

    line += '\t';
    line += format_fixed(values.stratified_expected.aa, 2);
    line += '\t';
    line += format_fixed(values.stratified_expected.ab, 2);
    line += '\t';
    line += format_fixed(values.stratified_expected.bb, 2);

    line += values.het_excess ? "\tTrue" : "\tFalse";

    line += '\t';
    line += format_fixed(values.c_chi2, 4);
    line += '\t';
    line += format_fixed(values.e_chi2, 4);
    line += '\t';
    line += format_fixed(values.d_chi2, 4);
    line += '\t';
    line += format_fixed(values.p_chi2, 4);
    line += '\t';
    line += format_fixed(values.z_p, 4);
    line += '\t';
    line += format_scientific(values.p_value, 2);

    line += '\n';
    out.write(line.data(), static_cast<std::streamsize>(line.size()));
}

void write_meta_header(std::ostream& out) {
    static constexpr std::string_view header =
        "VariantID\tNaa\tNab\tNbb\tHetExc\tZm\tZm2\tp-value\n";
    out.write(header.data(), static_cast<std::streamsize>(header.size()));
}

void write_meta_row(std::ostream& out, std::string_view variant_id,
                    const MetaValues& values) {
    std::string line;
    line.reserve(variant_id.size() + 160);
    line.append(variant_id);
    line += '\t';
    append_unsigned(line, values.total.aa);
    line += '\t';
    append_unsigned(line, values.total.ab);
    line += '\t';
    append_unsigned(line, values.total.bb);
    line += values.het_excess ? "\tTrue" : "\tFalse";
    line += '\t';
    line += format_fixed(values.zm, 4);
    line += '\t';
    line += format_fixed(values.zm2, 4);
    line += '\t';
    line += format_scientific(values.p_value, 2);
    line += '\n';
    out.write(line.data(), static_cast<std::streamsize>(line.size()));
}

void write_meta_strata_header(std::ostream& out) {
    static constexpr std::string_view header =
        "VariantID\tGroup\tNaa\tNab\tNbb\tExactP\tZ\n";
    out.write(header.data(), static_cast<std::streamsize>(header.size()));
}

void write_meta_strata_row(std::ostream& out, std::string_view variant_id,
                           std::string_view group, const GenotypeCounts& counts,
                           double exact_p, double z) {
    std::string line;
    line.reserve(variant_id.size() + group.size() + 160);
    line.append(variant_id);
    line += '\t';
    line.append(group);
    line += '\t';
    append_unsigned(line, counts.aa);
    line += '\t';
    append_unsigned(line, counts.ab);
    line += '\t';
    append_unsigned(line, counts.bb);
    line += '\t';
    line += format_scientific(exact_p, 6);
    line += '\t';
    line += format_fixed(z, 6);
    line += '\n';
    out.write(line.data(), static_cast<std::streamsize>(line.size()));
}

RunResult run_hwe(const std::string& counts_file, const std::string& output_file,
                  const HweOptions& options, HweRunInfo& info) {
    info = HweRunInfo{};

    // Binary input: line ending normalization is done below so CRLF, LF and
    // mixed inputs behave like Python's universal-newline text reader.
    errno = 0;
    std::ifstream in(counts_file, std::ios::binary);
    if (!in.is_open()) {
        const int open_errno = errno;
        std::string message = "cannot open counts file '" + counts_file + "' for reading";
        const std::string detail = system_error_text(open_errno);
        if (!detail.empty()) {
            message += ": " + detail;
        }
        return {false, std::move(message)};
    }

    std::string line;
    if (!std::getline(in, line)) {
        if (in.bad()) {
            return {false, "failed while reading counts file '" + counts_file + "'"};
        }
        return {false, "counts file '" + counts_file + "' is empty; expected a header line"};
    }
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }

    // The header defines the number of groups. Python counts tabs in the raw
    // header line; no whitespace-only group column is dropped here either.
    std::uint64_t groups = 0;
    for (const char ch : line) {
        if (ch == '\t') {
            ++groups;
        }
    }
    info.groups = groups;

    // Text-mode output: a logical '\n' becomes the platform line separator,
    // matching Python's open(output_file, "w") on the same platform.
    errno = 0;
    std::ofstream out(output_file, std::ios::out | std::ios::trunc);
    if (!out.is_open()) {
        const int open_errno = errno;
        std::string message = "cannot open output file '" + output_file + "' for writing";
        const std::string detail = system_error_text(open_errno);
        if (!detail.empty()) {
            message += ": " + detail;
        }
        return {false, std::move(message)};
    }
    out.imbue(std::locale::classic());
    write_hwe_header(out);
    if (!out) {
        return {false, "failed while writing output file '" + output_file + "'"};
    }

    const std::string expected_fields = std::to_string(groups + 1);
    std::uint64_t line_number = 1;  // Header is physical line 1.
    while (std::getline(in, line)) {
        ++line_number;
        ++info.rows_read;

        // ComputePopHWE.py does `line = line.strip()` before splitting on tabs.
        const std::string_view row = trim_ascii(line);

        std::uint64_t field_count = 1;
        for (const char ch : row) {
            if (ch == '\t') {
                ++field_count;
            }
        }
        if (field_count != groups + 1) {
            return {false, "counts file '" + counts_file + "': line " +
                               std::to_string(line_number) + " has " +
                               std::to_string(field_count) +
                               " tab-separated fields, expected " + expected_fields +
                               " (VariantID plus one field per group)"};
        }

        std::string_view variant_id;
        HweAccumulator accumulator;
        GenotypeCounts pooled{};

        std::size_t start = 0;
        const std::size_t first_tab = row.find('\t');
        if (first_tab == std::string_view::npos) {
            variant_id = trim_ascii(row);
            start = row.size();
        } else {
            variant_id = trim_ascii(row.substr(0, first_tab));
            start = first_tab + 1;
        }

        for (std::uint64_t group = 0; group < groups; ++group) {
            const std::size_t next_tab = row.find('\t', start);
            const std::string_view raw_cell =
                next_tab == std::string_view::npos ? row.substr(start)
                                                   : row.substr(start, next_tab - start);
            const std::string_view cell = trim_ascii(raw_cell);

            GenotypeCounts group_counts{};
            const CellStatus status = parse_group_cell(cell, group_counts);
            if (status == CellStatus::overflow) {
                return {false, "counts file '" + counts_file + "': line " +
                                   std::to_string(line_number) + ", group column " +
                                   std::to_string(group + 1) +
                                   ": a genotype count in cell '" + std::string(cell) +
                                   "' is too large for a 64-bit unsigned integer"};
            }

            start = next_tab == std::string_view::npos ? row.size() : next_tab + 1;

            if (!add_checked(pooled.aa, group_counts.aa) ||
                !add_checked(pooled.ab, group_counts.ab) ||
                !add_checked(pooled.bb, group_counts.bb)) {
                return {false, "counts file '" + counts_file + "': line " +
                                   std::to_string(line_number) +
                                   ": pooled genotype counts are too large for 64-bit unsigned "
                                   "integers"};
            }
            accumulator.add(group_counts);
        }

        std::uint64_t total_n = 0;
        if (!add_checked(total_n, pooled.aa) || !add_checked(total_n, pooled.ab) ||
            !add_checked(total_n, pooled.bb)) {
            return {false, "counts file '" + counts_file + "': line " +
                               std::to_string(line_number) +
                               ": pooled genotype count is too large for a 64-bit unsigned "
                               "integer"};
        }

        // Same filter and arithmetic as ComputePopHWE.py:
        //   tot_p = (2*Naa + Nab) / (2*N)  (or 1 when N == 0)
        //   maf   = min(tot_p, 1 - tot_p)
        //   keep when N >= min_pop_size and maf > min_MAF
        if (total_n < options.min_pop_size) {
            continue;
        }
        const double pooled_p =
            total_n > 0 ? (2.0 * static_cast<double>(pooled.aa) +
                           static_cast<double>(pooled.ab)) /
                              (2.0 * static_cast<double>(total_n))
                        : 1.0;
        const double maf = std::min(pooled_p, 1.0 - pooled_p);
        if (!(maf > options.min_maf)) {
            continue;
        }

        const HweValues values = accumulator.finish();
        write_hwe_row(out, variant_id, values);
        if (!out) {
            return {false, "failed while writing output file '" + output_file + "'"};
        }
        ++info.rows_written;
    }

    if (in.bad()) {
        return {false, "failed while reading counts file '" + counts_file + "'"};
    }

    out.flush();
    if (!out) {
        return {false, "failed while writing output file '" + output_file + "'"};
    }
    out.close();
    if (out.fail()) {
        return {false, "failed while closing output file '" + output_file + "'"};
    }
    return {};
}

RunResult run_meta(const std::string& counts_file, const std::string& output_file,
                   const HweOptions& options, const std::string& strata_file,
                   HweRunInfo& info) {
    info = HweRunInfo{};

    errno = 0;
    std::ifstream in(counts_file, std::ios::binary);
    if (!in.is_open()) {
        const int open_errno = errno;
        std::string message = "cannot open counts file '" + counts_file + "' for reading";
        const std::string detail = system_error_text(open_errno);
        if (!detail.empty()) {
            message += ": " + detail;
        }
        return {false, std::move(message)};
    }

    std::string line;
    if (!std::getline(in, line)) {
        if (in.bad()) {
            return {false, "failed while reading counts file '" + counts_file + "'"};
        }
        return {false, "counts file '" + counts_file + "' is empty; expected a header line"};
    }
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }

    std::uint64_t groups = 0;
    for (const char ch : line) {
        if (ch == '\t') {
            ++groups;
        }
    }
    info.groups = groups;

    std::vector<std::string> labels;
    labels.reserve(static_cast<std::size_t>(groups));
    std::size_t tab_pos = line.find('\t');
    for (std::uint64_t group = 0; group < groups && tab_pos != std::string::npos;
         ++group) {
        const std::size_t next = line.find('\t', tab_pos + 1);
        const std::size_t end = next == std::string::npos ? line.size() : next;
        labels.emplace_back(line.substr(tab_pos + 1, end - tab_pos - 1));
        tab_pos = next;
    }

    errno = 0;
    std::ofstream out(output_file, std::ios::out | std::ios::trunc);
    if (!out.is_open()) {
        const int open_errno = errno;
        std::string message = "cannot open output file '" + output_file + "' for writing";
        const std::string detail = system_error_text(open_errno);
        if (!detail.empty()) {
            message += ": " + detail;
        }
        return {false, std::move(message)};
    }
    out.imbue(std::locale::classic());
    write_meta_header(out);
    if (!out) {
        return {false, "failed while writing output file '" + output_file + "'"};
    }

    std::ofstream strata_out;
    if (!strata_file.empty()) {
        errno = 0;
        strata_out.open(strata_file, std::ios::out | std::ios::trunc);
        if (!strata_out.is_open()) {
            const int open_errno = errno;
            std::string message =
                "cannot open strata output file '" + strata_file + "' for writing";
            const std::string detail = system_error_text(open_errno);
            if (!detail.empty()) {
                message += ": " + detail;
            }
            return {false, std::move(message)};
        }
        strata_out.imbue(std::locale::classic());
        write_meta_strata_header(strata_out);
        if (!strata_out) {
            return {false, "failed while writing strata output file '" +
                               strata_file + "'"};
        }
    }

    const std::string expected_fields = std::to_string(groups + 1);
    std::vector<GenotypeCounts> group_counts(static_cast<std::size_t>(groups));
    std::uint64_t line_number = 1;
    while (std::getline(in, line)) {
        ++line_number;
        ++info.rows_read;

        const std::string_view row = trim_ascii(line);
        std::uint64_t field_count = 1;
        for (const char ch : row) {
            if (ch == '\t') {
                ++field_count;
            }
        }
        if (field_count != groups + 1) {
            return {false, "counts file '" + counts_file + "': line " +
                               std::to_string(line_number) + " has " +
                               std::to_string(field_count) +
                               " tab-separated fields, expected " + expected_fields +
                               " (VariantID plus one field per group)"};
        }

        std::string_view variant_id;
        GenotypeCounts pooled{};
        std::size_t start = 0;
        const std::size_t first_tab = row.find('\t');
        if (first_tab == std::string_view::npos) {
            variant_id = trim_ascii(row);
            start = row.size();
        } else {
            variant_id = trim_ascii(row.substr(0, first_tab));
            start = first_tab + 1;
        }

        for (std::uint64_t group = 0; group < groups; ++group) {
            const std::size_t next_tab = row.find('\t', start);
            const std::string_view raw_cell =
                next_tab == std::string_view::npos ? row.substr(start)
                                                   : row.substr(start, next_tab - start);
            const std::string_view cell = trim_ascii(raw_cell);
            GenotypeCounts group_cell{};
            const CellStatus status = parse_group_cell(cell, group_cell);
            if (status == CellStatus::overflow) {
                return {false, "counts file '" + counts_file + "': line " +
                                   std::to_string(line_number) + ", group column " +
                                   std::to_string(group + 1) +
                                   ": a genotype count in cell '" + std::string(cell) +
                                   "' is too large for a 64-bit unsigned integer"};
            }
            start = next_tab == std::string_view::npos ? row.size() : next_tab + 1;
            group_counts[static_cast<std::size_t>(group)] = group_cell;
            if (!add_checked(pooled.aa, group_cell.aa) ||
                !add_checked(pooled.ab, group_cell.ab) ||
                !add_checked(pooled.bb, group_cell.bb)) {
                return {false, "counts file '" + counts_file + "': line " +
                                   std::to_string(line_number) +
                                   ": pooled genotype counts are too large for 64-bit "
                                   "unsigned integers"};
            }
        }

        std::uint64_t total_n = 0;
        if (!add_checked(total_n, pooled.aa) || !add_checked(total_n, pooled.ab) ||
            !add_checked(total_n, pooled.bb)) {
            return {false, "counts file '" + counts_file + "': line " +
                               std::to_string(line_number) +
                               ": pooled genotype count is too large for a 64-bit "
                               "unsigned integer"};
        }
        if (total_n < options.min_pop_size) {
            continue;
        }
        const double pooled_p =
            total_n > 0 ? (2.0 * static_cast<double>(pooled.aa) +
                           static_cast<double>(pooled.ab)) /
                              (2.0 * static_cast<double>(total_n))
                        : 1.0;
        const double maf = std::min(pooled_p, 1.0 - pooled_p);
        if (!(maf > options.min_maf)) {
            continue;
        }

        MetaValues values;
        values.total = pooled;
        const HweCalculation pooled_calc = hwe_calculation(pooled);
        values.het_excess =
            static_cast<double>(pooled.ab) >= pooled_calc.expected_ab;

        StoufferAccumulator meta;
        for (std::uint64_t group = 0; group < groups; ++group) {
            const GenotypeCounts& counts =
                group_counts[static_cast<std::size_t>(group)];
            const std::uint64_t n = counts.total();
            if (n == 0) {
                continue;
            }
            const ExactHweResult exact =
                exact_hwe_test(counts.aa, counts.ab, counts.bb);
            meta.add(exact.z, n);
            if (strata_out.is_open()) {
                write_meta_strata_row(
                    strata_out, variant_id,
                    static_cast<std::size_t>(group) < labels.size()
                        ? labels[static_cast<std::size_t>(group)]
                        : std::string_view{},
                    counts, exact.p_value, exact.z);
                if (!strata_out) {
                    return {false, "failed while writing strata output file '" +
                                       strata_file + "'"};
                }
            }
        }
        values.zm = meta.finish();
        values.zm2 = values.zm * values.zm;
        values.p_value = normal_two_sided_p(values.zm);

        write_meta_row(out, variant_id, values);
        if (!out) {
            return {false, "failed while writing output file '" + output_file + "'"};
        }
        ++info.rows_written;
    }

    if (in.bad()) {
        return {false, "failed while reading counts file '" + counts_file + "'"};
    }

    out.flush();
    if (!out) {
        return {false, "failed while writing output file '" + output_file + "'"};
    }
    out.close();
    if (out.fail()) {
        return {false, "failed while closing output file '" + output_file + "'"};
    }
    if (strata_out.is_open()) {
        strata_out.flush();
        if (!strata_out) {
            return {false, "failed while writing strata output file '" +
                               strata_file + "'"};
        }
        strata_out.close();
        if (strata_out.fail()) {
            return {false, "failed while closing strata output file '" +
                               strata_file + "'"};
        }
    }
    return RunResult{true, {}};
}

}  // namespace pophwe
