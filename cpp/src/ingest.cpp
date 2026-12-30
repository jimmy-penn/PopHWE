#include "pophwe/ingest.hpp"

#include <zlib.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

namespace pophwe {
namespace {

// A group key is numeric for GrafAnc tables and a string for generic
// population tables.  The active table format decides which alternative is
// constructed; all keys in one run use the same alternative.
using Key = std::variant<std::int64_t, std::string>;

RunResult fail(std::string message) {
    return RunResult{false, std::move(message)};
}

Key int_key(std::int64_t value) {
    return Key{std::in_place_index<0>, value};
}

Key string_key(std::string value) {
    return Key{std::in_place_index<1>, std::move(value)};
}

std::string key_label(const Key& key) {
    if (const auto* value = std::get_if<std::int64_t>(&key)) {
        return std::to_string(*value);
    }
    return std::get<std::string>(key);
}

bool key_is_excluded(const Key& key, bool is_grafanc) {
    if (is_grafanc) {
        const auto* value = std::get_if<std::int64_t>(&key);
        return value != nullptr && *value == 0;
    }
    const auto* value = std::get_if<std::string>(&key);
    return value != nullptr && *value == "0";
}

Key excluded_key(bool is_grafanc) {
    return is_grafanc ? int_key(0) : string_key("0");
}

bool starts_with_ci(std::string_view text, std::string_view prefix) {
    if (text.size() < prefix.size()) {
        return false;
    }
    for (std::size_t i = 0; i < prefix.size(); ++i) {
        const auto left = static_cast<unsigned char>(text[i]);
        const auto right = static_cast<unsigned char>(prefix[i]);
        if (std::tolower(left) != std::tolower(right)) {
            return false;
        }
    }
    return true;
}

bool ends_with_ci(std::string_view text, std::string_view suffix) {
    if (text.size() < suffix.size()) {
        return false;
    }
    const std::size_t offset = text.size() - suffix.size();
    for (std::size_t i = 0; i < suffix.size(); ++i) {
        const auto left = static_cast<unsigned char>(text[offset + i]);
        const auto right = static_cast<unsigned char>(suffix[i]);
        if (std::tolower(left) != std::tolower(right)) {
            return false;
        }
    }
    return true;
}

std::string_view trim_view(std::string_view text) {
    std::size_t begin = 0;
    std::size_t end = text.size();
    while (begin < end && std::isspace(static_cast<unsigned char>(text[begin])) != 0) {
        ++begin;
    }
    while (end > begin && std::isspace(static_cast<unsigned char>(text[end - 1])) != 0) {
        --end;
    }
    return text.substr(begin, end - begin);
}

std::string trim_copy(std::string_view text) {
    const auto trimmed = trim_view(text);
    return std::string(trimmed);
}

std::string to_lower_ascii(std::string_view text) {
    std::string result;
    result.reserve(text.size());
    for (const char ch : text) {
        result.push_back(
            static_cast<char>(std::tolower(static_cast<unsigned char>(ch))));
    }
    return result;
}

bool is_blank(std::string_view text) {
    for (const char ch : text) {
        if (std::isspace(static_cast<unsigned char>(ch)) == 0) {
            return false;
        }
    }
    return true;
}

void split_tabs(std::string_view text, std::vector<std::string_view>& fields) {
    fields.clear();
    std::size_t start = 0;
    for (;;) {
        const std::size_t tab = text.find('\t', start);
        if (tab == std::string_view::npos) {
            fields.push_back(text.substr(start));
            break;
        }
        fields.push_back(text.substr(start, tab - start));
        start = tab + 1;
    }
}

bool read_text_line(std::ifstream& input, std::string& line) {
    if (!std::getline(input, line)) {
        return false;
    }
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
    return true;
}

bool parse_int64(std::string_view text, std::int64_t& value) {
    text = trim_view(text);
    if (text.empty()) {
        return false;
    }
    // The legacy int() conversion accepts a leading plus sign.
    if (text.front() == '+') {
        text.remove_prefix(1);
        if (text.empty()) {
            return false;
        }
    }
    std::int64_t parsed = 0;
    const auto result =
        std::from_chars(text.data(), text.data() + text.size(), parsed, 10);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
        return false;
    }
    value = parsed;
    return true;
}

// Merge-list group IDs are validated with isdigit() in the legacy code, so
// signs are not accepted there even though AncGroupID itself accepts them.
bool parse_digits_int64(std::string_view text, std::int64_t& value) {
    text = trim_view(text);
    if (text.empty()) {
        return false;
    }
    for (const char ch : text) {
        if (ch < '0' || ch > '9') {
            return false;
        }
    }
    std::int64_t parsed = 0;
    const auto result =
        std::from_chars(text.data(), text.data() + text.size(), parsed, 10);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
        return false;
    }
    value = parsed;
    return true;
}

bool parse_double(std::string_view text, double& value) {
    text = trim_view(text);
    if (text.empty()) {
        return false;
    }
    if (text.front() == '+') {
        text.remove_prefix(1);
        if (text.empty()) {
            return false;
        }
    }
    double parsed = 0.0;
    const auto result = std::from_chars(
        text.data(), text.data() + text.size(), parsed, std::chars_format::general);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size() ||
        !std::isfinite(parsed)) {
        return false;
    }
    value = parsed;
    return true;
}

// Computes base * 100 + add without overflowing int64_t.  add is always in
// [0, 100] for the callers below.
bool scale_by_100_plus(std::int64_t base, std::int64_t add, std::int64_t& value) {
    constexpr std::int64_t kMax = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t kMin = std::numeric_limits<std::int64_t>::min();
    if (base >= 0) {
        if (base > (kMax - add) / 100) {
            return false;
        }
    } else if (base < kMin / 100) {
        return false;
    }
    value = base * 100 + add;
    return true;
}

// Legacy int(raw / bin_width) followed by clamping to [0, 99] and adding one.
int mix_bin_index(double raw, int bin_width) {
    const double quotient = raw / static_cast<double>(bin_width);
    if (!(quotient > 0.0)) {
        return 0;
    }
    if (quotient >= 100.0) {
        return 99;
    }
    return static_cast<int>(quotient);
}

class GzipReader {
public:
    enum class Status { line, eof, error };

    GzipReader() : buffer_(kOutputChunkSize) {}
    GzipReader(const GzipReader&) = delete;
    GzipReader& operator=(const GzipReader&) = delete;

    ~GzipReader() {
        if (initialized_) {
            (void)inflateEnd(&stream_);
        }
        if (file_ != nullptr) {
            (void)std::fclose(file_);
        }
    }

    bool open(const std::string& path, std::string& error) {
        path_ = path;
        file_ = std::fopen(path.c_str(), "rb");
        if (file_ == nullptr) {
            error = "didn't find VCF file " + path;
            return false;
        }
        stream_ = z_stream{};
        // 15 + 16 selects gzip-only decoding with a 32 KiB window.  Unlike the
        // gz* helpers, this never reads plain text transparently: non-gzip
        // input fails with Z_DATA_ERROR.
        if (inflateInit2(&stream_, 15 + 16) != Z_OK) {
            error = "failed to initialize gzip reader for VCF file " + path;
            return false;
        }
        initialized_ = true;
        return true;
    }

    // Returns a view into the internal decompression buffer.  The view stays
    // valid until the next call to read_line() and is never copied for lines
    // that fit in the buffer (the common case).  Only lines larger than the
    // whole buffer are copied into a grown buffer as they are assembled.
    Status read_line(std::string_view& line, std::string& error) {
        line = {};
        for (;;) {
            if (pos_ < len_) {
                const char* const start = buffer_.data() + pos_;
                const std::size_t available = len_ - pos_;
                const void* const newline = std::memchr(start, '\n', available);
                if (newline != nullptr) {
                    const std::size_t length =
                        static_cast<std::size_t>(static_cast<const char*>(newline) - start);
                    line = std::string_view(start, length);
                    if (!line.empty() && line.back() == '\r') {
                        line.remove_suffix(1);
                    }
                    pos_ += length + 1;
                    return Status::line;
                }

                if (finished_) {
                    line = std::string_view(start, available);
                    if (!line.empty() && line.back() == '\r') {
                        line.remove_suffix(1);
                    }
                    pos_ = len_;
                    return line.empty() ? Status::eof : Status::line;
                }

                // Keep the partial line at the front of the buffer and append
                // the next decompressed chunk after it.
                if (pos_ != 0) {
                    std::memmove(buffer_.data(), start, available);
                    pos_ = 0;
                    len_ = available;
                }
                if (len_ == buffer_.size()) {
                    buffer_.resize(buffer_.size() * 2);
                }
            } else {
                if (finished_) {
                    return Status::eof;
                }
                pos_ = 0;
                len_ = 0;
            }

            if (!pump(error)) {
                return Status::error;
            }
        }
    }

private:
    static constexpr std::size_t kOutputChunkSize = 1024u * 1024u;
    static constexpr std::size_t kInputChunkSize = 256u * 1024u;

    // Decompress the next chunk into buffer_.  Returns true when either output
    // was produced or the whole gzip stream ended cleanly; returns false with
    // a diagnostic on read, CRC/trailer, corruption, or truncation errors.
    bool pump(std::string& error) {
        for (;;) {
            if (stream_.avail_in == 0 && !input_eof_) {
                const std::size_t got =
                    std::fread(in_.data(), 1, in_.size(), file_);
                if (got == 0) {
                    if (std::ferror(file_) != 0) {
                        error = "failed reading VCF file " + path_ +
                                ": input read error";
                        return false;
                    }
                    input_eof_ = true;
                } else {
                    stream_.next_in = in_.data();
                    stream_.avail_in = static_cast<uInt>(got);
                }
            }

            if (!member_active_) {
                // gzip readers (including Python's gzip and zlib's gzread)
                // ignore zero padding between or after members.  Only skip it
                // after at least one complete member; leading zero bytes are
                // not a valid gzip stream.
                if (seen_member_) {
                    while (stream_.avail_in > 0 && *stream_.next_in == 0) {
                        ++stream_.next_in;
                        --stream_.avail_in;
                    }
                }
                if (input_eof_ && stream_.avail_in == 0) {
                    if (!seen_member_) {
                        error = "failed reading VCF file " + path_ +
                                ": not a gzip-compressed file (empty or non-gzip input)";
                        return false;
                    }
                    finished_ = true;
                    return true;
                }
                if (stream_.avail_in == 0) {
                    continue;  // refill the input buffer at the top of the loop
                }
                // Reset for the next member while keeping any bytes that
                // followed the previous member in next_in/avail_in.  This is
                // what supports concatenated gzip (including BGZF) streams.
                if (inflateReset(&stream_) != Z_OK) {
                    error = "failed reading VCF file " + path_ +
                            ": cannot reset gzip stream";
                    return false;
                }
                member_active_ = true;
                seen_member_ = true;
            }

            const std::size_t capacity = buffer_.size() - len_;
            stream_.next_out = reinterpret_cast<Bytef*>(buffer_.data() + len_);
            stream_.avail_out = static_cast<uInt>(capacity);
            const uInt input_before = stream_.avail_in;
            const int result = inflate(&stream_, Z_NO_FLUSH);
            const std::size_t produced = capacity - stream_.avail_out;

            if (result == Z_STREAM_END) {
                // inflate has verified the CRC32 and ISIZE trailer before it
                // returns Z_STREAM_END.  Ending without it is truncation.
                member_active_ = false;
                if (produced > 0) {
                    len_ += produced;
                    return true;
                }
                continue;
            }

            if (produced > 0 && (result == Z_OK || result == Z_BUF_ERROR)) {
                len_ += produced;
                return true;
            }

            if (result == Z_OK || result == Z_BUF_ERROR) {
                if (stream_.avail_in == 0) {
                    if (input_eof_) {
                        error = "failed reading VCF file " + path_ +
                                ": truncated gzip stream (unexpected end of compressed data)";
                        return false;
                    }
                    continue;  // refill the input buffer at the top of the loop
                }
                if (result == Z_BUF_ERROR ||
                    stream_.avail_in == input_before) {
                    error = "failed reading VCF file " + path_ +
                            ": corrupt or truncated gzip stream (no decompression progress)";
                    return false;
                }
                continue;
            }

            error = "failed reading VCF file " + path_ +
                    ": corrupt or invalid gzip stream";
            if (stream_.msg != nullptr && stream_.msg[0] != '\0') {
                error += " (";
                error += stream_.msg;
                error += ")";
            }
            return false;
        }
    }

    FILE* file_{nullptr};
    z_stream stream_{};
    bool initialized_{false};
    bool member_active_{false};
    bool seen_member_{false};
    bool input_eof_{false};
    bool finished_{false};
    std::string path_;
    std::vector<char> buffer_;
    std::array<unsigned char, kInputChunkSize> in_{};
    std::size_t pos_{0};
    std::size_t len_{0};
};

struct PopulationTable {
    bool is_grafanc{false};
    std::size_t num_columns{0};
    int pop_col{-1};
    std::string pop_col_name;
    int anc_id_col{-1};
    int raw_pf_col{-1};
    int raw_pa_col{-1};
    std::unordered_map<std::string, std::optional<Key>> assignments;
    std::size_t rows{0};
};

bool compute_grafanc_key(
    const std::vector<std::string_view>& fields,
    const PopulationTable& table,
    const CountsOptions& options,
    const std::string& path,
    std::size_t row,
    const std::string& sample,
    std::optional<Key>& key,
    std::string& error) {
    key.reset();

    const auto column_error = [&](std::string_view column, int column_index,
                                  std::string_view value,
                                  std::string_view reason) {
        error = "Malformed " + std::string(column) + " value '" +
                std::string(value) + "' for sample " + sample + " in row " +
                std::to_string(row) + " of " + path + " (column " +
                std::to_string(static_cast<std::size_t>(column_index) + 1) +
                "): " + std::string(reason);
    };

    const std::string_view anc_text =
        fields[static_cast<std::size_t>(table.anc_id_col)];
    std::int64_t sub_id = 0;
    if (!parse_int64(anc_text, sub_id)) {
        column_error("AncGroupID", table.anc_id_col, anc_text,
                     "expected an integer ancestry group ID");
        return false;
    }

    const auto is_special = [](std::int64_t id) {
        return id == 107 || id == 601 || id == 602 || id == 603;
    };

    std::int64_t base = sub_id;
    if (!options.use_sub_anc) {
        if (is_special(sub_id)) {
            base = sub_id;
        } else {
            // The legacy code computes int(sub_anc_id / 100) * 100.
            base = (sub_id / 100) * 100;
        }
    }

    if (options.num_mix_groups > 1) {
        const int bin_width = 100 / options.num_mix_groups;
        std::int64_t add = 0;

        if (is_special(sub_id)) {
            int bin_id = 0;
            if (base == 107 || base == 601) {
                if (table.raw_pf_col < 0) {
                    error = "didn't find RawPf column in " + path;
                    return false;
                }
                const std::string_view raw_text =
                    fields[static_cast<std::size_t>(table.raw_pf_col)];
                double raw_pf = 0.0;
                if (!parse_double(raw_text, raw_pf)) {
                    column_error("RawPf", table.raw_pf_col, raw_text,
                                 "expected a finite numeric value for this split group");
                    return false;
                }
                bin_id = mix_bin_index(raw_pf, bin_width);
            } else if (base == 603) {
                // The legacy condition tests 603 twice.  Group 602 therefore
                // falls through with bin_id == 0 and becomes base*100 + 1.
                if (table.raw_pa_col < 0) {
                    error = "didn't find RawPa column in " + path;
                    return false;
                }
                const std::string_view raw_text =
                    fields[static_cast<std::size_t>(table.raw_pa_col)];
                double raw_pa = 0.0;
                if (!parse_double(raw_text, raw_pa)) {
                    column_error("RawPa", table.raw_pa_col, raw_text,
                                 "expected a finite numeric value for this split group");
                    return false;
                }
                bin_id = mix_bin_index(raw_pa, bin_width);
            }
            add = bin_id + 1;
        }

        std::int64_t scaled = 0;
        if (!scale_by_100_plus(base, add, scaled)) {
            column_error("AncGroupID", table.anc_id_col, anc_text,
                         "ancestry group ID overflows after --num_mix_groups scaling");
            return false;
        }
        base = scaled;
    }

    key = int_key(base);
    return true;
}

RunResult read_population_table(const std::string& path, const CountsOptions& options,
                                PopulationTable& table) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        return fail("didn't find sample population file " + path);
    }

    std::string line;
    std::vector<std::string_view> fields;
    bool have_header = false;
    std::size_t data_row = 0;

    while (read_text_line(input, line)) {
        const std::string stripped = trim_copy(line);
        if (stripped.empty()) {
            continue;
        }
        split_tabs(stripped, fields);

        if (!have_header) {
            std::vector<std::string> header;
            header.reserve(fields.size());
            for (const auto field : fields) {
                header.emplace_back(field);
            }

            if (header.empty() || !starts_with_ci(header[0], "sample")) {
                return fail("Invalid header in sample population file " + path + ": " +
                            stripped +
                            " (the first column should be a Sample column)");
            }

            table.num_columns = header.size();

            table.is_grafanc = header.size() > 26 && header[2] == "GD1" &&
                               header.back() == "AncGroupID";

            const auto find_column = [&header](std::string_view name) -> int {
                for (std::size_t i = 0; i < header.size(); ++i) {
                    if (header[i] == name) {
                        return static_cast<int>(i);
                    }
                }
                return -1;
            };

            if (table.is_grafanc) {
                table.anc_id_col = find_column("AncGroupID");
                table.raw_pf_col = find_column("RawPf");
                table.raw_pa_col = find_column("RawPa");
                if (table.anc_id_col < 0) {
                    return fail("didn't find AncGroupID column in " + path);
                }
                if (options.num_mix_groups > 1 &&
                    (table.raw_pf_col < 0 || table.raw_pa_col < 0)) {
                    return fail("didn't find RawPf/RawPa column in " + path);
                }
            } else {
                for (std::size_t i = 1; i < header.size(); ++i) {
                    if (starts_with_ci(header[i], "population")) {
                        table.pop_col = static_cast<int>(i);
                        table.pop_col_name = header[i];
                        break;
                    }
                }
                if (table.pop_col < 0) {
                    return fail("Invalid header in sample population file " + path + ": " +
                                stripped + " (cannot find a Population column)");
                }
            }

            have_header = true;
            continue;
        }

        ++data_row;
        if (fields.size() != table.num_columns) {
            return fail("Row " + std::to_string(data_row) + " has " +
                        std::to_string(fields.size()) + " values, expected " +
                        std::to_string(table.num_columns) + " in " + path);
        }

        std::string sample(fields[0]);
        if (sample.empty()) {
            return fail("Row " + std::to_string(data_row) +
                        " has an empty sample ID in " + path);
        }
        if (table.assignments.find(sample) != table.assignments.end()) {
            return fail("Duplicate sample ID " + sample +
                        " in sample population file " + path);
        }

        std::optional<Key> key;
        if (table.is_grafanc) {
            std::string key_error;
            if (!compute_grafanc_key(fields, table, options, path, data_row,
                                     sample, key, key_error)) {
                return fail(std::move(key_error));
            }
        } else {
            const std::string_view population =
                fields[static_cast<std::size_t>(table.pop_col)];
            if (is_blank(population)) {
                return fail("Empty " + table.pop_col_name + " value for sample " +
                            sample + " in row " + std::to_string(data_row) +
                            " of " + path + " (column " +
                            std::to_string(table.pop_col + 1) + ")");
            }
            key = string_key(std::string(population));
        }

        table.assignments.emplace(std::move(sample), std::move(key));
        ++table.rows;
    }

    if (input.bad()) {
        return fail("failed reading sample population file " + path);
    }
    if (!have_header) {
        return fail("Sample population file " + path + " is empty");
    }
    return RunResult{true, {}};
}

bool read_vcf_header(GzipReader& reader, const std::string& path,
                     std::vector<std::string>& samples, std::string& error) {
    static constexpr std::array<std::string_view, 9> kExpectedHeader = {
        "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"};

    std::string_view line;
    std::vector<std::string_view> fields;
    for (;;) {
        const auto status = reader.read_line(line, error);
        if (status == GzipReader::Status::error) {
            return false;
        }
        if (status == GzipReader::Status::eof) {
            error = "didn't find #CHROM header in VCF file " + path;
            return false;
        }
        if (is_blank(line)) {
            continue;
        }
        if (!line.empty() && line[0] == '#') {
            if (line.compare(0, 6, "#CHROM") == 0) {
                split_tabs(line, fields);
                if (fields.size() < kExpectedHeader.size()) {
                    error = "Invalid #CHROM header in VCF file " + path;
                    return false;
                }
                for (std::size_t i = 0; i < kExpectedHeader.size(); ++i) {
                    if (fields[i] != kExpectedHeader[i]) {
                        error = "Invalid #CHROM header in VCF file " + path +
                                ": expected " + std::string(kExpectedHeader[i]) +
                                " in column " + std::to_string(i + 1);
                        return false;
                    }
                }
                samples.clear();
                samples.reserve(fields.size() - kExpectedHeader.size());
                for (std::size_t i = kExpectedHeader.size(); i < fields.size(); ++i) {
                    samples.emplace_back(fields[i]);
                }
                if (samples.empty()) {
                    error = "Invalid #CHROM header in VCF file " + path +
                            ": no sample columns found after FORMAT";
                    return false;
                }
                std::unordered_map<std::string, std::size_t> seen;
                seen.reserve(samples.size());
                for (std::size_t i = 0; i < samples.size(); ++i) {
                    const std::string& sample = samples[i];
                    if (sample.empty()) {
                        error = "Invalid sample name in VCF file " + path +
                                ": empty sample name in column " +
                                std::to_string(kExpectedHeader.size() + i + 1);
                        return false;
                    }
                    if (!seen.emplace(sample, i).second) {
                        error = "Duplicate sample name '" + sample +
                                "' in VCF file " + path;
                        return false;
                    }
                }
                return true;
            }
            continue;
        }
        error = "VCF record found before #CHROM header in VCF file " + path;
        return false;
    }
}

void build_group_plan(const std::vector<std::optional<Key>>& assignments,
                      bool is_grafanc, std::map<Key, std::uint64_t>& groups,
                      std::size_t& excluded, std::size_t& unassigned) {
    groups.clear();
    excluded = 0;
    unassigned = 0;
    for (const auto& assignment : assignments) {
        if (!assignment.has_value()) {
            ++unassigned;
            continue;
        }
        if (key_is_excluded(*assignment, is_grafanc)) {
            ++excluded;
            continue;
        }
        ++groups[*assignment];
    }
}

RunResult apply_merge_list(const std::string& path, bool is_grafanc,
                           const std::map<Key, std::uint64_t>& current_groups,
                           std::vector<std::optional<Key>>& assignments) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        return fail("didn't find merge list file " + path);
    }

    std::string line;
    if (!read_text_line(input, line)) {
        return fail("Invalid header in merge list file " + path + ": file is empty");
    }
    const std::string header = trim_copy(line);
    if (header != "Ancestries\tMergeTo") {
        return fail("Invalid header in merge list file " + path + ": " + header +
                    " (expected header is: Ancestries\tMergeTo)");
    }

    std::vector<std::string_view> fields;
    std::map<Key, Key> source_targets;
    std::map<Key, Key> remap;

    while (read_text_line(input, line)) {
        const std::string stripped = trim_copy(line);
        if (stripped.empty()) {
            continue;
        }
        split_tabs(stripped, fields);
        if (fields.size() != 2) {
            return fail("Invalid line in merge list file " + path + ": " + stripped);
        }

        const std::string target_text = trim_copy(fields[1]);
        bool remove_target = false;
        Key target_key;
        if (is_grafanc) {
            std::int64_t target_id = 0;
            if (!parse_digits_int64(target_text, target_id)) {
                return fail("Invalid ancestry group ID in merge list file " + path +
                            ": " + target_text);
            }
            if (target_id == 0) {
                remove_target = true;
            } else {
                target_key = int_key(target_id);
                if (current_groups.find(target_key) == current_groups.end()) {
                    return fail("Ancestry group " + std::to_string(target_id) +
                                " in merge list file " + path +
                                " is not found in the current ancestry groups");
                }
            }
        } else {
            const std::string lower_target = to_lower_ascii(target_text);
            if (lower_target == "none" || lower_target == "remove" ||
                lower_target == "0") {
                remove_target = true;
            } else {
                target_key = string_key(target_text);
                if (current_groups.find(target_key) == current_groups.end()) {
                    return fail("Ancestry group " + target_text +
                                " in merge list file " + path +
                                " is not found in the current ancestry groups");
                }
            }
        }
        if (remove_target) {
            target_key = excluded_key(is_grafanc);
        }

        std::string left(fields[0]);
        std::string cleaned;
        cleaned.reserve(left.size());
        for (const char ch : left) {
            if (ch != '"') {
                cleaned.push_back(ch);
            }
        }

        std::size_t start = 0;
        for (;;) {
            const std::size_t comma = cleaned.find(',', start);
            const std::size_t length =
                comma == std::string::npos ? std::string::npos : comma - start;
            const std::string token =
                trim_copy(std::string_view(cleaned).substr(start, length));
            if (!token.empty()) {
                Key source_key;
                if (is_grafanc) {
                    std::int64_t source_id = 0;
                    if (!parse_digits_int64(token, source_id)) {
                        return fail("Invalid ancestry group ID in merge list file " +
                                    path + ": " + token);
                    }
                    source_key = int_key(source_id);
                    if (current_groups.find(source_key) == current_groups.end()) {
                        return fail("Ancestry group " + std::to_string(source_id) +
                                    " in merge list file " + path +
                                    " is not found in the current ancestry groups");
                    }
                } else {
                    source_key = string_key(token);
                    if (current_groups.find(source_key) == current_groups.end()) {
                        return fail("Ancestry group " + token +
                                    " in merge list file " + path +
                                    " is not found in the current ancestry groups");
                    }
                }

                const auto previous = source_targets.find(source_key);
                if (previous != source_targets.end()) {
                    return fail("Ancestry group " + key_label(source_key) +
                                " is already assigned to ancestry group " +
                                key_label(previous->second) + " in merge list file " +
                                path);
                }
                source_targets.emplace(source_key, target_key);
                if (!(source_key == target_key)) {
                    remap.emplace(source_key, target_key);
                }
            }
            if (comma == std::string::npos) {
                break;
            }
            start = comma + 1;
        }
    }

    if (input.bad()) {
        return fail("failed reading merge list file " + path);
    }

    for (auto& assignment : assignments) {
        if (!assignment.has_value()) {
            continue;
        }
        const auto it = remap.find(*assignment);
        if (it != remap.end()) {
            assignment = it->second;
        }
    }
    return RunResult{true, {}};
}

int find_gt_index(std::string_view format) {
    int index = 0;
    std::size_t start = 0;
    for (;;) {
        const std::size_t colon = format.find(':', start);
        const std::size_t length =
            colon == std::string_view::npos ? format.size() - start : colon - start;
        if (format.substr(start, length) == "GT") {
            return index;
        }
        if (colon == std::string_view::npos) {
            return -1;
        }
        start = colon + 1;
        ++index;
    }
}

std::optional<std::string_view> extract_subfield(std::string_view sample,
                                                 int index) {
    std::size_t start = 0;
    for (int i = 0; i < index; ++i) {
        const std::size_t colon = sample.find(':', start);
        if (colon == std::string_view::npos) {
            return std::nullopt;
        }
        start = colon + 1;
    }
    const std::size_t colon = sample.find(':', start);
    const std::size_t length =
        colon == std::string_view::npos ? sample.size() - start : colon - start;
    return sample.substr(start, length);
}

// Returns 0 for 0/0, 1 for 0/1, 2 for 1/0, 3 for 1/1, and -1 for any
// missing or unsupported genotype.
int genotype_pair(std::string_view genotype) {
    if (genotype.size() != 3) {
        return -1;
    }
    const char separator = genotype[1];
    if (separator != '/' && separator != '|') {
        return -1;
    }
    const char first = genotype[0];
    const char second = genotype[2];
    if ((first != '0' && first != '1') || (second != '0' && second != '1')) {
        return -1;
    }
    return (first - '0') * 2 + (second - '0');
}

void write_variant_id(std::string& output, const std::vector<std::string_view>& fields) {
    std::string_view id = fields[2];
    if (!id.empty() && starts_with_ci(id, "rs")) {
        output.assign(id.data(), id.size());
        return;
    }

    output.clear();
    output.reserve(fields[0].size() + fields[1].size() + fields[3].size() +
                   fields[4].size() + 3);
    output += fields[0];
    output.push_back('_');
    output += fields[1];
    output.push_back('_');
    output += fields[3];
    output.push_back('_');
    output += fields[4];
}

// ---------------------------------------------------------------------------
// PLINK 1 binary genotype set (.bed / .bim / .fam)
// ---------------------------------------------------------------------------

struct PlinkSet {
    std::string bed_path;
    std::string bim_path;
    std::string fam_path;
    std::uint64_t num_variants{};
    std::size_t bytes_per_variant{};
};

bool is_plink_extension(const std::string& path) {
    return ends_with_ci(path, ".bed") || ends_with_ci(path, ".bim") ||
           ends_with_ci(path, ".fam");
}

void split_whitespace(std::string_view text, std::vector<std::string_view>& fields) {
    fields.clear();
    std::size_t i = 0;
    while (i < text.size()) {
        while (i < text.size() && (text[i] == ' ' || text[i] == '\t')) {
            ++i;
        }
        if (i == text.size()) {
            break;
        }
        const std::size_t start = i;
        while (i < text.size() && text[i] != ' ' && text[i] != '\t') {
            ++i;
        }
        fields.push_back(text.substr(start, i - start));
    }
}

// The family/individual ID used by .fam is its second field.  The VCF sample
// names and sample-population tables in this project use individual IDs.
bool read_plink_fam(const std::string& path, std::vector<std::string>& samples,
                    std::string& error) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        error = "didn't find PLINK .fam file " + path;
        return false;
    }

    std::string line;
    std::vector<std::string_view> fields;
    fields.reserve(8);
    std::unordered_map<std::string, std::size_t> seen;
    std::uint64_t line_number = 0;
    while (read_text_line(input, line)) {
        ++line_number;
        if (is_blank(line)) {
            continue;
        }
        split_whitespace(line, fields);
        if (fields.size() != 6) {
            error = "Invalid line " + std::to_string(line_number) +
                    " in PLINK .fam file " + path +
                    ": expected 6 whitespace-separated fields";
            return false;
        }
        const std::string sample(fields[1]);
        if (!seen.emplace(sample, samples.size()).second) {
            error = "Duplicate sample name '" + sample + "' in PLINK .fam file " +
                    path;
            return false;
        }
        samples.push_back(sample);
    }
    if (input.bad()) {
        error = "failed reading PLINK .fam file " + path;
        return false;
    }
    if (samples.empty()) {
        error = "Invalid PLINK .fam file " + path + ": no sample rows found";
        return false;
    }
    return true;
}

bool validate_plink_bim(const std::string& path, std::uint64_t& variant_count,
                        std::string& error) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        error = "didn't find PLINK .bim file " + path;
        return false;
    }

    std::string line;
    std::vector<std::string_view> fields;
    fields.reserve(8);
    std::uint64_t line_number = 0;
    std::uint64_t count = 0;
    while (read_text_line(input, line)) {
        ++line_number;
        if (is_blank(line)) {
            continue;
        }
        split_whitespace(line, fields);
        if (fields.size() != 6) {
            error = "Invalid line " + std::to_string(line_number) +
                    " in PLINK .bim file " + path +
                    ": expected 6 whitespace-separated fields";
            return false;
        }
        ++count;
    }
    if (input.bad()) {
        error = "failed reading PLINK .bim file " + path;
        return false;
    }
    variant_count = count;
    return true;
}

bool validate_plink_bed(const std::string& path, std::uint64_t variant_count,
                        std::size_t sample_count, std::size_t& bytes_per_variant,
                        std::string& error) {
    bytes_per_variant = (sample_count + 3) / 4;
    std::ifstream input(path, std::ios::binary | std::ios::ate);
    if (!input) {
        error = "didn't find PLINK .bed file " + path;
        return false;
    }
    const std::streamoff end = input.tellg();
    if (end < 0) {
        error = "failed determining size of PLINK .bed file " + path;
        return false;
    }
    const auto file_size = static_cast<std::uint64_t>(end);
    input.seekg(0, std::ios::beg);
    unsigned char magic[3] = {};
    input.read(reinterpret_cast<char*>(magic), 3);
    if (input.gcount() != 3) {
        error = "Invalid PLINK .bed file " + path + ": file is too short";
        return false;
    }
    if (magic[0] != 0x6c || magic[1] != 0x1b) {
        error = "Invalid PLINK .bed file " + path +
                ": bad magic bytes (expected 6c 1b)";
        return false;
    }
    if (magic[2] != 0x01) {
        if (magic[2] == 0x00) {
            error = "Unsupported PLINK .bed file " + path +
                    ": individual-major mode is not supported (expected SNP-major "
                    "mode 0x01)";
        } else {
            error = "Unsupported PLINK .bed file " + path +
                    ": expected SNP-major mode (0x01)";
        }
        return false;
    }
    if (variant_count >
        (std::numeric_limits<std::uint64_t>::max() - 3) / bytes_per_variant) {
        error = "Invalid PLINK .bed file " + path + ": variant count is too large";
        return false;
    }
    const std::uint64_t expected =
        3 + variant_count * static_cast<std::uint64_t>(bytes_per_variant);
    if (file_size != expected) {
        error = "Invalid PLINK .bed file " + path + ": size is " +
                std::to_string(file_size) + " bytes, expected " +
                std::to_string(expected) + " for " +
                std::to_string(variant_count) + " variants and " +
                std::to_string(sample_count) + " samples";
        return false;
    }
    return true;
}

RunResult open_plink_set(const std::string& input, PlinkSet& set,
                         std::vector<std::string>& samples) {
    const std::string stem = input.substr(0, input.size() - 4);
    set.bed_path = ends_with_ci(input, ".bed") ? input : stem + ".bed";
    set.bim_path = ends_with_ci(input, ".bim") ? input : stem + ".bim";
    set.fam_path = ends_with_ci(input, ".fam") ? input : stem + ".fam";

    std::string error;
    if (!read_plink_fam(set.fam_path, samples, error)) {
        return fail(std::move(error));
    }
    if (!validate_plink_bim(set.bim_path, set.num_variants, error)) {
        return fail(std::move(error));
    }
    if (!validate_plink_bed(set.bed_path, set.num_variants, samples.size(),
                            set.bytes_per_variant, error)) {
        return fail(std::move(error));
    }
    return RunResult{true, {}};
}

void write_plink_variant_id(std::string& output,
                            const std::vector<std::string_view>& fields) {
    // A meaningful PLINK variant ID is used verbatim.  PLINK's "." placeholder
    // is replaced with CHROM_POS_A1_A2 using the .bim column order.
    const std::string_view id = fields[1];
    if (id != ".") {
        output.assign(id.data(), id.size());
        return;
    }
    output.clear();
    output.reserve(fields[0].size() + fields[3].size() + fields[4].size() +
                   fields[5].size() + 3);
    output += fields[0];
    output.push_back('_');
    output += fields[3];
    output.push_back('_');
    output += fields[4];
    output.push_back('_');
    output += fields[5];
}

RunResult write_plink_counts(
    const PlinkSet& plink, const std::vector<std::string>& samples,
    const std::vector<std::optional<std::size_t>>& column_group,
    std::vector<GenotypeCounts>& counts, std::ofstream& output,
    const std::string& output_file, CountsRunInfo& info) {
    std::ifstream bed(plink.bed_path, std::ios::binary);
    if (!bed) {
        return fail("cannot open PLINK .bed file " + plink.bed_path +
                    " for reading");
    }
    unsigned char magic[3] = {};
    bed.read(reinterpret_cast<char*>(magic), 3);
    if (bed.gcount() != 3) {
        return fail("Invalid PLINK .bed file " + plink.bed_path +
                    ": file is too short");
    }

    std::ifstream bim(plink.bim_path, std::ios::binary);
    if (!bim) {
        return fail("cannot open PLINK .bim file " + plink.bim_path +
                    " for reading");
    }

    std::vector<unsigned char> packed(plink.bytes_per_variant);
    std::string line;
    std::string variant_id;
    std::vector<std::string_view> fields;
    fields.reserve(8);
    std::uint64_t record_number = 0;
    std::uint64_t written_number = 0;

    while (read_text_line(bim, line)) {
        if (is_blank(line)) {
            continue;
        }
        ++record_number;
        split_whitespace(line, fields);
        if (fields.size() != 6) {
            return fail("Invalid line in PLINK .bim file " + plink.bim_path +
                        ": expected 6 whitespace-separated fields");
        }
        if (!bed.read(reinterpret_cast<char*>(packed.data()),
                      static_cast<std::streamsize>(packed.size()))) {
            return fail("Invalid PLINK .bed file " + plink.bed_path +
                        ": file ended while reading variant " +
                        std::to_string(record_number));
        }

        write_plink_variant_id(variant_id, fields);
        std::fill(counts.begin(), counts.end(), GenotypeCounts{});
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const auto group = column_group[i];
            if (!group.has_value()) {
                continue;
            }
            const unsigned code =
                (static_cast<unsigned>(packed[i >> 2]) >> ((i & 3u) * 2u)) & 3u;
            // PLINK BED codes: 00 = A1/A1, 01 = missing, 10 = A1/A2,
            // 11 = A2/A2.  Map A1 to the A genotype and A2 to the B genotype.
            if (code == 0) {
                ++counts[*group].aa;
            } else if (code == 2) {
                ++counts[*group].ab;
            } else if (code == 3) {
                ++counts[*group].bb;
            }
        }

        write_counts_row(output, variant_id, counts);
        if (!output) {
            return fail("failed writing counts to output file " + output_file);
        }
        ++written_number;
        info.variants_read = record_number;
        info.variants_written = written_number;
    }
    if (bim.bad()) {
        return fail("failed reading PLINK .bim file " + plink.bim_path);
    }
    if (record_number != plink.num_variants) {
        return fail("PLINK .bim file " + plink.bim_path +
                    " changed while it was being read");
    }
    return RunResult{true, {}};
}

}  // namespace

RunResult run_counts(const std::string& genotype_file,
                     const std::string& sample_pop_file,
                     const std::string& output_file,
                     const CountsOptions& options,
                     CountsRunInfo& info) {
    info = CountsRunInfo{};

    if (options.num_mix_groups < 1 || options.num_mix_groups > 100) {
        return fail("--num_mix_groups must be between 1 and 100");
    }
    const bool vcf_input = ends_with_ci(genotype_file, ".vcf.gz");
    const bool plink_input = is_plink_extension(genotype_file);
    if (!vcf_input && !plink_input) {
        return fail("VCF file " + genotype_file +
                    " is not a .vcf.gz file (or a PLINK .bed/.bim/.fam file)");
    }
    if (!ends_with_ci(sample_pop_file, ".txt")) {
        return fail("Sample population file " + sample_pop_file +
                    " is not a .txt file");
    }

    std::string error;
    GzipReader vcf;
    PlinkSet plink;
    std::vector<std::string> vcf_samples;
    if (vcf_input) {
        if (!vcf.open(genotype_file, error)) {
            return fail(std::move(error));
        }
        if (!read_vcf_header(vcf, genotype_file, vcf_samples, error)) {
            return fail(std::move(error));
        }
    } else {
        RunResult plink_result = open_plink_set(genotype_file, plink, vcf_samples);
        if (!plink_result.ok) {
            return plink_result;
        }
    }

    PopulationTable table;
    RunResult table_result = read_population_table(sample_pop_file, options, table);
    if (!table_result.ok) {
        return table_result;
    }

    // Assignments stay indexed by VCF column.  A sample missing from the
    // population table is nullopt rather than a compressed/shifted index.
    // Empty and duplicate VCF sample names were already rejected.
    std::vector<std::optional<Key>> assignments(vcf_samples.size(),
                                                std::nullopt);
    for (std::size_t i = 0; i < vcf_samples.size(); ++i) {
        const std::string& sample = vcf_samples[i];
        const auto it = table.assignments.find(sample);
        if (it != table.assignments.end()) {
            assignments[i] = it->second;
        }
    }

    std::map<Key, std::uint64_t> groups;
    std::size_t excluded_samples = 0;
    std::size_t unassigned_samples = 0;
    build_group_plan(assignments, table.is_grafanc, groups, excluded_samples,
                     unassigned_samples);

    if (!options.merge_list.empty()) {
        RunResult merge_result = apply_merge_list(
            options.merge_list, table.is_grafanc, groups, assignments);
        if (!merge_result.ok) {
            return merge_result;
        }
        build_group_plan(assignments, table.is_grafanc, groups, excluded_samples,
                         unassigned_samples);
    }

    std::vector<std::string> labels;
    labels.reserve(groups.size());
    std::map<Key, std::size_t> group_index;
    for (const auto& entry : groups) {
        group_index.emplace(entry.first, labels.size());
        labels.push_back(key_label(entry.first));
    }

    // Final VCF-column-indexed mapping to output-group indices.  Excluded
    // samples become nullopt only in this counting map; assignments retain
    // the excluded key so the summary can count them correctly.
    std::vector<std::optional<std::size_t>> column_group(vcf_samples.size(),
                                                        std::nullopt);
    for (std::size_t i = 0; i < assignments.size(); ++i) {
        if (!assignments[i].has_value() ||
            key_is_excluded(*assignments[i], table.is_grafanc)) {
            continue;
        }
        const auto it = group_index.find(*assignments[i]);
        if (it != group_index.end()) {
            column_group[i] = it->second;
        }
    }

    info.vcf_samples = vcf_samples.size();
    info.pop_table_samples = table.rows;
    info.unassigned_vcf_samples = unassigned_samples;
    info.excluded_samples = excluded_samples;
    info.groups = labels.size();
    info.group_sizes.reserve(labels.size());
    for (const auto& entry : groups) {
        info.group_sizes.push_back(GroupSize{key_label(entry.first), entry.second});
    }

    // Preview: the VCF header, sample table, and the complete group/merge plan
    // have all been validated above.  Do not decompress or inspect variant
    // records, and do not create or write an output file.
    if (!options.use_groups) {
        return RunResult{true, {}};
    }

    std::ofstream output;
    if (output_file.empty()) {
        return fail("Output file path is empty");
    }
    output.open(output_file, std::ios::out | std::ios::trunc);
    if (!output.is_open()) {
        return fail("cannot create output file " + output_file + " for writing!");
    }
    write_counts_header(output, labels);
    if (!output) {
        return fail("failed writing header to output file " + output_file);
    }

    std::vector<GenotypeCounts> counts(labels.size());
    if (vcf_input) {
        std::vector<std::string_view> fields;
        fields.reserve(9 + vcf_samples.size());
        std::string_view line;
        std::string variant_id;
        std::uint64_t record_number = 0;
        std::uint64_t written_number = 0;
        const std::size_t expected_fields = 9 + vcf_samples.size();

        for (;;) {
            const auto status = vcf.read_line(line, error);
            if (status == GzipReader::Status::error) {
                return fail(std::move(error));
            }
            if (status == GzipReader::Status::eof) {
                break;
            }
            if (is_blank(line)) {
                continue;
            }
            if (!line.empty() && line[0] == '#') {
                if (line.compare(0, 6, "#CHROM") == 0) {
                    return fail("Duplicate #CHROM header in VCF file " +
                                genotype_file);
                }
                continue;
            }

            ++record_number;
            split_tabs(line, fields);
            if (fields.size() != expected_fields) {
                return fail("VCF record " + std::to_string(record_number) +
                            " in " + genotype_file + " has " +
                            std::to_string(fields.size()) +
                            " columns, expected exactly " +
                            std::to_string(expected_fields));
            }
            info.variants_read = record_number;

            write_variant_id(variant_id, fields);
            std::fill(counts.begin(), counts.end(), GenotypeCounts{});

            const int gt_index = find_gt_index(fields[8]);
            if (gt_index >= 0) {
                for (std::size_t i = 0; i < vcf_samples.size(); ++i) {
                    const auto group = column_group[i];
                    if (!group.has_value()) {
                        continue;
                    }
                    const auto genotype =
                        extract_subfield(fields[9 + i], gt_index);
                    if (!genotype.has_value()) {
                        continue;
                    }
                    const int pair = genotype_pair(*genotype);
                    if (pair < 0) {
                        continue;
                    }
                    GenotypeCounts& group_counts = counts[*group];
                    if (pair == 0) {
                        ++group_counts.aa;
                    } else if (pair == 3) {
                        ++group_counts.bb;
                    } else {
                        ++group_counts.ab;
                    }
                }
            }

            write_counts_row(output, variant_id, counts);
            if (!output) {
                return fail("failed writing counts to output file " +
                            output_file);
            }
            ++written_number;
            info.variants_written = written_number;
        }
    } else {
        RunResult write_result =
            write_plink_counts(plink, vcf_samples, column_group, counts,
                               output, output_file, info);
        if (!write_result.ok) {
            return write_result;
        }
    }

    output.flush();
    if (!output) {
        return fail("failed writing output file " + output_file);
    }
    output.close();
    if (output.fail()) {
        return fail("failed closing output file " + output_file);
    }
    info.output_written = true;

    return RunResult{true, {}};
}

}  // namespace pophwe
