#include "pophwe/ingest.hpp"
#include "pophwe/io.hpp"

#include <charconv>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iostream>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

namespace {

constexpr std::string_view kVersion = "0.1.0";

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

bool is_plink_path(std::string_view path) {
    return ends_with_ci(path, ".bed") || ends_with_ci(path, ".bim") ||
           ends_with_ci(path, ".fam");
}

enum class ParseOutcome {
    ok,
    help,
    error,
};

struct CountsCommand {
    pophwe::CountsOptions options;
    std::vector<std::string> positional;
};

struct HweCommand {
    pophwe::HweOptions options;
    std::vector<std::string> positional;
};

struct MetaCommand {
    pophwe::HweOptions options;
    std::string strata_out;
    std::vector<std::string> positional;
};

void print_top_help(std::ostream& out) {
    out << "pophwe " << kVersion
        << " - genotype counts and stratified HWE statistics from VCF or PLINK data\n"
        << "\n"
        << "Usage:\n"
        << "  pophwe counts <vcf.gz|genotype.bed> <sample_population> <output.tsv> [options]\n"
        << "  pophwe hwe <counts.tsv> <output.tsv> [options]\n"
        << "  pophwe meta <counts.tsv> <output.tsv> [options]\n"
        << "  pophwe help [counts|hwe|meta]\n"
        << "  pophwe --help\n"
        << "  pophwe --version\n"
        << "\n"
        << "Commands:\n"
        << "  counts   Assign VCF/PLINK samples to ancestry groups and count genotypes per group.\n"
        << "  hwe      Compute pooled and stratified HWE statistics from a counts TSV.\n"
        << "  meta     Exact HWE per stratum with Stouffer meta-analysis.\n"
        << "  help     Show this help, or help for one of the commands above.\n"
        << "\n"
        << "Options for counts:\n"
        << "  --use_sub_anc        Use sub-continental instead of super-continental ancestry groups.\n"
        << "  --num_mix_groups N   Further divide admixed groups into N subgroups (default: 1).\n"
        << "  --use_groups         Write the counts TSV to <output.tsv>.\n"
        << "  --merge_list FILE    Two-column TSV with header 'Ancestries' and 'MergeTo'.\n"
        << "  -h, --help           Show help for the counts command.\n"
        << "\n"
        << "Options for hwe:\n"
        << "  --min_pop_size N     Minimum pooled genotype count for a row (default: 10).\n"
        << "  --min_MAF F          Minimum minor allele frequency for a row (default: 0.01).\n"
        << "  -h, --help           Show help for the hwe command.\n"
        << "\n"
        << "Options for meta:\n"
        << "  --min_pop_size N     Minimum pooled genotype count for a row (default: 10).\n"
        << "  --min_MAF F          Minimum minor allele frequency for a row (default: 0.01).\n"
        << "  --strata_out FILE    Optional per-stratum exact p-value/z table.\n"
        << "  -h, --help           Show help for the meta command.\n"
        << "\n"
        << "Value options accept both '--option value' and '--option=value'. Options may\n"
        << "appear anywhere after the command name. '--' ends option parsing.\n"
        << "\n"
        << "There is no plotting command in this C++ program. Plotting remains a separate\n"
        << "Python stage: PlotPopHwe.py consumes the 14-column TSV written by 'pophwe hwe'\n"
        << "unchanged. No Python runtime is needed for the counts or hwe commands.\n";
}

void print_counts_help(std::ostream& out) {
    out << "Usage:\n"
        << "  pophwe counts <vcf.gz|genotype.bed> <sample_population> <output.tsv> [options]\n"
        << "\n"
        << "Assign VCF or PLINK samples to ancestry groups and count AA/AB/BB genotypes per group.\n"
        << "The counts TSV is written only when --use_groups is given.\n"
        << "\n"
        << "Positional arguments:\n"
        << "  <genotype>           Gzip-compressed VCF (.vcf.gz) or PLINK 1 binary set\n"
        << "                       (.bed/.bim/.fam). Pass any of the three PLINK files;\n"
        << "                       the other two are found from the same base name.\n"
        << "  <sample_population>  GrafAnc output or a generic Sample/Population TSV.\n"
        << "  <output.tsv>         Destination counts TSV (written only with --use_groups).\n"
        << "\n"
        << "Options:\n"
        << "  --use_sub_anc        Use sub-continental instead of super-continental ancestry groups.\n"
        << "  --num_mix_groups N   Further divide admixed groups into N subgroups (default: 1).\n"
        << "  --use_groups         Write the counts TSV to <output.tsv>.\n"
        << "  --merge_list FILE    Two-column TSV with header 'Ancestries' and 'MergeTo'.\n"
        << "  -h, --help           Show this help.\n"
        << "\n"
        << "Output header columns are 'VariantID' and 'AncID_<label>'; each group cell is\n"
        << "'aa/ab/bb'. Without --use_groups, no counts file is written.\n"
        << "\n"
        << "For PLINK input the BED file must be SNP-major. Genotype code 00 (A1/A1) is\n"
        << "counted as aa, 10 (A1/A2) as ab, 11 (A2/A2) as bb, and missing (01) is\n"
        << "skipped. FAM individual IDs (column 2) are matched to the sample table.\n"
        << "A BIM variant ID is used when it is not '.', otherwise CHROM_POS_A1_A2 is\n"
        << "constructed.\n"
        << "\n"
        << "There is no plotting command here. Plotting is a separate Python stage using\n"
        << "PlotPopHwe.py after 'pophwe hwe' produces the 14-column HWE TSV.\n";
}

void print_hwe_help(std::ostream& out) {
    out << "Usage:\n"
        << "  pophwe hwe <counts.tsv> <output.tsv> [options]\n"
        << "\n"
        << "Read per-group genotype counts and write the 14-column stratified HWE TSV.\n"
        << "\n"
        << "Positional arguments:\n"
        << "  <counts.tsv>         Counts TSV with a 'VariantID' column and 'aa/ab/bb' cells.\n"
        << "  <output.tsv>         Destination 14-column HWE TSV.\n"
        << "\n"
        << "Options:\n"
        << "  --min_pop_size N     Minimum pooled genotype count for a row (default: 10).\n"
        << "  --min_MAF F          Minimum minor allele frequency for a row (default: 0.01).\n"
        << "  -h, --help           Show this help.\n"
        << "\n"
        << "The output columns are VariantID, Naa, Nab, Nbb, Saa, Sab, Sbb, HetExc, CChi2,\n"
        << "EChi2, DChi2, PChi2, Zp, and p-value.\n"
        << "\n"
        << "There is no plotting command in the C++ program. PlotPopHwe.py remains the\n"
        << "plotting stage and accepts this HWE TSV unchanged.\n";
}

void print_meta_help(std::ostream& out) {
    out << "Usage:\n"
        << "  pophwe meta <counts.tsv> <output.tsv> [options]\n"
        << "\n"
        << "Run the exact two-sided HWE test in each ancestry stratum and combine\n"
        << "the signed stratum z-values with Stouffer's method:\n"
        << "  Zm = sum(z_i * sqrt(N_i)) / sqrt(sum(N_i)).\n"
        << "Heterozygote excess (observed heterozygotes above the HWE expectation)\n"
        << "is assigned a negative z sign.\n"
        << "\n"
        << "Positional arguments:\n"
        << "  <counts.tsv>         Counts TSV with a 'VariantID' column and 'aa/ab/bb' cells.\n"
        << "  <output.tsv>         Destination meta-analysis TSV.\n"
        << "\n"
        << "Options:\n"
        << "  --min_pop_size N     Minimum pooled genotype count for a row (default: 10).\n"
        << "  --min_MAF F          Minimum minor allele frequency for a row (default: 0.01).\n"
        << "  --strata_out FILE    Also write per-stratum exact p-values and z-values.\n"
        << "  -h, --help           Show this help.\n"
        << "\n"
        << "The main output columns are VariantID, Naa, Nab, Nbb, HetExc, Zm, Zm2,\n"
        << "and p-value. With --strata_out, each variant/group row has VariantID,\n"
        << "Group, Naa, Nab, Nbb, ExactP, and Z.\n";
}

int print_usage_error(std::string_view hint_command, const std::string& message) {
    std::cerr << "ERROR: " << message << '\n';
    if (hint_command.empty()) {
        std::cerr << "Try 'pophwe --help' for more information.\n";
    } else {
        std::cerr << "Try 'pophwe " << hint_command << " --help' for more information.\n";
    }
    return 2;
}

void print_runtime_error(std::string_view command, const std::string& detail) {
    std::cerr << "ERROR: ";
    if (detail.empty()) {
        std::cerr << command << " failed\n";
        return;
    }

    std::string_view message = detail;
    if (message.substr(0, 6) == "ERROR:") {
        message.remove_prefix(6);
        while (!message.empty() && (message.front() == ' ' || message.front() == '\t')) {
            message.remove_prefix(1);
        }
    }
    std::cerr << message << '\n';
}

template <typename T>
bool parse_integer(std::string_view text, T& value) {
    if (text.empty()) {
        return false;
    }
    const char* first = text.data();
    const char* last = first + text.size();
    if (*first == '+') {
        ++first;
        if (first == last) {
            return false;
        }
    }

    T parsed{};
    const auto [ptr, ec] = std::from_chars(first, last, parsed);
    if (ec != std::errc{} || ptr != last) {
        return false;
    }
    value = parsed;
    return true;
}

bool parse_double(std::string_view text, double& value) {
    if (text.empty()) {
        return false;
    }
    const char* first = text.data();
    const char* last = first + text.size();
    if (*first == '+') {
        ++first;
        if (first == last) {
            return false;
        }
    }

    double parsed{};
    const auto [ptr, ec] = std::from_chars(first, last, parsed, std::chars_format::general);
    if (ec != std::errc{} || ptr != last || !std::isfinite(parsed)) {
        return false;
    }
    value = parsed;
    return true;
}

ParseOutcome parse_counts_args(const std::vector<std::string_view>& args, CountsCommand& command,
                               std::string& error) {
    bool positional_only = false;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view token = args[i];
        if (!positional_only && token == "--") {
            positional_only = true;
            continue;
        }
        if (positional_only || token.empty() || token.front() != '-' || token == "-") {
            command.positional.emplace_back(token);
            continue;
        }
        if (token == "--help" || token == "-h") {
            return ParseOutcome::help;
        }
        if (token.substr(0, 2) != "--") {
            error = "unknown option '" + std::string(token) + "'";
            return ParseOutcome::error;
        }

        std::string_view name = token;
        std::string_view inline_value;
        bool has_inline_value = false;
        const auto equals = token.find('=');
        if (equals != std::string_view::npos) {
            name = token.substr(0, equals);
            inline_value = token.substr(equals + 1);
            has_inline_value = true;
        }

        if (name == "--use_sub_anc" || name == "--use_groups") {
            if (has_inline_value) {
                error = "option '" + std::string(name) + "' does not take a value";
                return ParseOutcome::error;
            }
            if (name == "--use_sub_anc") {
                command.options.use_sub_anc = true;
            } else {
                command.options.use_groups = true;
            }
            continue;
        }

        if (name == "--num_mix_groups") {
            std::string_view value;
            if (has_inline_value) {
                value = inline_value;
            } else {
                if (i + 1 >= args.size()) {
                    error = "option '--num_mix_groups' requires a value";
                    return ParseOutcome::error;
                }
                value = args[++i];
            }
            int parsed{};
            if (!parse_integer(value, parsed)) {
                error = "invalid integer '" + std::string(value) + "' for '--num_mix_groups'";
                return ParseOutcome::error;
            }
            command.options.num_mix_groups = parsed;
            continue;
        }

        if (name == "--merge_list") {
            std::string_view value;
            if (has_inline_value) {
                value = inline_value;
            } else {
                if (i + 1 >= args.size()) {
                    error = "option '--merge_list' requires a value";
                    return ParseOutcome::error;
                }
                value = args[++i];
                if (value.substr(0, 2) == "--") {
                    error = "option '--merge_list' requires a value";
                    return ParseOutcome::error;
                }
            }
            if (value.empty()) {
                error = "option '--merge_list' requires a non-empty value";
                return ParseOutcome::error;
            }
            command.options.merge_list = std::string(value);
            continue;
        }

        error = "unknown option '" + std::string(name) + "'";
        return ParseOutcome::error;
    }

    if (command.positional.size() != 3) {
        error = "'counts' expects 3 positional arguments "
                "(<vcf.gz> <sample_population> <output.tsv>), got " +
                std::to_string(command.positional.size());
        return ParseOutcome::error;
    }
    return ParseOutcome::ok;
}

ParseOutcome parse_hwe_args(const std::vector<std::string_view>& args, HweCommand& command,
                            std::string& error) {
    bool positional_only = false;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view token = args[i];
        if (!positional_only && token == "--") {
            positional_only = true;
            continue;
        }
        if (positional_only || token.empty() || token.front() != '-' || token == "-") {
            command.positional.emplace_back(token);
            continue;
        }
        if (token == "--help" || token == "-h") {
            return ParseOutcome::help;
        }
        if (token.substr(0, 2) != "--") {
            error = "unknown option '" + std::string(token) + "'";
            return ParseOutcome::error;
        }

        std::string_view name = token;
        std::string_view inline_value;
        bool has_inline_value = false;
        const auto equals = token.find('=');
        if (equals != std::string_view::npos) {
            name = token.substr(0, equals);
            inline_value = token.substr(equals + 1);
            has_inline_value = true;
        }

        if (name == "--min_pop_size") {
            std::string_view value;
            if (has_inline_value) {
                value = inline_value;
            } else {
                if (i + 1 >= args.size()) {
                    error = "option '--min_pop_size' requires a value";
                    return ParseOutcome::error;
                }
                value = args[++i];
            }
            std::size_t parsed{};
            if (!parse_integer(value, parsed)) {
                error = "invalid non-negative integer '" + std::string(value) +
                        "' for '--min_pop_size'";
                return ParseOutcome::error;
            }
            command.options.min_pop_size = parsed;
            continue;
        }

        if (name == "--min_MAF") {
            std::string_view value;
            if (has_inline_value) {
                value = inline_value;
            } else {
                if (i + 1 >= args.size()) {
                    error = "option '--min_MAF' requires a value";
                    return ParseOutcome::error;
                }
                value = args[++i];
            }
            double parsed{};
            if (!parse_double(value, parsed)) {
                error = "invalid number '" + std::string(value) + "' for '--min_MAF'";
                return ParseOutcome::error;
            }
            command.options.min_maf = parsed;
            continue;
        }

        error = "unknown option '" + std::string(name) + "'";
        return ParseOutcome::error;
    }

    if (command.positional.size() != 2) {
        error = "'hwe' expects 2 positional arguments (<counts.tsv> <output.tsv>), got " +
                std::to_string(command.positional.size());
        return ParseOutcome::error;
    }
    return ParseOutcome::ok;
}

ParseOutcome parse_meta_args(const std::vector<std::string_view>& args, MetaCommand& command,
                             std::string& error) {
    bool positional_only = false;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view token = args[i];
        if (!positional_only && token == "--") {
            positional_only = true;
            continue;
        }
        if (positional_only || token.empty() || token.front() != '-' || token == "-") {
            command.positional.emplace_back(token);
            continue;
        }
        if (token == "--help" || token == "-h") {
            return ParseOutcome::help;
        }
        if (token.substr(0, 2) != "--") {
            error = "unknown option '" + std::string(token) + "'";
            return ParseOutcome::error;
        }

        std::string_view name = token;
        std::string_view inline_value;
        bool has_inline_value = false;
        const auto equals = token.find('=');
        if (equals != std::string_view::npos) {
            name = token.substr(0, equals);
            inline_value = token.substr(equals + 1);
            has_inline_value = true;
        }

        if (name == "--min_pop_size") {
            std::string_view value;
            if (has_inline_value) {
                value = inline_value;
            } else {
                if (i + 1 >= args.size()) {
                    error = "option '--min_pop_size' requires a value";
                    return ParseOutcome::error;
                }
                value = args[++i];
            }
            std::size_t parsed{};
            if (!parse_integer(value, parsed)) {
                error = "invalid non-negative integer '" + std::string(value) +
                        "' for '--min_pop_size'";
                return ParseOutcome::error;
            }
            command.options.min_pop_size = parsed;
            continue;
        }

        if (name == "--min_MAF") {
            std::string_view value;
            if (has_inline_value) {
                value = inline_value;
            } else {
                if (i + 1 >= args.size()) {
                    error = "option '--min_MAF' requires a value";
                    return ParseOutcome::error;
                }
                value = args[++i];
            }
            double parsed{};
            if (!parse_double(value, parsed)) {
                error = "invalid number '" + std::string(value) + "' for '--min_MAF'";
                return ParseOutcome::error;
            }
            command.options.min_maf = parsed;
            continue;
        }

        if (name == "--strata_out") {
            std::string_view value;
            if (has_inline_value) {
                value = inline_value;
            } else {
                if (i + 1 >= args.size()) {
                    error = "option '--strata_out' requires a value";
                    return ParseOutcome::error;
                }
                value = args[++i];
                if (value.substr(0, 2) == "--") {
                    error = "option '--strata_out' requires a value";
                    return ParseOutcome::error;
                }
            }
            if (value.empty()) {
                error = "option '--strata_out' requires a non-empty value";
                return ParseOutcome::error;
            }
            command.strata_out = std::string(value);
            continue;
        }

        error = "unknown option '" + std::string(name) + "'";
        return ParseOutcome::error;
    }

    if (command.positional.size() != 2) {
        error = "'meta' expects 2 positional arguments (<counts.tsv> <output.tsv>), got " +
                std::to_string(command.positional.size());
        return ParseOutcome::error;
    }
    return ParseOutcome::ok;
}

int run_counts_command(const std::vector<std::string_view>& args) {
    CountsCommand command;
    std::string error;
    switch (parse_counts_args(args, command, error)) {
        case ParseOutcome::help:
            print_counts_help(std::cout);
            return 0;
        case ParseOutcome::error:
            return print_usage_error("counts", error);
        case ParseOutcome::ok:
            break;
    }

    const std::string& genotype_file = command.positional[0];
    const std::string& sample_population_file = command.positional[1];
    const std::string& output_file = command.positional[2];
    const bool plink_input = is_plink_path(genotype_file);

    std::cout << (plink_input ? "Reading PLINK file: " : "Reading VCF file: ")
              << genotype_file << '\n';
    std::cout << "Reading sample population table: " << sample_population_file << '\n';
    if (!command.options.merge_list.empty()) {
        std::cout << "Using merge list: " << command.options.merge_list << '\n';
    }

    pophwe::CountsRunInfo info;
    pophwe::RunResult result;
    try {
        result = pophwe::run_counts(genotype_file, sample_population_file, output_file,
                                    command.options, info);
    } catch (const std::exception& ex) {
        print_runtime_error("counts", ex.what());
        return 1;
    } catch (...) {
        print_runtime_error("counts", {});
        return 1;
    }
    if (!result.ok) {
        print_runtime_error("counts", result.error);
        return 1;
    }

    std::cout << (plink_input ? "PLINK samples: " : "VCF samples: ")
              << info.vcf_samples << '\n';
    std::cout << "Population-table samples: " << info.pop_table_samples << '\n';
    if (info.excluded_samples != 0) {
        std::cout << "Excluded samples: " << info.excluded_samples << '\n';
    }
    if (info.unassigned_vcf_samples != 0) {
        std::cout << (plink_input ? "Unassigned PLINK samples: "
                                  : "Unassigned VCF samples: ")
                  << info.unassigned_vcf_samples << '\n';
    }
    std::cout << "Total " << info.groups << " ancestry groups\n";
    for (const auto& group : info.group_sizes) {
        std::cout << "AncID_" << group.label << ": " << group.samples << " samples\n";
    }

    if (command.options.use_groups) {
        std::cout << "Variants read: " << info.variants_read << '\n';
        if (info.output_written) {
            std::cout << "Saved total " << info.variants_written
                      << " lines to output file " << output_file << '\n';
        } else {
            std::cout << "NOTE: no counts file was written.\n";
        }
    } else {
        std::cout << "NOTE: --use_groups was not specified, so no counts file was written.\n";
        std::cout << (plink_input
                          ? "      Preview mode did not read PLINK genotype records.\n"
                          : "      Preview mode did not scan VCF variant records.\n");
        std::cout << "      Re-run with --use_groups to write the counts TSV to " << output_file
                  << ".\n";
    }
    return 0;
}

int run_hwe_command(const std::vector<std::string_view>& args) {
    HweCommand command;
    std::string error;
    switch (parse_hwe_args(args, command, error)) {
        case ParseOutcome::help:
            print_hwe_help(std::cout);
            return 0;
        case ParseOutcome::error:
            return print_usage_error("hwe", error);
        case ParseOutcome::ok:
            break;
    }

    const std::string& counts_file = command.positional[0];
    const std::string& output_file = command.positional[1];

    std::cout << "Input counts file: " << counts_file << '\n';

    pophwe::HweRunInfo info;
    pophwe::RunResult result;
    try {
        result = pophwe::run_hwe(counts_file, output_file, command.options, info);
    } catch (const std::exception& ex) {
        print_runtime_error("hwe", ex.what());
        return 1;
    } catch (...) {
        print_runtime_error("hwe", {});
        return 1;
    }
    if (!result.ok) {
        print_runtime_error("hwe", result.error);
        return 1;
    }

    std::cout << "Number of ancestry groups: " << info.groups << '\n';
    std::cout << "Rows read: " << info.rows_read << '\n';
    std::cout << "Rows written: " << info.rows_written << '\n';
    std::cout << "Saved total " << info.rows_written << " lines to output file " << output_file
              << '\n';
    return 0;
}

int run_meta_command(const std::vector<std::string_view>& args) {
    MetaCommand command;
    std::string error;
    switch (parse_meta_args(args, command, error)) {
        case ParseOutcome::help:
            print_meta_help(std::cout);
            return 0;
        case ParseOutcome::error:
            return print_usage_error("meta", error);
        case ParseOutcome::ok:
            break;
    }

    const std::string& counts_file = command.positional[0];
    const std::string& output_file = command.positional[1];
    std::cout << "Input counts file: " << counts_file << '\n';

    pophwe::HweRunInfo info;
    pophwe::RunResult result;
    try {
        result = pophwe::run_meta(counts_file, output_file, command.options,
                                  command.strata_out, info);
    } catch (const std::exception& ex) {
        print_runtime_error("meta", ex.what());
        return 1;
    } catch (...) {
        print_runtime_error("meta", {});
        return 1;
    }
    if (!result.ok) {
        print_runtime_error("meta", result.error);
        return 1;
    }

    std::cout << "Number of ancestry groups: " << info.groups << '\n';
    std::cout << "Rows read: " << info.rows_read << '\n';
    std::cout << "Rows written: " << info.rows_written << '\n';
    std::cout << "Saved total " << info.rows_written << " lines to output file "
              << output_file << '\n';
    if (!command.strata_out.empty()) {
        std::cout << "Saved per-stratum exact results to " << command.strata_out << '\n';
    }
    return 0;
}

int run(const std::vector<std::string_view>& args) {
    if (args.empty()) {
        return print_usage_error("", "missing command");
    }

    const std::string_view command = args[0];
    if (command == "--help" || command == "-h") {
        if (args.size() != 1) {
            return print_usage_error("", "unexpected argument '" + std::string(args[1]) +
                                             "' for '--help'");
        }
        print_top_help(std::cout);
        return 0;
    }
    if (command == "--version" || command == "-V") {
        if (args.size() != 1) {
            return print_usage_error("", "unexpected argument '" + std::string(args[1]) +
                                             "' for '--version'");
        }
        std::cout << "pophwe " << kVersion << '\n';
        return 0;
    }
    if (command == "help") {
        if (args.size() == 1) {
            print_top_help(std::cout);
            return 0;
        }
        if (args.size() > 2) {
            return print_usage_error("", "'help' accepts at most one command name");
        }
        const std::string_view topic = args[1];
        if (topic == "counts") {
            print_counts_help(std::cout);
            return 0;
        }
        if (topic == "hwe") {
            print_hwe_help(std::cout);
            return 0;
        }
        if (topic == "meta") {
            print_meta_help(std::cout);
            return 0;
        }
        if (topic == "help" || topic == "--help" || topic == "-h") {
            print_top_help(std::cout);
            return 0;
        }
        return print_usage_error("", "unknown command '" + std::string(topic) + "'");
    }
    if (command == "counts") {
        const std::vector<std::string_view> rest(args.begin() + 1, args.end());
        return run_counts_command(rest);
    }
    if (command == "hwe") {
        const std::vector<std::string_view> rest(args.begin() + 1, args.end());
        return run_hwe_command(rest);
    }
    if (command == "meta") {
        const std::vector<std::string_view> rest(args.begin() + 1, args.end());
        return run_meta_command(rest);
    }
    if (!command.empty() && command.front() == '-') {
        return print_usage_error("", "unknown option '" + std::string(command) + "'");
    }
    return print_usage_error("", "unknown command '" + std::string(command) + "'");
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        std::vector<std::string_view> args;
        if (argc > 1) {
            args.reserve(static_cast<std::size_t>(argc - 1));
        }
        for (int i = 1; i < argc; ++i) {
            args.emplace_back(argv[i]);
        }
        return run(args);
    } catch (const std::exception& ex) {
        std::cerr << "ERROR: " << ex.what() << '\n';
        return 1;
    } catch (...) {
        std::cerr << "ERROR: unexpected failure\n";
        return 1;
    }
}
