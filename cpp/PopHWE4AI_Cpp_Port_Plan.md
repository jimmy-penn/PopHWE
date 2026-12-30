# PopHWE4AI → C++ Porting Plan

**Basis:** the paper *Robust Chi-square Test to Distinguish Population Stratification from Other Reasons of Hardy-Weinberg Disequilibrium* and the Python implementation in this folder.  
**Target:** a C++20 library and command-line program, with the working PopHWE pipeline available without a Python runtime.

## Executive summary

This is a port of the **C++-suitable part of the software**, not a transcription of the paper. The working product is a three-stage pipeline: turn a VCF plus sample-group table into per-group genotype counts, turn those counts into stratified HWE statistics, and plot the resulting table. The numerical core is small; the port's real risks are the definitions of the flags, genotype parsing, group assignment, file formatting, and the fact that several statements in the paper do not match what the shipped commands emit.

Plotting will **remain in Python**. The C++ process stops at the 14-column HWE TSV; the existing `PlotPopHwe.py` remains the rendering stage. That narrows the C++ port to the two data-heavy stages and makes the HWE TSV a tested compatibility boundary rather than a reason to rebuild a renderer.

The recommended approach is therefore **contract first, then replace one process boundary at a time**:

1. **Freeze the observable contract** with executable tests and a worked example.
2. **Build a dependency-free numeric library** and a working `pophwe hwe` command over the existing counts TSV. This is the first usable milestone and takes about one week.
3. **Replace VCF ingestion and group assignment** as a streaming C++ stage, with the group mapping indexed by VCF sample column so missing samples cannot shift every later assignment.
4. **Keep plotting in Python** and add a smoke-test boundary proving that the C++ HWE TSV is still accepted unchanged by `PlotPopHwe.py`.
5. **Harden and package** with sanitizers, differential tests, cross-platform CI, and installable builds.

The main exclusions are GrafAnc ancestry *inference* and the Python plotting implementation. The repository consumes GrafAnc's output; it does not implement GrafAnc, and the C++ port does not replace the Matplotlib-based plot stage. The paper's exact-HWE/Stouffer meta-analysis is also not part of the working PopHWE CLI; it should be a separately built comparator, because the Python file for it exits before reaching its main logic.

![Current Python data flow](port_plan_assets/01_current_pipeline.png)

## 1. What exists in the folder

The implementation is compact. Four entry points and six modules contain the whole working pipeline; the tests are a Perl manifest runner over mostly pre-generated inputs and baselines.

| Asset | Actual role | Port destination |
|---|---|---|
| `GetGenoCntsFromVcf.py` | Validates a gzipped VCF, assigns VCF samples to ancestry groups, and writes the counts TSV. It writes only when `--use_groups` is present. | `pophwe counts` |
| `ComputePopHWE.py` | Streams the counts TSV, computes the pooled and stratified statistics, filters rows, and writes the 14-column HWE TSV. | `pophwe hwe` |
| `PlotPopHwe.py` | Reads the HWE TSV and renders histograms or scatterplots as PNG. | **Retain in Python**, unchanged in v1 |
| `CalcStratifiedHweMeta.py` | Intended exact-HWE-per-stratum and Stouffer comparator. It exits immediately after a demo calculation; the remaining body is unreachable and calls an undefined `CalcHwe`. | `pophwe meta` (optional, paper-defined, not a line-by-line port) |
| `modules/VcfSamples.py`, `SampleAncestryGroups.py` | VCF header/sample validation, GrafAnc/generic table parsing, super/sub-continental grouping, optional admixture splitting, and merge/remove rules. | `pophwe_ingest` |
| `modules/GenotypeCounts.py`, `HweResultFile.py` | Header discovery and format checks for the counts and HWE tables. | `pophwe_io` |
| `modules/GraphParameters.py` | Axis/variable validation, defaults, and plot-option clamping. | **Retain in Python** with the plotting stage |
| `Tmp.py`, unused imports such as scikit-learn and curve-fitting helpers | Scratch or abandoned code. No product behavior depends on them. | Do not port |
| `medium_testing/test_pophwe.pl`, manifest, inputs, baselines | Regression runner with 34 cases. It compares exact TSV bytes and exact PNG bytes. | Replace the C++ checks with CTest plus a differential oracle; keep Python-level plot checks |

The data contracts are simple tab-separated text (spacing below is illustrative):

```text
# counts TSV
VariantID    AncID_10000    AncID_10705    ...
chr1_817341_A_G    264/204/34    67/68/17    ...

# HWE TSV (header is fixed)
VariantID Naa Nab Nbb Saa Sab Sbb HetExc CChi2 EChi2 DChi2 PChi2 Zp p-value
```

The VCF input is a `.vcf.gz` file; the working code reads only best-guess GT values and treats only 0/1 alleles as countable. The population input is either a GrafAnc table (with `AncGroupID`, `RawPe`, `RawPf`, `RawPa`, and a characteristic column layout) or a generic tab-separated table with `Sample` and `Population` columns. A merge file has `Ancestries` and `MergeTo` columns; the left side is a comma-separated list and a target of `0`/`none`/`remove` means exclusion.

## 2. The numerical contract to lock first

All calculations are accumulated in **double precision**; observed counts are integers. The single-group formulas and the per-stratum sums are reproduced below because they are the contract the C++ core must preserve.

```text
# pooled null (H0C)
N       = Naa + Nab + Nbb
p       = (2*Naa + Nab) / (2*N)
E       = (N*p^2, 2*N*p*q, N*q^2),  q = 1-p

# each valid ancestry group i under the stratified null (H0P)
n_i     = aa_i + ab_i + bb_i
p_i     = (aa_i + 0.5*ab_i) / n_i
q_i     = 1 - p_i
E_i     = (n_i*p_i^2, n_i*2*p_i*q_i, n_i*q_i^2)
v_i     = n_i * p_i^2 * q_i^2

S       = sum_i E_i
v       = sum_i v_i

CChi2   = Chi2(Naa, Nab, Nbb)
EChi2   = Chi2(Saa, Sab, Sbb)       # S is passed as the "observed" vector
DChi2   = CChi2 - EChi2
Zp      = (Naa - Saa) / sqrt(v)
PChi2   = Zp^2
p-value = erfc(|Zp| / sqrt(2))      # two-sided normal tail
HetExc  = (Nab >= Enab)             # Enab is the pooled expected count
```

`Chi2(x)` means the legacy Pearson calculation on the three values `x`, using the allele frequency implied by those three values and checking that the product of the three expected counts is positive. For `EChi2`, keeping the second call to the same helper, rather than algebraically substituting the pooled expected counts, avoids changing floating-point rounding.

![Per-variant numeric flow](port_plan_assets/03_hwe_numeric_flow.png)

| Output | Meaning | Status |
|---|---|---|
| `Naa`, `Nab`, `Nbb` | Pooled observed genotype counts over all valid groups. | Emitted integer counts |
| `Saa`, `Sab`, `Sbb` | Sum of within-group expectations under H0P. | Emitted with two decimals |
| `HetExc` | Heterozygote excess **relative to H0C**, using pooled expected heterozygotes. Equality gives `True` in the working code path. | Emitted as `True`/`False` |
| `CChi2` | Classical pooled goodness-of-fit statistic under H0C. | Emitted; no p-value is emitted for it |
| `EChi2` | `Chi2(S)`: the expected chi-square due to population stratification. | Emitted; not a p-value |
| `DChi2` | `CChi2 - EChi2`; the residual after the stratification expectation. | Can be negative |
| `PChi2` | `Zp^2`, the score statistic for testing all strata in HWE. | Emitted |
| `Zp` | Signed root of `PChi2`, positive when `Naa > Saa`. | Emitted with four decimals |
| `p-value` | Two-sided normal p-value for `Zp`. | Emitted in scientific notation |
| `χs²` from paper Eq. 7 | Direct `(N-S)` Pearson form. | Not emitted by the shipped CLI |

The legacy output is not the set of tests one might expect from the paper. `CChi2` and `EChi2` are diagnostics, not p-values; the only p-value in the table belongs to `Zp`/`PChi2`. The paper's `χs²` is the main statistic absent from the emitted path. `DChi2` *is* the paper's `χd²`, at least in name and definition.

### A worked example that exposes the important distinction

For `chr1_817341_A_G`, using the 22-group `TgpAncSnps1kCntsSp.txt` input:

```text
N  = (393, 952, 1159)          pooled p = 0.3470447
Enab = 1134.84                   -> HetExc = False (pooled heterozygote deficit)
S  = (425.35, 887.30, 1191.35)
CChi2 = 64.9969   EChi2 = 119.1409   DChi2 = -54.1440
PChi2 = 12.9586   Zp = -3.5998       p-value = 3.18e-04
```

The two directions are deliberately different. `HetExc=False` says the observed `Nab=952` is below the **pooled H0C** expectation of 1134.84. `Zp=-3.5998` says `Naa=393` is below `Saa=425.35`, so relative to the **within-stratum H0P** expectation there are fewer reference homozygotes and more heterozygotes. The port must compute both; it must not turn `sign(Zp)` into the heterozygote-excess flag. A test should pin this row's values and signs.

### Code-reading findings that change the plan

1. **The two nulls are mixed in the paper's prose but not in the code.** `HetExc` is anchored to the pooled H0C expectation, while `Zp` is anchored to the stratified H0P expectation. The two can point in opposite directions, as the example does. This is useful QC information, not a bug to “fix.”
2. **The working test is not exact HWE.** `ComputePopHWE.py` computes the stratified chi-square/score statistics. The paper's exact-test and Stouffer sections describe the comparator, not the production path.
3. **The meta-analysis script is not an oracle.** `CalcStratifiedHweMeta.py` prints a hard-coded demo and calls `exit()` before argument parsing and the main loop. The unreachable code also uses undefined names. Porting that file as if it worked would bake in guesses.
4. **The grouping path has latent edge-case bugs.** `SampleAncestryGroups` appends an ancestry assignment only when a VCF sample is found in the table, so a missing sample can misalign later assignments. The admixture-splitting branch tests `603` twice; group `602` falls through without using a raw score. The C++ model should use a VCF-column-indexed mapping and isolate the split policy so these cases can be tested and, if confirmed, fixed independently of formatting parity.
5. **The old baseline names are not a reliable mapping.** In the manifest, `TgpAncSnps1kMrg10Hwe.txt` is produced from the 22-group `TgpAncSnps1kCntsSp.txt` input, not the 10-group counts file its name suggests. The baseline values checked out against the manifest input; the file name is stale. Golden tests must record the input hash, command, and options, not infer provenance from a basename.
6. **Plotting stays Python, including its environment.** The plotting script imports scikit-learn, curve fitting, and several helpers that are unused in the working paths. Those imports are not a porting target. The C++ deliverable must preserve `PlotPopHwe.py`'s input contract; cleaning that script's unused imports can be a separate, low-risk Python change.

## 3. Scope, commands, and compatibility

### Recommended v1 scope

**In scope**

- Counts generation from `.vcf.gz` plus GrafAnc or generic sample-group tables, including merge/remove lists and the existing super/sub-continental and admixture-splitting options.
- The 14-column HWE TSV with the same formulas, row filter, column order, decimal precision, and `True`/`False` spelling.
- The existing Python plotting stage (`PlotPopHwe.py` and its option model) continues to consume the HWE TSV. Verify it with a smoke test; do not change its plotting behavior in v1.
- A CMake build that produces the C++ core and command-line program. It has no plotting component.

**Out of scope for v1**

- Ancestry inference. GrafAnc remains an external producer of the sample-group table.
- Exact-HWE and Stouffer meta-analysis as part of the default HWE path. Provide an opt-in `meta` target only after the core is validated.
- A C++ plotting renderer, Matplotlib reimplementation, or pixel-level PNG matching. Plotting remains Python and is deliberately outside the C++ implementation.
- Reading BCF, CRAM, arbitrary compressed VCFs, or multi-allelic genotype likelihood models. The v1 reader supports gzip VCF and best-guess diploid biallelic GT; unsupported calls are not coerced into 0/1 counts.

### Command mapping

The old names are replaced by subcommands. The positional arguments remain in the same order so scripts can be migrated with a simple substitution.

```bash
# old
python GetGenoCntsFromVcf.py cohort.vcf.gz groups.txt counts.tsv --use_groups
python ComputePopHWE.py counts.tsv hwe.tsv --min_pop_size 10 --min_MAF 0.01

# new C++ entry points
pophwe counts cohort.vcf.gz groups.txt counts.tsv --use_groups
pophwe hwe counts.tsv hwe.tsv --min_pop_size 10 --min_MAF 0.01

# plotting is unchanged
python PlotPopHwe.py hwe.tsv pchi.png --xvar PChi2
```

There is deliberately no `pophwe plot` implementation. Plot variable, bin-size, axis-limit, distribution, filter, and color options remain on the Python command unchanged. The C++ options keep their names and defaults for the two ported stages: `--use_sub_anc`, `--num_mix_groups`, `--use_groups`, `--merge_list`, `--min_pop_size` (default 10), and `--min_MAF` (default 0.01). The `--use_groups` behavior of producing no counts file without confirmation should be preserved; it is part of the workflow, even though it is surprising.

One deliberate behavior change is warranted: **errors must return a non-zero exit code**. The Python code calls `exit()` from validation paths, which normally returns zero, making failures indistinguishable from success in a pipeline. The C++ program should send errors to stderr and use conventional non-zero statuses. The old test runner keyed off the string `ERROR:`; the new runner should key off both the status and the diagnostic text.

## 4. Target architecture

The design keeps the file formats as the seams and puts formulas in a library with no I/O or third-party runtime dependencies. This makes the highest-risk part cheap to test. The Python plotting stage reads a stable HWE TSV, so its renderer can remain untouched while the C++ internals change.

![Target architecture: C++ core with retained Python plotting](port_plan_assets/02_target_architecture.png)

```text
pophwe/
├─ CMakeLists.txt
├─ vcpkg.json
├─ include/pophwe/
│  ├─ model.hpp          counts, expected values, HWE result row
│  ├─ stats.hpp          expected counts, Chi2, HweAccumulator, normal tail
│  ├─ counts_io.hpp      counts TSV reader/writer
│  ├─ hwe_result.hpp     typed HWE TSV reader/writer
│  ├─ vcf.hpp            gzipped VCF line reader and GT parser
│  └─ grouping.hpp       population-table parsing, grouping, merging
├─ src/                  implementations and the two C++ commands
├─ apps/pophwe.cpp       single dispatch entry point
├─ tests/                unit, integration, golden and oracle tests
└─ bench/                synthetic throughput and memory checks
```

**Dependency policy**

- `pophwe_core`: standard library only. No file parsing, no plotting, no Python, no test oracle.
- `pophwe_ingest`: zlib for gzip. It reads lines, maps sample columns to groups, and emits counts; it does not compute HWE.
- `pophwe` CLI: CLI11 for argument parsing and dispatch.
- `pophwe_io`: typed TSV readers/writers with buffered output. `fmt` is used for locale-independent numeric formatting and `True`/`False` spelling.
- **Python plotting, outside the C++ build:** the existing `PlotPopHwe.py` keeps its pandas/NumPy/Matplotlib/SciPy imports (and its unused scikit-learn import) and remains the PNG producer. Pin this environment for tests; do not add these libraries to the C++ dependency graph.
- Tests may use a pinned Python environment as an oracle. Python is **not** a runtime dependency of the C++ binary, but it remains required for the plotting stage.

The build sketch keeps the C++ targets separate from the retained Python stage:

```cmake
cmake_minimum_required(VERSION 3.24)
project(pophwe LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(ZLIB REQUIRED)
find_package(CLI11 CONFIG REQUIRED)
find_package(fmt CONFIG REQUIRED)

add_library(pophwe_core STATIC src/stats.cpp)
target_include_directories(pophwe_core PUBLIC include)

add_library(pophwe_io STATIC src/counts_io.cpp src/hwe_result.cpp)
target_link_libraries(pophwe_io PUBLIC pophwe_core PRIVATE fmt::fmt)

add_library(pophwe_ingest STATIC src/vcf.cpp src/grouping.cpp)
target_link_libraries(pophwe_ingest PUBLIC pophwe_core PRIVATE ZLIB::ZLIB)

add_executable(pophwe apps/pophwe.cpp src/cli.cpp src/commands.cpp)
target_link_libraries(pophwe PRIVATE pophwe_core pophwe_io pophwe_ingest CLI11::CLI11)
```

CLI11, fmt, and zlib can be pinned with the `vcpkg.json` manifest. The Python plotting environment is pinned separately in test documentation. The CMake snippet is the target shape, not a final file list.

### The core types and formulas

The core should expose plain data and free functions/one small accumulator. Avoid a polymorphic “simulation framework”; the algorithm is too small to justify it.

```cpp
namespace pophwe {

struct GenotypeCounts {
    std::uint64_t aa{}, ab{}, bb{};
    [[nodiscard]] std::uint64_t total() const noexcept {
        return aa + ab + bb;
    }
};

struct GenotypeValues {              // expected counts and S sums
    double aa{}, ab{}, bb{};
};

struct HweValues {
    GenotypeCounts total;
    GenotypeValues stratified_expected;
    bool het_excess{};
    double c_chi2{}, e_chi2{}, d_chi2{}, p_chi2{}, z_p{}, p_value{};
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

} // namespace pophwe
```

The additions mirror the Python arithmetic order. The equality for `HetExc` is `>=`, and there are explicit overloads for computing `Chi2` from integer counts and from floating-point `S` values. The normal tail is expressed as `erfc(|Z| / √2)`, which is algebraically `2 * normal_sf(|Z|)`.

```cpp
void HweAccumulator::add(const GenotypeCounts& g) noexcept {
    total_.aa += g.aa;
    total_.ab += g.ab;
    total_.bb += g.bb;
    if (const auto n = g.total(); n != 0) {
        const auto ni = static_cast<double>(n);
        const double p = (static_cast<double>(g.aa) + 0.5 * static_cast<double>(g.ab)) / ni;
        const double q = 1.0 - p;
        s_.aa += ni * (p * p);
        s_.ab += ((ni * 2.0) * p) * q;
        s_.bb += ni * (q * q);
        score_variance_ += (ni * (p * p)) * (q * q);
    }
}

HweValues HweAccumulator::finish() const noexcept {
    const auto pooled = expected_from(total_);
    HweValues r;
    r.total = total_;
    r.stratified_expected = s_;
    r.het_excess = static_cast<double>(total_.ab) >= pooled.ab;
    r.c_chi2 = chi2_gof(total_);
    r.e_chi2 = chi2_gof(s_);             // S is the "observed" vector here
    r.d_chi2 = r.c_chi2 - r.e_chi2;
    if (s_.aa * s_.ab * s_.bb > 0.0) {
        r.z_p = (static_cast<double>(total_.aa) - s_.aa) / std::sqrt(score_variance_);
        r.p_chi2 = r.z_p * r.z_p;
    }
    r.p_value = std::erfc(std::abs(r.z_p) * kInvSqrt2);
    return r;
}
```

`expected_from` and `chi2_gof` are small overloaded helpers in `stats.hpp`; they retain the legacy zero-expected-count behavior (returning zero) and are the first unit-test targets. If `std::erfc` proves to differ from SciPy's tail at the last printed digit, the normal-tail function is the only place to swap, not every statistic site.

### Streaming shape and ownership

The data volume that matters is VCF variants × samples. Do not materialize a variant-by-group counts matrix. The pipeline should:

1. Read the sample-group table once into a `GroupPlan`.
2. Build `sample_to_group` indexed by VCF sample column. A missing assignment is `std::nullopt`, never a shifted index.
3. For each variant, zero a reusable vector of `GenotypeCounts` sized to the number of output groups, parse only the assigned sample columns, and write one counts row.
4. Stream the counts TSV into `HweAccumulator` and write rows in input order. Memory is O(groups + longest VCF line + output buffer), not O(variants × groups).

```cpp
struct GroupPlan {
    std::vector<std::string> labels;                 // sorted; output header order
    std::vector<std::optional<std::uint32_t>> group_of_vcf_column;
    std::vector<std::uint64_t> group_sizes;
    std::uint64_t excluded_samples{};
};

std::vector<GenotypeCounts> counts(plan.labels.size());
for_each_variant(vcf, [&](const Variant& v) {
    std::fill(counts.begin(), counts.end(), GenotypeCounts{});
    for (const auto& [column, group] : assigned_vcf_columns) {
        if (const auto gt = parse_gt(v.sample(column), v.gt_subfield); gt) {
            increment(counts[group], gt->allele_pair());  // only 0/0, 0/1, 1/0, 1/1
        }
    }
    write_counts(v.variant_id, counts);
});
```

This is also the main performance improvement over the Python code: fewer per-record allocations, one streaming pass, and integer counters rather than repeated string splits. The implementation must still use a buffered gzip reader and preserve input order; no multi-threaded reordering is needed for v1.

### Grouping rules worth isolating

The rule set is subtle enough to deserve its own unit-test table rather than being spread through a parser:

| Situation | Current rule | C++ handling |
|---|---|---|
| GrafAnc vs generic table | Heuristic: many columns, third column `GD1`, last column `AncGroupID` | Prefer explicit column lookup; keep a compatibility detector for legacy files |
| Super vs sub-continental | `floor(sub_id/100)*100`, with 107/601/602/603 kept distinct | Same mapping, encoded as a policy function |
| Admixture splitting | For special IDs, use `RawPf` for 107/601 and `RawPa` for 603; bin by `floor(raw / bin_width)`, clamp to 0..99, add 1; the code repeats `603` and leaves 602 unsplit | Port the code's behavior behind a documented policy; add a decision test before changing it |
| Merge/remove | Map left-hand groups to `MergeTo`; in GrafAnc mode target `0` excludes, in generic mode `0`/`none`/`remove` exclude; each source may appear once | Validate duplicates and unknown targets; update assignments, then re-sort groups |
| Missing sample | Python may omit the assignment and lose positional alignment | A nullable, VCF-column-indexed assignment; report skipped samples |

The key implementation invariant is: **header label order and group-vector indices are built from the same sorted plan**. Counts are never looked up by parsing a header again.

### Python plotting boundary

There is no C++ plot command. The C++ process ends at the 14-column HWE TSV, and the existing `PlotPopHwe.py` remains the only renderer. This is an explicit product boundary, not a temporary gap.

- **Default schema is frozen.** `PlotPopHwe.py` reads the TSV with pandas and validates exactly 14 tab-separated columns, including `VariantID`, `HetExc`, and the six plottable numeric columns. The C++ writer must keep those names, order, types, and defaults. Any optional `χs²` or other extended statistic must be a separate, opt-in output and must not change the default TSV that the plotting script consumes.
- **Plotting behavior stays in Python.** Figure size defaults, bin membership, the `chi_adj` quirk, histogram densities, scatter colors, filters, and PNG generation are all unchanged Python concerns. They are not reimplemented or tested as C++ output.
- **The Python environment remains real.** The plotting stage needs its existing pandas/NumPy/Matplotlib/SciPy environment (and its currently unused scikit-learn import). Pin that environment for reproducibility and document it separately from the C++ build. Cleaning unused imports is optional Python maintenance, not a porting requirement.
- **One seam test is mandatory.** After `pophwe hwe` writes a representative TSV, run the existing plotting command twice—once for a histogram and once for a scatterplot—and confirm the PNGs are produced and visually sane. This catches column-name, precision, and boolean-spelling drift without introducing a C++ renderer.

If plotting behavior itself must change later, treat that as a separate Python change with its own visual review. It should not be bundled into the C++ port.

## 5. Delivery sequence

![Delivery roadmap](port_plan_assets/04_roadmap.png)

| Phase | Work | Exit gate |
|---|---|---|
| **0. Contract** (2 days) | Record the equations, field definitions, defaults, and the worked row. Pin the Python oracle environment. List intentional deviations. | A short specification that two people can test without reading the paper |
| **1. Core + `hwe`** (about 1 week) | CMake skeleton, `pophwe_core`, counts TSV reader/writer, the `hwe` command, unit tests. | Every HWE manifest case matches by value and format on valid inputs; a single dev can build and run it |
| **2. Counts + grouping** (about 1.5 weeks) | gzip VCF reader, family of group-table parsers, merge/remove, streaming output, summary/errors. | All counts cases pass; missing/overlapping samples have explicit tests; output equals Python on the legacy inputs |
| **3. Python integration + hardening** (about 1 week) | Existing `PlotPopHwe.py` smoke tests on C++ HWE output, exit codes, diagnostics, sanitizers, fuzz inputs, benchmarks, install/package, docs. | Release candidate builds on Windows and Linux; Python histogram and scatter both consume the C++ TSV; CI is green; known differences are documented |
| **4. Optional meta** (about 1 week) | Exact HWE implementation per stratum, signed z, Stouffer `Zm`, paper examples. | Only if paper-comparison reproduction is a requirement; separately named and tested |

The first week deliberately uses the counts TSV as the input, not the VCF. That gets the formula contract under test before gzip or sample matching can obscure it. Python plotting integration can happen as soon as Phase 1 freezes the HWE schema; it is a short seam test, not a rendering workstream. The v1 estimate is therefore about **four weeks**, plus one optional week for the meta-analysis comparator.

## 6. Validation strategy

### Four independent checks

1. **Analytic examples and invariants.** For one group, `EChi2` is mathematically zero, `DChi2` equals `CChi2`, and `PChi2` equals `CChi2`; use tolerances because the second `Chi2` call recomputes an allele frequency and can leave round-off in `EChi2` (for example, an exact zero is not guaranteed for every input). `PChi2` must equal `Zp²`; `p-value` must equal `erfc(|Zp|/√2)` at tested magnitudes; a group split at equal allele frequencies must leave `S` unchanged mathematically; splitting at different frequencies must move `CChi2` and `EChi2` in the direction the paper proves. Invalid and fixed-allele rows must follow the legacy zero/one behavior.
2. **Differential oracle.** Run the original Python count/HWE commands in a pinned test environment and the C++ commands on the same generated inputs. Compare TSV rows by typed values with a tight tolerance, plus exact comparison of headers, column order, boolean spelling, and fixed decimal formatting. The oracle environment is separate from the C++ build; the plotting environment remains separately required for the plotting stage.
3. **Regression and property tests.** Re-run the count and HWE manifest scenarios through a new CTest runner; keep the Python plot scenarios as a separate smoke suite. Add property tests for random counts, group merges, and parser edge cases. Use fuzzing for VCF/TSV line parsing and sanitizer builds for the streaming code.
4. **Python plotting seam.** Feed a C++-produced HWE TSV to the existing `PlotPopHwe.py` for one histogram and one scatter case. Require both PNGs to be created and visually reviewable. This is the gate that the retained Python stage still fits the C++ output.

The current runner's exact PNG comparison should not become a C++ acceptance gate, and its basenames are misleading as noted above. Regenerate or re-label TSV goldens from a recorded input hash and options. Keep plotting regression checks at the Python level, where the same Matplotlib environment is in use.

### Test-anchor code

```cpp
TEST_CASE("one group reduces to the pooled test") {
    HweAccumulator acc;
    acc.add({393, 952, 1159});
    const auto r = acc.finish();

    CHECK(r.e_chi2 == Approx(0.0).margin(1e-12));
    CHECK(r.d_chi2 == Approx(r.c_chi2).margin(1e-12));
    CHECK(r.p_chi2 == Approx(r.c_chi2).margin(1e-9));
}

TEST_CASE("H0C and H0P directions remain distinct") {
    HweAccumulator acc;
    // add the 22 group cells of chr1_817341_A_G from the counts fixture
    const auto r = acc.finish();

    REQUIRE_FALSE(r.het_excess);             // pooled heterozygote deficit
    CHECK(r.z_p < 0.0);                      // Naa < Saa under H0P
    CHECK(r.c_chi2 == Approx(64.9969).margin(1e-4));
    CHECK(r.e_chi2 == Approx(119.1409).margin(1e-4));
    CHECK(r.p_chi2 == Approx(12.9586).margin(1e-4));
}
```

The numeric policy is part of the test contract: use `double`, do not enable fast-math, keep the same summation order, round only at output, and compare floats by tolerance before formatting. MSVC's `/fp:precise` and GCC/Clang `-ffp-contract=off` (or the project's chosen equivalent) should be documented so a compiler cannot silently change a last digit. Output formatting must be locale-independent: `True`/`False`, two decimals for `S`, four decimals for scores, and scientific notation with two decimals for `p-value`.

### Differential test shape

```text
run_python(args, input_hashes) -> expected TSV
run_cpp(args, input_hashes)    -> actual TSV
compare:
  header == exact
  integer columns == exact
  boolean column == exact "True"/"False"
  floating columns == abs/rel tolerance

plot seam:
  C++ HWE TSV -> existing python PlotPopHwe.py -> PNG exists and looks correct
```

Keep a small number of exact-format goldens to catch accidental changes in decimal places or boolean spelling. The broad differential suite should compare values, not depend on a particular float-to-decimal remainder.

## 7. Risks and decisions to settle before Phase 2

| Risk or decision | Impact if ignored | Recommended handling |
|---|---|---|
| H0C vs H0P semantics | Correct data can be mislabeled HetExc/HetDef; downstream QC changes | Lock definitions and the worked example in tests; document that `sign(Zp)` is not `HetExc` |
| Legacy baseline provenance | A port can look wrong or right for the wrong reason | Record input hash + command + options; regenerate goldens; fix misleading names |
| Floating-point formatting | Exact TSV diffs fail on last printed digits | Same arithmetic order; tolerance-first tests; a single swappable normal-tail implementation |
| Meta-analysis scope | A translation of the dead script would be treated as validated behavior | Leave `meta` out of v1; implement from the paper only if needed, as an opt-in target |
| Grouping anomalies | If the 602 split or missing-sample behavior is “fixed” while counting, counts and all downstream statistics change | Separate parity policy from corrections; test edge cases; confirm the intended 602 rule before flipping it |
| Invalid or unsupported genotype calls | Silent omission can hide systematic data-quality problems | Skip per-call invalid/missing GT but count and report them; fail on structural corruption |
| HWE schema drift | An added/renamed column or changed precision can break the retained Python plot stage | Freeze the default 14-column contract; smoke-test `PlotPopHwe.py`; keep extended statistics opt-in and separate |
| Python plot environment drift | Matplotlib/pandas upgrades can change visuals outside the C++ port's control | Pin the plotting environment for regression tests and document it; do not add it to the C++ dependency graph |

The plotting decision is settled: **Python remains the sole renderer**, and the C++ port will not grow a plot subcommand. The remaining choices are **(a)** defer meta-analysis to an optional target; **(b)** preserve the legacy 602 admixture-split rule in v1 and flag it for correction; **(c)** add the paper's χs² only as an opt-in/extended output, never as a silent change to the 14-column table; and **(d)** target Windows and Linux first, with macOS as best-effort. These choices keep the port honest and make each deviation reviewable.

## 8. Definition of done

- `pophwe hwe` reproduces the numeric and formatting contract for all existing HWE cases, including the worked row and one-group invariants.
- `pophwe counts` handles GrafAnc and generic group tables, sub/super groups, the existing admixture-splitting options, merge/remove lists, and sample mismatches without index shifting.
- The existing `PlotPopHwe.py` runs unchanged on the default C++ HWE TSV for at least one histogram and one scatterplot, with the PNGs produced and visually checked.
- Inputs and outputs remain usable by existing downstream files and scripts. Exit codes distinguish success from failure, and diagnostics identify the offending file, row, column, or merge entry.
- Unit, differential, integration, sanitizer, and benchmark results are checked in. Python is required for plotting and for the optional differential oracle, but not by the C++ binary.
- Build and usage documentation list C++ dependencies, the separate Python plotting environment, known intentional differences, and the unresolved grouping policy. Third-party licenses are reviewed before release.

The first action is not “write C++.” It is to freeze Phase 0 and build the Phase 1 `hwe` command plus its tests. That produces a small, reviewable C++ deliverable within the first week and gives the rest of the port a stable reference point.
