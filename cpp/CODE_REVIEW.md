# Independent Code Review: C++ PopHWE Port

> **Resolution status:** This file preserves the initial review snapshot. A focused re-review after the fixes is recorded in the "Resolution status — 2026-12-29" section at the end. H-1, H-2, M-2, L-2, L-3, L-4, L-7, L-9, N-1, and the follow-up N-4/N-5 items are resolved; other material items are either documented decisions or remain low-severity items.

**Reviewed:** 2026-12-29  
**Scope:** Read the approved port plan, `README.md`, all new headers/sources/app/tests/CMake,
and the original Python implementations. No existing source, header, CMake, README, test,
Python file, or baseline was modified. Only this review and temporary verification files
(removed) were written.

**Method:** Code reading plus targeted tests:

- Differential runs of the legacy Python counts/HWE scripts (Python 3.14.6 with
  pandas/NumPy/SciPy/Matplotlib/scikit-learn; SciPy 1.18.0; cross-checked against
  Python 3.9.13 / SciPy 1.9.1) against the C++ executable and rebuilt library.
- A separate Release rebuild with GCC 15.2 and
  `-Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Wshadow`.
- `ctest` in the review build and `tests/verify_cli.py` with the optional plotting seam.
- Synthetic edge inputs (small VCF, duplicate VCF sample names, uncompressed "gzip",
  malformed GrafAnc rows, empty population label, empty counts file, extreme counts).

## Overall assessment

The port follows the functional scope of the plan: C++ counts and HWE, the frozen
14-column TSV, retained Python plotting, no C++ plot or meta command, and the documented
intentional changes (non-zero error exits, VCF-column-indexed sample assignment,
`--num_mix_groups` validation, preserved 602 split quirk, no-write unless `--use_groups`).
The core numeric contract is implemented correctly: H0C vs H0P semantics, `HetExc` (`>=`),
degenerate expected counts, filters, accumulation order, `EChi2` computed by feeding `S`
through the same `CalcHwe` helper, and the 14-column formatting all match the legacy
implementation on the tested data. The documented missing-sample fix is real and correct.
All four CTest tests pass on Windows, and the plotting seam produces valid histogram and
scatter PNGs.

No Critical defect (memory corruption, UB, silent truncation on normal data) was found.
Two High-severity workflow/test-portability findings and several Medium/Low findings are
below. The main practical issue is that the legacy "preview" workflow now scans the entire
VCF, and the main Linux portability issue is a test that compares raw CRLF baseline bytes.

| Severity | Count | Findings |
|---|---:|---|
| Critical | 0 | - |
| High | 2 | H-1 preview full scan; H-2 CRLF-dependent CTest |
| Medium | 3 | M-1 p-value tail; M-2 malformed GrafAnc rows; M-3 VCF validity gates |
| Low | 9 | L-1..L-9 |
| Nit | 2 | N-1, N-2 |

---

## Findings

### H-1 (High, workflow performance): `--use_groups` preview decompresses and validates the entire VCF

**Files:** `src/ingest.cpp:929-959` (record loop; `if (!writing) continue` at 957-959),
`src/ingest.cpp:947-954`; legacy `modules/VcfSamples.py:61-62`; `README.md:90-93`.

**Evidence:** `run_counts` always reads every VCF record and checks its column count,
regardless of `options.use_groups`; only counting/GT parsing is skipped when not writing.
The legacy `VcfSamples.ReadSamplesFromVcf()` breaks after the 10th variant (`if
num_variants >= self.min_snps: break`), and the legacy no-`--use_groups` path never calls
`ComputePopGenoCntsFromVcf`. Therefore the legacy preview only read the header and the
first 10 variants, while the C++ preview reads/decompresses the whole VCF. The README does
say the command "still reads and validates the inputs", but it does not disclose that the
preview now performs a full pass over the data, nor is this in the "Known limitations and
intentional differences" list.

**Impact:** For the primary large-cohort use case (millions of variants, multi-GB gzipped
VCF), checking the ancestry grouping before committing to `--use_groups` now costs roughly
the same as generating counts. A preview that took seconds in the legacy workflow can take
hours. A malformed record after variant 10 also fails the preview, whereas the legacy
preview would never have read it.

**Recommendation:** When `!options.use_groups`, stop after reading/validating the VCF
header and sample table (optionally validate the legacy first-10-variant window), then
print the plan summary. Alternatively add an explicit preview-depth option or document the
full-scan cost prominently. Add a test asserting that preview does not consume records
after the validation window when feasible.

---

### H-2 (High, test portability): the GrafAnc counts CTest compares raw bytes against a CRLF baseline

**Files:** `tests/test_ingest.cpp:205-217` (`read_file_bytes`), `tests/test_ingest.cpp:349-408`
(`test_grafanc_merge5_byte_exact`, raw compare at 402-407); baseline
`medium_testing/output/TgpAncSnps1kMrg10Cnts.txt`; `CMakeLists.txt:58-63`.

**Evidence:** The committed baseline has 1001 CRLF line endings and 0 bare LF line endings.
On Windows/MinGW, `std::ofstream` in text mode turns `'\n'` into CRLF, so the byte
comparison passes. On Linux/macOS the same code writes LF, while the baseline is still
CRLF, so the raw comparison fails. The generic-merge test in the same file uses
`read_lines()`, which strips `'\r'`, and `tests/test_io.cpp` / `tests/verify_cli.py` also
normalize line endings; only this GrafAnc test compares raw bytes. There is no
`.gitattributes` in the workspace, so Git line-ending normalization cannot be relied on
either (checkout settings could mask or change the result).

**Impact:** `ctest` on Linux/macOS fails the `ingest` test for a line-ending difference
while the product output is correct. This conflicts with the plan's "Windows and Linux
first" target and with the README's test instructions.

**Recommendation:** Compare CRLF-normalized lines for this baseline (keep exact per-line
field assertions, which the test already partly has, or add a dedicated LF-normalized
expected file). Add Linux and Windows CI jobs. Do not rely on checkout attributes for a
test oracle.

---

### M-1 (Medium, numeric parity): `p-value` differs from legacy SciPy in the subnormal tail

**Files:** `src/core.cpp:52-54`, `src/core.cpp:100-101`; legacy `ComputePopHWE.py:141`.

**Evidence:** Minimal one-group counts row:

```text
VariantID   AncID_G1
v           0/3856/1928
Zp = -38.0263   (N = 5784, all other columns identical)
```

- C++ p-value: `2.12e-316`
- Legacy Python (SciPy 1.18.0 and 1.9.1): `0.00e+00`

C++ uses `std::erfc(|z| / sqrt(2))`; the legacy code uses
`2 * scipy.stats.norm.sf(|z|)`. The two agree over the normal range tested. For
`37.68 < |Z| < ~38.50`, SciPy's `sf` underflows to zero while `erfc` still returns a
subnormal value. For `|Z| > ~38.6` both report `0.00e+00`. In a 12,000-row random test at
realistic cohort scales (up to 1e6 counts per group, 8 groups), 18 rows differed only in
this column. The current tests do not cover this range.

**Impact:** The 14-column output is not byte-identical to the legacy output for extreme
but reproducible Z values. Both values are statistically zero, so scientific
interpretation is unchanged, but exact-diff comparisons and downstream formatting checks
can disagree. The plan explicitly called out `erfc` vs SciPy and said to swap the tail if
it differed at the printed digit; that check was not done for this tail.

**Recommendation:** Decide and document the policy. If legacy parity is required, mirror
or approximate SciPy's underflow behavior for `2 * ndtr(-|z|)` (or use a threshold derived
from the pinned SciPy version), and add a differential test across a wide Z range.
Otherwise state in the README that subnormal p-values are emitted instead of legacy zero
and keep the tolerance-based differential test out of the exact formatting check.

---

### M-2 (Medium, data integrity): malformed GrafAnc numeric cells silently drop samples

**Files:** `src/ingest.cpp:340-399` (`compute_grafanc_key` returns `nullopt` on parse
failure; specifically 345-347 for `AncGroupID`, 371-375 for `RawPf`, 381-385 for `RawPa`),
`src/ingest.cpp:492-503` (stores `nullopt`), `563-580` (counts unassigned), `833-852`;
legacy `modules/SampleAncestryGroups.py:246-247`, `261-262`.

**Evidence:** With a 12-sample GrafAnc-style table where S1 has `AncGroupID=abc`:

- C++ exits 0, prints `Unassigned VCF samples: 1`, and writes counts containing 11 samples.
- Legacy Python raises `ValueError: invalid literal for int() with base 10: 'abc'` and exits 1.

Likewise, with `--num_mix_groups 5` and S2 having `AncGroupID=107` and `RawPf=notafloat`,
C++ exits 0 and silently drops S2; legacy raises `ValueError: could not convert string to
float: 'notafloat'`. The CLI reports only an aggregate unassigned count, not which VCF
sample, row, or column failed.

**Impact:** A corrupt or partially shifted group table produces biased counts with a
success exit status. The plan's risk table says structural corruption should fail rather
than be silently skipped ("fail on structural corruption"). This is distinct from the
legitimate missing-sample case (sample simply absent from the table).

**Recommendation:** Validate required numeric fields (always `AncGroupID`; `RawPf`/`RawPa`
when splitting is active) and return an error naming the file, row, sample, and column.
If skipping invalid samples is intentional, list the skipped sample IDs and document the
policy and its effect on counts. Add tests for malformed numeric cells and for the
required-column combinations.

---

### M-3 (Medium, compatibility/validation): legacy VCF validity gates were not ported

**Files:** `src/ingest.cpp:515-561` (header accepts any `#CHROM` line with at least 9
columns and any number of samples), `src/ingest.cpp:927-954` (record check is
`fields.size() < minimum_fields`, not exact header width), `src/ingest.cpp:798-1010`
(no minimum checks); legacy `modules/VcfSamples.py:14-15`, `51-75`.

**Evidence:** A 3-sample, 3-variant gzipped VCF:

- C++ `pophwe counts ... --use_groups` exits 0 and writes counts.
- Legacy `GetGenoCntsFromVcf.py` prints `ERROR: only 3 variants are found...` and
  `ERROR: only 3 samples found in VCF file, not enough for HWE test.`, writes no output,
  and (due to the legacy `exit()` bug) exits 0.

The C++ reader also accepts a VCF header with zero samples and accepts records with more
columns than the header (legacy's `VcfSamples` rejects any column-count mismatch among the
first 10 records). The README's "Known limitations and intentional differences" does not
mention any relaxation of these gates.

**Impact:** VCFs that the legacy pipeline rejects as inadequate for HWE can now produce
counts with exit 0. This is a silent validity/contract change, not merely an exit-code
normalization; it may let statistically meaningless inputs flow downstream.

**Recommendation:** Port the legacy minimums (at least 10 samples and 10 variants) and the
exact record-width validation for the initial records, returning exit 1 with a clear
diagnostic. If small-input support is intentionally needed for tests, expose it as a
library-level entry point or an explicit option, and document the relaxation in the
README. Add tests for each rejection path.

---

### L-1 (Low, numeric parity at extreme magnitudes): Python `**2` vs C++ multiplication changes the last printed decimal for huge counts

**Files:** `src/core.cpp:17-30`, `src/core.cpp:97`; legacy `ComputePopHWE.py:20-27`,
`138-139`.

**Evidence:** Minimal one-group row `0/2000000001818/1000000000909`:

- C++ `PChi2`: `750000000681.7499`
- Legacy Python `PChi2`: `750000000681.7498`

The C++ code computes `p2 = p * p`, `q2 = q * q`, `diff * diff`, and `z_p * z_p`;
CPython's `x ** 2` uses the platform `pow` implementation and can differ by one ulp.
In a 4,000-row random test with group counts up to 1e12, five rows had last-decimal
differences in `CChi2`/`DChi2`/`PChi2`; at realistic scales (up to 1e6) no such difference
appeared.

**Impact:** Exact legacy text parity is not universal for arbitrary huge counts. The
differences are at the last printed digit (about one double ulp) and only for counts around
1e11-1e12, which are unrealistic for actual variant genotype counts.

**Recommendation:** Decide whether matching CPython `pow` semantics is required. If yes,
use `std::pow(x, 2.0)` at the corresponding squaring sites; if not, document the
last-decimal tolerance and add a magnitude-bounded differential test so this cannot grow
into a larger unobserved drift.

---

### L-2 (Low, ambiguous input): duplicate VCF sample names are silently unassigned

**Files:** `src/ingest.cpp:833-852` (name frequency map; duplicate or empty names get no
assignment); legacy `modules/SampleAncestryGroups.py:117-134`.

**Evidence:** VCF header containing `S1` twice, with the population table mapping `S1` to
`PopA`: C++ reports `Unassigned VCF samples: 2` and writes the row `0/11/0`; legacy counts
both `S1` columns and writes `1/11/1` under the same group. The behavior is not documented
in the README.

**Impact:** Ambiguous VCF columns are dropped from counts with a success exit status.
VCF requires unique sample names, so this represents malformed input rather than a valid
alternative interpretation.

**Recommendation:** Reject duplicate or empty VCF sample names with an error naming the
name(s); or, if the drop policy is intentional, document it and list the affected names
rather than only an aggregate count.

---

### L-3 (Low, input validation): plain-text files named `.vcf.gz` are accepted despite the documented gzip requirement

**Files:** `src/ingest.cpp:259-266` (`gzopen`/`gzread`); `README.md:141-142` ("must be a
gzip-compressed VCF").

**Evidence:** A plain-text VCF saved with a `.vcf.gz` suffix is read successfully by C++
(exit 0, counts written). zlib's `gzopen`/`gzread` transparently reads uncompressed files
in `"rb"` mode. Legacy Python's `gzip.open` raises `BadGzipFile` and exits 1. The README
states only gzip-compressed `.vcf.gz` is supported.

**Impact:** Invalid/incorrectly compressed input is silently accepted instead of rejected,
contrary to the documented contract.

**Recommendation:** After `gzopen`, call `gzdirect()` and reject transparent (uncompressed)
input with a clear error, or update the README to state that uncompressed input is
tolerated. Add a negative test.

---

### L-4 (Low, grouping edge): an empty generic `Population` label in a non-final column is unassigned in C++ but becomes an empty-string group in legacy

**Files:** `src/ingest.cpp:496-499` (only non-empty population labels become keys);
legacy `modules/SampleAncestryGroups.py:127-130` (stores the raw population string,
including `""`).

**Evidence:** Three-column table `Sample<TAB>Population<TAB>Extra` with one row
`S12<TAB><TAB>x`: C++ reports S12 unassigned and creates only `AncID_PopA`; legacy creates
two groups and a header `VariantID<TAB>AncID_<TAB>AncID_PopA`. (For a two-column table the
trailing empty cell is stripped by both implementations and both report a field-count
error, so this difference is specific to an empty middle/non-final population cell.)

**Impact:** Rare, but the README says "any label spelling is allowed" apart from `0`;
empty labels are not addressed.

**Recommendation:** Choose a policy. If empty labels are invalid, document that and
report a row-level error rather than treating the sample as unassigned. If valid, preserve
the legacy empty-string group.

---

### L-5 (Low, compatibility): an empty counts file is an error in C++ but produced a header-only result in legacy

**Files:** `src/io.cpp:249-255`; legacy `ComputePopHWE.py:48-60`,
`modules/GenotypeCounts.py:45-48`.

**Evidence:** Running both implementations on a zero-byte counts file: C++ exits 1 with
`counts file '...' is empty; expected a header line`; legacy prints summary with 0 groups,
writes a header-only HWE TSV, and exits 0. This stricter behavior is arguably an
improvement, but it is not listed in the README's intentional-differences section.

**Impact:** Minor compatibility difference for malformed/empty inputs.

**Recommendation:** Add it to the documented intentional differences and cover it with a
test.

---

### L-6 (Low, hardening): input line length is unbounded

**Files:** `src/ingest.cpp:268-314` (gzip line reader accumulates into `line`), `141-149`
and `413-418` (population/merge line readers), `src/io.cpp:291` (counts rows).

**Evidence:** No maximum line size is enforced anywhere; a crafted or corrupt gzip/TSV
with a single multi-GB line can grow `line` until memory is exhausted. (The legacy Python
iteration has the same unbounded-line behavior, but the plan's hardening/fuzz phase calls
for handling hostile inputs.)

**Impact:** Denial-of-service/memory exhaustion on malformed large inputs; no test covers
pathological line sizes.

**Recommendation:** Enforce a reasonable line-length limit (possibly configurable),
returning a diagnostic identifying the file and line, or parse long records in bounded
chunks. Add a large-line negative test under the hardening suite.

---

### L-7 (Low, portability): floating-point semantics and compiler requirements are not pinned or documented

**Files:** `CMakeLists.txt:31-39` (warning flags only; no FP flags; warning flags only on
the three library targets, not the executable or tests); plan section 6 requires
`-ffp-contract=off` / `/fp:precise` documentation; `src/core.cpp` arithmetic; README
"Build" section.

**Evidence:** With GCC 15.2, `-Q --help=optimizers -std=c++20 -O3` reports the default
`-ffp-contract=fast`; the CMake build does not override it. A separate `-march=native`
(FMA-enabled) build produced identical output on the tested fixtures, so no drift was
observed here, but Clang (default `-ffp-contract=on`) and different libm implementations
can change last bits of `erfc` and of FMA-able expressions. The exact-byte baseline tests
are therefore tied to the build environment. Separately, floating-point
`std::to_chars`/`std::from_chars` require a sufficiently new standard library (for
example GCC/libstdc++ 11+, recent MSVC, recent libc++); the README says only "a C++20
compiler", which is not sufficient for some C++20-capable toolchains.

**Impact:** Potential last-digit differences and configure/compile failures on supported-
looking toolchains; the plan explicitly wanted this controlled.

**Recommendation:** Add `-ffp-contract=off` for GCC/Clang and document MSVC `/fp:precise`
(or set it) in both CMake and README; state minimum compiler/library versions for floating-
point `to_chars`/`from_chars`. Apply warning flags to the executable and tests as well.
Prefer tolerance-based cross-platform differential tests over exact bytes for anything
compiler-sensitive.

---

### L-8 (Low, test/hardening): coverage and plan hardening deliverables are incomplete

**Files:** `tests/test_ingest.cpp`, `tests/test_io.cpp`, `tests/verify_cli.py`,
`CMakeLists.txt`; plan sections 5 (Phase 3), 6, and 8.

**Evidence:** The suite has four CTest tests (`core`, `io_hwe`, `ingest`,
`cli_verification`) and passes. It does not cover, among other things:

- `--use_sub_anc` enabled (the legacy manifest has a 25-group case; it was only verified
  manually here and matched legacy exactly).
- Removal merges (`MergeList04`, `MergeList05`); the legacy manifest includes them and
  they matched manually, but CTest does not exercise them.
- CLI error exit codes and usage errors (unknown option, missing value, `--`, `--flag=value`).
- `--min_pop_size` through the CLI, invalid VCF suffix, invalid population suffix,
  malformed/duplicate VCF sample names, non-gzip input, malformed GrafAnc values.
- The p-value tail and huge-count arithmetic cases found here.
- The plan's sanitizer/fuzz/benchmark/CI deliverables, and an automated random differential
  oracle; the Python plotting/oracle environment is not pinned (README lists package names,
  and the original counts modules require Python 3.12+ due to f-string syntax such as
  `modules/SampleAncestryGroups.py:159`, which the README does not state).

**Impact:** Regressions in these paths are not caught. The two numeric drifts in this
review escaped the suite, and Linux CI would not be validated by the current CTest alone.

**Recommendation:** Add the missing grouping/CLI/error-path tests, a tolerance-based random
differential test spanning magnitudes and group counts, sanitizer/fuzz/benchmark targets,
and Windows/Linux CI. Pin and document the Python interpreter/package versions for the
plotting seam and legacy oracle.

---

### L-9 (Low, documentation/test accuracy): README says the PNGs "look correct", but the verifier only checks signature and size

**Files:** `README.md:302-313`; `tests/verify_cli.py:267-270`.

**Evidence:** The plotting check runs `PlotPopHwe.py` for a histogram and a scatter and then
only asserts `len(data) >= 1024` and the PNG magic bytes. It does not decode the image or
verify any content. The README says "Both PNG files must be created and look correct."

**Impact:** A plotting-content regression that still emits a plausible-size PNG would not
be caught; the README overstates the automated gate.

**Recommendation:** Reword to "created and decodable as PNG" or add an image-decode/
dimension sanity check; keep visual review as a manual acceptance step.

---

### N-1 (Nit): CMake test guards and warning scope

**Files:** `CMakeLists.txt:44-74`.

`add_executable`/`add_test` blocks are wrapped in `if(EXISTS ...)` (and even
`AND EXISTS src/core.cpp`). If a test source is renamed or missing, the suite silently
loses coverage instead of failing configuration. Warning flags are applied only to the
three library targets, not the CLI or tests. Recommendation: configure tests
unconditionally (or fail on missing expected files) and apply the warning options to all
project targets.

### N-2 (Nit, Windows path handling)

**Files:** `src/ingest.cpp:259-266` (`gzopen(path.c_str(), ...)`), `src/io.cpp:238,273`
(narrow `std::string` to `std::ifstream`/`std::ofstream`).

On Windows the narrow path APIs depend on the active ANSI code page; non-ASCII input/output
paths that Python handled via Unicode may fail. Recommendation: use wide/`std::filesystem`
APIs where Unicode paths are required, or document an ASCII-path limitation.

---

## Checks that passed

### Build and test execution

- Strict rebuild (GCC 15.2, Release, `-Wall -Wextra -Wpedantic -Wconversion
  -Wsign-conversion -Wshadow` applied to all targets via `CMAKE_CXX_FLAGS`): **no warnings**;
  build succeeded.
- `ctest --test-dir build-review --output-on-failure`: **4/4 passed** (`core`, `io_hwe`,
  `ingest`, `cli_verification`).
- `tests/verify_cli.py --plot-python <Python 3.14.6>`: all checks passed, including the
  GrafAnc merge-5 counts baseline, generic merge counts baseline, preview no-write,
  missing-sample/non-first-GT synthetic case, 22-group HWE baseline, MAF 0.05 filter, and
  the retained `PlotPopHwe.py` histogram + scatter seam. A generated histogram was visually
  inspected and looked sane.
- CLI exit codes observed: `--version` → 0 and `pophwe 0.1.0`; missing command → 2;
  unknown option → 2; missing input file → 1. Usage errors go to stderr with `ERROR:`.

### Numeric parity (legacy Python vs C++)

- 4,000-row random 4-group counts (magnitudes 1 to 1e12): 3,998 of 4,005 written rows
  identical; the 7 differences were explained by M-1 (2 rows) and L-1 (5 rows).
- 12,000-row random 8-group counts (magnitudes up to 1e6): 11,982 rows identical; the 18
  differences were all the p-value tail in M-1, with every other column matching.
- Malformed group-cell fixture (12 rows: bad digits, wrong part counts, empty parts,
  negative/plus, inner spaces, slashes only, zero group, leading zeros, trimmed cells,
  empty cell): C++ output **identical** to legacy Python, confirming the "malformed cell
  contributes zero" rule and trimming.
- Filter boundaries (`N = min_pop_size`, MAF equal to/strictly above `min_MAF`), `HetExc`
  equality (`>=`), degenerate all-homozygote/all-zero cases, one-group invariants
  (`EChi2≈0`, `DChi2≈CChi2`, `PChi2≈CChi2`), and the worked 22-group row
  (`CChi2 64.9969`, `EChi2 119.1409`, `DChi2 -54.1440`, `PChi2 12.9586`, `Zp -3.5998`,
  `p 3.18e-04`, `HetExc False`) all match the legacy values and tests. `EChi2` is computed
  from the `S` vector through `hwe_calculation` rather than by algebraic substitution.
- `normal_two_sided_p` matches legacy across the normal Z range tested; see M-1 for the
  subnormal tail.

### Counts generation and grouping

- Legacy baselines reproduced (line-content comparison; the H-2 CRLF issue is only in the
  raw-byte test): `TgpAncSnps1kCnts.txt` (9 groups), `TgpAncSnps1kMrg10Cnts.txt`
  (MergeList01, mix 5, 10 groups), `TgpAncSnps1kCntsSp.txt` (generic MergeList03, 22
  groups), `TgpAncSnps1kCntsRm.txt` (MergeList05 removals, 5 groups), and
  `TgpAncSnps1kCntsSpRm.txt` (MergeList04 removals, 12 groups) all match.
- Fresh differential runs against Python 3.14.6 also matched exactly for `--use_sub_anc`
  (25 groups), `--num_mix_groups 5` without merge (16 groups), and
  `--use_sub_anc --num_mix_groups 5` (32 groups). The 602 quirk is preserved (`60201` when
  splitting; 107/601 use RawPf, 603 uses RawPa).
- Missing VCF samples are indexed by VCF column and skipped without shifting later
  samples (verified with the synthetic S1/S3/S5 fixture); the legacy positional bug is
  genuinely fixed and is documented as intentional.
- Non-first `GT` subfield and exact diploid `0/1` parsing work; unsupported/missing calls
  are skipped without coercion. Duplicate population-table IDs, duplicate merge sources,
  unknown merge targets, and out-of-range `--num_mix_groups` are rejected as documented.
- `--use_groups` absent produces no counts file (existing file untouched, verified by
  test and code path); with `--use_groups` the final "Saved total ..." line is printed.

### HWE files, formatting, and compatibility

- 22-group legacy HWE baseline reproduced (947 lines including header); 10-group counts
  with `--min_MAF 0.05` matched the 794-row baseline.
- 14-column header/order, `True`/`False`, 2/4/2-decimal formatting, scientific p-value,
  and locale-independent `std::to_chars` output verified by `test_io` and direct
  comparisons. Counts/HWE outputs use text-mode newlines matching Python on the same
  platform.
- `PlotPopHwe.py` (unchanged) consumes the C++ HWE TSV for both histogram and scatter;
  PNGs produced. Scope is respected: no C++ plot command and no meta/exact-HWE command.

### Resource/streaming design

- Counts are streamed per variant with O(groups + longest line + samples) memory; HWE is
  streamed per row. No variant×group matrix is materialized. No iterator-invalidation or
  string-view lifetime bug found; fields/sample views are consumed before their backing
  line is reused.

## Intentional differences that are correctly handled

- **Missing VCF sample handling:** VCF-column-indexed `std::optional` assignment; no
  positional shift. Clearly documented and tested.
- **Legacy 602 grouping quirk:** Retained exactly (602 gets offset 1 and no raw-score
  split; 107/601/603 behavior preserved). README documents it.
- **`--num_mix_groups` range validation (1..100):** Documented intentional difference from
  the legacy silent fallback.
- **Non-zero error statuses:** Runtime/data errors return 1 and usage errors return 2 with
  stderr diagnostics, as planned; this fixes the legacy `exit()`-returns-zero behavior.
- **Duplicate population-table IDs, duplicate merge sources, unknown merge targets:**
  rejected with diagnostics (stricter than legacy); README states these rules.
- **Malformed/overflow group cells in the HWE input:** malformed cells contribute zero,
  out-of-range 64-bit counts are errors; documented and verified against legacy.
- **GT parsing by FORMAT subfield and exact diploid 0/1 calls:** a deliberate improvement
  over legacy blind character indexing; README describes the supported calls.
- **`--use_groups` preview no-write behavior:** preserved (except the performance issue
  H-1).
- **Frozen 14-column schema and Python-only plotting:** followed; no C++ plot/meta.
- **Dependency simplification:** the implementation uses a manual CLI parser and
  `std::to_chars` instead of the plan sketch's CLI11/fmt; README explicitly documents "no
  other third-party C++ dependencies", so this is a documented, reasonable deviation from
  the sketch.

## Review limitations

- No Linux/macOS build was actually executed; the H-2 conclusion is from the committed
  file bytes and standard text-mode `ofstream` behavior on those platforms.
- No sanitizer/fuzz/benchmark runs; no long-duration large-VCF benchmark was performed
  (H-1 is established from the unconditional record loop).
- A Visual Studio/MSVC build was not run; only GCC/MinGW was available.
- The scatter PNG was generated but not visually inspected (the histogram was).

## Summary for the lead

The numeric core, grouping behavior, filters, formatting, plotting seam, scope, and
missing-sample fix are solid and match legacy on all normal cases tested. Address H-1
(preview full scan) and H-2 (CRLF-dependent test) before relying on large-cohort previews
or Linux CI. M-1 through M-3 should be explicit decisions: p-value tail semantics,
malformed GrafAnc handling, and the removed VCF validity gates. L-1 through L-9 are
edge-case/portability/hardening items; L-1 and L-2 have concrete minimal repros above.

---

## Resolution status — 2026-12-29 (re-review after fixes)

**Scope of re-review:** Only the applied changes were reviewed: the inflate-based gzip
reader, preview early return, new counts-table/VCF validation, exact record-width check,
CMake adjustments, expanded tests, `tests/randomized_check.py`, `VERIFICATION.md`, and the
README disclosures. No implementation file was modified in this re-review; only this
section was appended. The temporary re-review files were removed.

**Re-verification performed:**

- `ctest --test-dir build --output-on-failure` (current post-fix `build/pophwe.exe`):
  **4/4 passed** (`core`, `io_hwe`, `ingest`, `cli_verification`, 12.7 s).
- Custom gzip check with 60,000 variants / 4.6 MB: single-member, two-member concatenated
  (splits mid-line), and content + empty member + content all produced **byte-identical**
  counts; a plain-text `.vcf.gz`, a missing-8-byte-trailer stream, and a half-truncated
  stream each exited **1** with a gzip/truncation diagnostic.
- A real BGZF fixture (27 blocks with the `BC` extra field plus the 28-byte BGZF EOF
  member, 8,000 variants) also produced counts byte-identical to the same text in a
  single-member gzip.
- `tests/randomized_check.py` with the documented oracle interpreters and default seed:
  **all checks passed** (HWE differential, large counts, thresholds, counts generic/GrafAnc
  merges/splits, missing-sample and non-first-GT direct checks).
- Alternate-seed probe: `--only hwe --seed 7` passed; `--only hwe --seed 42` failed only on
  the documented huge-count last-digit drift (new issue N-4 below).

### Fixed

| Finding | Status / evidence |
|---|---|
| **H-1** preview full VCF scan | **Fixed.** `src/ingest.cpp:1058-1063` returns before the record loop when `--use_groups` is absent; `apps/pophwe.cpp:435-439` announces that preview did not scan records. `tests/test_ingest.cpp:810-852` verifies preview succeeds on a malformed record and `variants_read == 0` while the write run rejects the record. |
| **H-2** CRLF-dependent ingest test | **Fixed.** `tests/test_ingest.cpp:437-446` strips `\r` from both actual and baseline before comparing; the comparison is now line-content based as its comment states. All other tests already normalized line endings. |
| **M-2** malformed GrafAnc silently unassigned | **Fixed.** `src/ingest.cpp:435-530` returns errors naming file, row, sample, and column for malformed `AncGroupID` and for malformed `RawPf`/`RawPa` when those fields are needed; `tests/test_ingest.cpp:854-1026` covers all three cases and scaling overflow. Note: malformed unused raw cells for group 602 are still accepted by design, consistent with the README's "required" wording; legacy parsed them unconditionally, so this remains a benign malformed-input divergence. |
| **M-3** VCF validity gates (partly) | **Partly fixed.** Empty/duplicate VCF sample names and zero-sample headers are now rejected (`src/ingest.cpp:690-715`, tests at `tests/test_ingest.cpp:1059-1118`), and every written variant record must have exactly `9 + samples` columns (`src/ingest.cpp:1085-1112`, tests at `tests/test_ingest.cpp:1120-1148`). The min-10-samples/min-10-variants relaxation remains, now explicitly documented at `README.md:383-388`. |
| **L-2** duplicate VCF sample names | **Fixed.** Same header validation above rejects duplicate and empty names; tests cover both. |
| **L-3** plain-text `.vcf.gz` accepted | **Fixed.** The new `inflate`-based reader (`src/ingest.cpp:246-421`) has no transparent mode and rejects plain text; `test_ingest.cpp:795-807` covers it. |
| **L-4** empty generic `Population` label | **Fixed.** `src/ingest.cpp:632-640` rejects a blank label with sample/row/column diagnostics; `test_ingest.cpp:1028-1057` covers an empty middle column. |
| **L-7** FP flags / warnings / test targets | **Fixed.** `CMakeLists.txt:31-43` applies warnings and `-ffp-contract=off` to libraries, the app, and all test targets; tests are now unconditional. `README.md:34-35` documents the floating-point `to_chars`/`from_chars` compiler requirement. MSVC still relies on its default `/fp:precise`; acceptable. |
| **L-9** README PNG claim | **Fixed.** `README.md:351-354` now states the automated check is basic signature/size and visual review is manual; `tests/verify_cli.py:267-270` matches that wording. |
| **N-1** conditional CMake tests / warning scope | **Fixed.** `CMakeLists.txt:48-75` registers `core`, `io_hwe`, and `ingest` unconditionally and applies the shared options function to app and tests. |

### Remain by documented decision

| Finding | Status |
|---|---|
| **M-1** p-value `erfc` tail | **Remains by decision.** Code still emits subnormal `erfc` values where legacy SciPy returns zero; now disclosed at `README.md:402-405`. The randomized harness explicitly tolerates this p-value range (`tests/randomized_check.py:214-223`). |
| **M-3** min-10 VCF gates | **Remains by decision** for sample/variant minimums; README discloses the relaxation (`README.md:383-388`). |
| **L-1** huge-count `**2` vs multiplication | **Remains by decision.** README `405-408` documents that last-digit differences are possible around `10^11+` counts and recommends tolerance-based comparisons. |
| **L-5** empty counts file | **Remains by decision.** The stricter error is documented at `README.md:389-392`. |
| **L-6** unbounded line length | **Remains by decision.** The memory behavior is disclosed at `README.md:409-411`. |

### Partially addressed / unresolved

- **L-8 (test/hardening):** Coverage is substantially improved: `verify_cli.py` now tests
  `--use_sub_anc`, the mix-5 preview, both removal merges, the missing-sample direct case,
  and usage/runtime exit statuses; `test_ingest` adds gzip, preview, malformed GrafAnc,
  empty-population, sample-name, and record-width cases. The optional
  `tests/randomized_check.py` and `VERIFICATION.md` were added. Still absent are
  sanitizer/fuzz/benchmark/CI jobs, and the randomized harness is intentionally not in
  CTest. The original README concern is largely addressed.
- **N-2 (Windows narrow paths):** Not addressed; `fopen`/`ifstream`/`ofstream` still use
  narrow strings, so non-ASCII paths remain code-page dependent. Still a Low portability
  limitation; no regression.

### New issues found in this re-review

- **N-3 (Low, documentation): `VERIFICATION.md` is stale and contradicts the fixed code.**
  Its timestamp predates the fixes. It still lists "Truncated gzip accepted" as a
  **Genuine defect, High** and plain-text `.vcf.gz` acceptance as a **Genuine defect,
  Medium**, and describes duplicate/empty VCF names and relaxed VCF minimums as
  undocumented. The README now points readers to it (`README.md:356-361`). Recommendation:
  update the findings/status or add a clear "superseded/pre-fix" note.
- **N-4 (Low, test harness): `tests/randomized_check.py` has fixed absolute statistic
  tolerances that fail for documented huge-count drift on alternate seeds.**
  `compare_hwe_outputs` uses an absolute tolerance of `0.0002` for statistics
  (`tests/randomized_check.py:196-208`); while the default seed passes, `--only hwe
  --seed 42` fails with:
  `large counts: row 2 statistic column 9 cpp=42961170142085560.0000
  py=42961170142085520.0000 (diff 40.0)`. This is the exact last-digit behavior accepted
  in L-1, so the harness should use magnitude-relative tolerance (or special-case the
  documented large-count drift) to avoid false failures.

  **Lead follow-up:** the statistic comparison now allows 16 double ulps at large
  magnitudes (in addition to the ordinary absolute tolerance), and p-value
  comparisons treat subnormal/zero tails below `1e-300` as equal. The alternative
  seed 42 now passes; 13 of 15 large-count rows still match exactly, and the two
  remaining rows differ only by documented last-digit arithmetic.
- **N-5 (Low/Nit, gzip compatibility): the new reader rejects gzip files with trailing
  zero padding.** Appending four zero bytes to a valid `.vcf.gz` yields exit 1 ("corrupt or
  invalid gzip stream") in C++. Python's `gzip` read the full 4,597,894 bytes successfully,
  and the previous `gzread`-based path also returned the full content with `eof=1`.
  Trailing zero padding is common in some archival/padded-gzip contexts, though not part
  of the gzip member format. If such files are in scope, allow zero bytes after the final
  member; otherwise document that trailing bytes are rejected. Trailing non-zero garbage is
  rejected by both Python and the new C++ reader, which is correct.

  **Lead follow-up:** `GzipReader` now accepts zero padding after completed members
  (and between members, matching Python `gzip`), while still rejecting trailing
  non-zero garbage and leading zeros. Tests cover zero-padded streams, zero
  padding between members, trailing junk, zeros-then-junk, and leading zeros.

**Re-review conclusion:** The material findings from the first review are fixed: preview
no longer scans the VCF, the ingest test is line-ending portable, malformed GrafAnc and
generic-empty data fail loudly, duplicate/empty VCF names are rejected, plain/truncated
gzip input is rejected, record widths are exact, and CMake/test/README items are handled.
M-1, L-1, L-5, L-6, and the min-size part of M-3 are now explicit documented decisions.
Only low-severity items remain (N-2 through N-5), with no new functional defect found in
the fixed code.
