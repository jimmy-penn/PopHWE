# Independent Verification of the C++ PopHWE Implementation

> **Post-fix status (2026-12-29, later in the same working session):** This file preserves the initial verification report below. Its two genuine defects — truncated gzip acceptance and plain-text `.vcf.gz` acceptance — are **fixed**; preview now intentionally does not scan variant records, and malformed GrafAnc fields / empty Population / duplicate or empty VCF sample names now fail loudly. See the "Post-fix verification" section at the end for the current evidence and residual notes.

Date: 2026-12-29. Workspace: `C:\Users\yumij\DeepseekWorkspace`.

## Scope and constraints

I did not modify any C++ source, header, CMake file, README, original Python
file, manifest, or baseline. The only persistent files added are
`VERIFICATION.md` and `tests/randomized_check.py`. A fresh build was made in
`build-verify` (removed after verification); temporary inputs/results were kept
under `verify-tmp` and removed after the runs. `tests/randomized_check.py` was
not added to CTest because that would require modifying `CMakeLists.txt`.

## Environment

- Binary under test: lead's `build/pophwe.exe` (`pophwe 0.1.0`) and a fresh
  `build-verify/pophwe.exe` built from the current tree with GCC 15.2.0
  (MinGW), MinGW Makefiles, Release, zlib at `C:/Program Files/Git/mingw64`.
- CMake/CTest 4.4.0-rc3 (Windows).
- Counts oracle: bundled Python 3.12.14
  (`C:/Users/yumij/.dsh/dsh-runtimes/dsh-primary-runtime/dependencies/python/python.exe`,
  pandas 3.0.1). The original `SampleAncestryGroups.py` needs 3.12.
- HWE oracle: Anaconda Python 3.9.13
  (`C:/Users/yumij/anaconda3/python.exe`, scipy 1.9.1, pandas 1.4.4). The
  bundled 3.12 interpreter has no scipy.
- Plot interpreter: Anaconda Python 3.9.13 (pandas/scipy/matplotlib).
- CTest's `cli_verification` driver was configured to use
  `C:/Users/yumij/AppData/Local/Python/pythoncore-3.14-64/python.exe`.

Commands used (from the workspace root):

```powershell
ctest --test-dir build --output-on-failure -V
cmake -S . -B build-verify -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release `
  -DCMAKE_CXX_COMPILER="C:/Users/yumij/scoop/apps/gcc/current/bin/g++.exe" `
  -DCMAKE_MAKE_PROGRAM="C:/Users/yumij/scoop/apps/make/current/bin/make.exe" `
  -DZLIB_INCLUDE_DIR="C:/Program Files/Git/mingw64/include" `
  -DZLIB_LIBRARY="C:/Program Files/Git/mingw64/lib/libz.a" `
  -DPOPHWE_PLOT_PYTHON="C:/Users/yumij/anaconda3/python.exe"
cmake --build build-verify -j 4
ctest --test-dir build-verify --output-on-failure -V

python tests/randomized_check.py --pophwe build-verify/pophwe.exe `
  --python-hwe C:/Users/yumij/anaconda3/python.exe `
  --python-counts C:/Users/yumij/.dsh/dsh-runtimes/dsh-primary-runtime/dependencies/python/python.exe
# repeated with --pophwe build/pophwe.exe

python tests/randomized_check.py --pophwe build-verify/pophwe.exe --only hwe `
  --python-hwe C:/Users/yumij/anaconda3/python.exe
```

The randomized harness accepts `--pophwe`, `--python-hwe`, `--python-counts`,
`--only {all,hwe,counts}`, and `--seed`; defaults are documented in its
docstring. It creates a workspace-local temporary directory with ordinary
`mkdir` (not `tempfile.mkdtemp`) and removes it.

## CTest and the plotting seam

`ctest --test-dir build` and `ctest --test-dir build-verify` both reported
**4/4 passed**. From the verbose logs:

- `core`: 148 checks, 0 failures.
- `io_hwe`: 174/174 checks passed.
- `ingest`: 62 checks, 0 failures.
- `cli_verification`: all checks passed, 9.9-10.4 s.

The plotting seam really executed, not merely reported "Passed". The verbose
CTest environment line was:

```text
POPHWE_PLOT_PYTHON=C:/Users/yumij/anaconda3/python.exe
```

and `verify_cli.py` printed:

```text
ok  retained PlotPopHwe.py consumes C++ HWE TSV (histogram + scatter)
```

That line is printed only after both PNGs were created, started with the PNG
signature, and were at least 1024 bytes. I also ran the two plot commands
manually against the C++-generated 22-group HWE TSV. Both exited 0
(`Saved results to ...`), produced 1000x1000 PNGs (histogram 26194 bytes,
scatter 35959 bytes), and I visually inspected both: the `PChi2` histogram
(with chi distribution overlay) and the `CChi2`/`PChi2` scatter render
correctly. Caveat: the automated seam does not look at image content beyond
PNG signature/size; the visual check here was manual.

## Manifest counts/HWE cases

Mapping used (the manifest's `File Expected` column is not enforced by the
legacy Perl runner: it interpolates the string `N` or `Y` as a truthy value and
compares the file whenever it exists, so baseline names must be mapped by the
actual command/input, not by assumed provenance):

| Manifest case | Actual command/input | Baseline (and manifest input where applicable) | Lines / bytes | Result |
|---|---|---|---|---|
| Calc pop geno cnts mix 5 merge use | `counts TgpAncSnps1k.vcf.gz Tgp282k_pops.txt ... --num_mix_groups 5 --merge_list MergeList01.txt --use_groups` | `TgpAncSnps1kMrg10Cnts.txt` | 1001 / 105246 | C++ = Python = baseline, byte-identical |
| Calc pop geno cnts sup anc | `counts TgpAncSnps1k.vcf.gz Tgp282k_pops.txt ... --use_groups` | `TgpAncSnps1kCnts.txt` | 1001 / 98630 | C++ = Python = baseline, byte-identical |
| Calc chr22 pop geno cnts check ancs | `counts TgpChr22Snps5k.vcf.gz Tgp282k_pops.txt ... --use_groups` | `TgpChr22Snps5kCnts.txt` | 5001 / 494705 | C++ = Python = baseline, byte-identical |
| Calc pop geno cnts check ancs smp pops use mrg | `counts TgpAncSnps1k.vcf.gz TgpSmpPops.txt ... --merge_list MergeList03.txt --use_groups` | `TgpAncSnps1kCntsSp.txt` | 1001 / 197610 | C++ = Python = baseline, byte-identical |
| Calc pop geno cnts check ancs smp rm pops (use) | `counts TgpAncSnps1k.vcf.gz TgpSmpPops.txt ... --merge_list MergeList04.txt --use_groups` | `TgpAncSnps1kCntsSpRm.txt` | 1001 / 119911 | C++ = Python = baseline, byte-identical |
| Calc pop geno cnts sup anc rm pops | `counts TgpAncSnps1k.vcf.gz Tgp282k_pops.txt ... --merge_list MergeList05.txt --use_groups` | `TgpAncSnps1kCntsRm.txt` | 1001 / 67076 | C++ = Python = baseline, byte-identical |
| Calc HWE Anc 1k mrg 10 | `hwe TgpAncSnps1kMrg10Cnts.txt ...` | `TgpAncSnps1kMrg10Pchi.txt` | 947 / 98342 | C++ = Python = baseline, byte-identical |
| Calc HWE Anc 1k mrg 10 MAF 0.05 | `hwe TgpAncSnps1kMrg10Cnts.txt ... --min_MAF 0.05` | `TgpAncSnps1kMrg10PchiMaf05.txt` | 794 / 82936 | C++ = Python = baseline, byte-identical |
| Calc HWE chr22 5k | `hwe TgpChr22Snps5kCnts.txt ...` | `TgpChr22Snps5kMaf01.txt` | 1368 / 167087 | C++ = Python = baseline, byte-identical |
| Calc HWE chr22 5k MAF .05 | `hwe TgpChr22Snps5kCnts.txt ... --min_MAF 0.05` | `TgpChr22Snps5kMaf05.txt` | 540 / 65381 | C++ = Python = baseline, byte-identical |
| Calc HWE geno cnts check ancs smp pops | `hwe TgpAncSnps1kCntsSp.txt ...` | `TgpAncSnps1kMrg10Hwe.txt` (misnamed; actual 22-group input) | 947 / 98524 | C++ = Python = baseline, byte-identical |

The `medium_testing/output/` copies of all eleven inputs/baselines above were
checked SHA-256-equal to their `medium_testing/baseline/` counterparts. Each
HWE case was run against a baseline count file independently by C++ and by the
live original `ComputePopHWE.py`; each counts case was regenerated live with
`GetGenoCntsFromVcf.py` under Python 3.12. All three outputs matched byte for
byte (including CRLF line endings).

Preview cases (default, `--use_sub_anc`, `--num_mix_groups 5`,
`mix5+MergeList01`, generic default, generic+MergeList03, generic+MergeList04)
ran C++ only, exited 0, created no output file, and printed the expected
`Total 9/25/16/10/29/22/12 ancestry groups` message.

The manifest error case (`--num_mix_groups 5 --merge_list MergeList02.txt`)
produced `ERROR: ... Ancestry group ...` on C++ stderr with exit **1**; the
original Python printed the same error but exited **0** (`exit()`), as expected
from the documented exit-code change.

## Randomized HWE differential testing

All HWE checks compared headers exactly, parsed every emitted field, compared
row inclusion/order exactly, and allowed only output-rounding tolerances
(`|S| <= 0.011` for two-decimal columns, `|stat| <= 0.0002` for four-decimal
columns, p-value relative 1e-2). In practice every emitted row was
**text-identical** to Python (max observed differences all zero).

Corpus (17 comparison cases, 833 emitted rows):

- Group counts 0, 1, 2, 3, 5, 8 with 8-60 random rows per table.
- Random and zero group cells, fixed-allele cells, all-zero rows, large cells
  up to 1e18, and malformed cells including `""`, `abc`, `1/2`, `1/2/3/4`,
  `-1/2/3`, `1//3`, `1 / 2 / 3`, `1/2/3/`, `+1/2/3`, `0x1/2/3`, `1/2/3.0`,
  leading/trailing spaces, leading zeros.
- Variant IDs with duplicates, `rs` IDs, and embedded/leading/trailing spaces;
  mixed LF/CRLF row endings; absent final newline; zero-group files.
- Thresholds: `--min_pop_size` 0/1/5/10/50/100 with MAFs
  -1/0/0.01/0.05/0.499999/0.5, including explicit boundary rows such as
  `0/4/196` (MAF exactly 0.01) and `96/2/0`.
- Large-count table up to 1e18 per cell, default and zero thresholds.

uint64 behavior (intentional, documented, reported separately): a cell equal
to `18446744073709551615` round-trips exactly with Python, including Python's
double-rounded `Saa` text `18446744073709551616.00`. A cell of
`18446744073709551616/0/0`, two cells of `18446744073709551615/0/0`, or two
cells of `9223372036854775808/0/0` make C++ exit 1 with the documented
"too large for a 64-bit unsigned integer" messages and a header-only output,
while Python accepts arbitrary integers and writes a row. This is the
documented uint64 limit, not a defect.

## Randomized counts differential testing

All Python-comparable cases produced TSV output **line-for-line identical** to
the live original under Python 3.12 (header and all 12-14 variant rows; 13
lines per generated 12-variant file). Cases:

- Generic table: 12 samples, 12 variants, GT first in FORMAT (`GT`, `GT:DP`,
  `GT:GQ:DP`), phased and unphased calls, missing `./.`/`0/.`/`./0`, unsupported
  `0/2`/`2/2`, shuffled sample order, extra table-only samples, extra
  `Population`-like column. C++ = Python exactly.
- Generic `0` exclusion: one sample in group `0`, and all samples in group `0`.
  C++ = Python exactly (all-excluded output has a bare `VariantID` header and
  one line per variant).
- Generic merge/remove lists with targets `none`, `remove`, and `0`, including
  an identity merge line and a comma-separated source list. C++ = Python.
- Generic `--num_mix_groups 5 --use_sub_anc` ignored, matching Python.
- GrafAnc (27-column table, `GD1` third, `AncGroupID` last): IDs
  `0,100,101,200,300,400,500,601,602,603,107,800,100,200`; raw score pool
  including negative, exact bin-boundary, 100, and over-range values. Cases:
  default super, `--use_sub_anc`, `--num_mix_groups` 2/3/5/7/100, and
  `--use_sub_anc --num_mix_groups 3`. C++ = Python label-for-label and
  count-for-count. This verifies the documented 107/601/603 raw-score choices,
  the 602 `…01` quirk, clamping, and bin width `int(100/N)`.
- GrafAnc `--num_mix_groups 5` plus merge/remove list: C++ = Python.

Documented missing-sample fix (compared with direct expected counts, because
the original Python cannot run this case): 12 VCF samples, table omits sample
`M03`. C++ output matched counts computed directly from the genotype calls for
every sample in its own group; it printed `Unassigned VCF samples: 1`. The
original Python exited 1 with no output (KeyError from its own bookkeeping), so
the C++ "skip, never shift" behavior is confirmed and is a fix, not a parity
regression.

Targeted correctness fixes beyond the original Python (also compared with
direct expected counts):

- GT not first in FORMAT: 10 samples, 12 variants, FORMAT `DP:GT`. C++ matched
  direct counts from the GT subfield. The original Python exited 0 but its
  output differed (it indexes characters 0 and 2 of the whole sample field).
- Unsupported/missing calls: `.`, `0`, `1`, `./.`, `0/.`, `./0`, `0/2`, `2/2`,
  `0/0/0`, `0/1/2`. C++ matched direct counts, skipping every unsupported call.
  The original Python exited 1 with `IndexError: string index out of range` on
  `.`/haploid calls and, for multi-character malformed calls such as `0/0/0`,
  would coerce by reading characters 0 and 2. The C++ behavior matches the
  README's VCF rules; these Python bugs are not listed explicitly under the
  README's "Known limitations and intentional differences".

## CLI, error exits, and preview

All of these passed on `build-verify/pophwe.exe` (and the exit-code categories
also match the previously observed behavior of `build/pophwe.exe`):

- Exit 0: `--help`, `--version`, `help counts`, `help hwe`; valid runs with
  inline options (`--min_MAF=0.5`), options before positionals, and `--`
  ending option parsing.
- Exit 2 (usage): no command, unknown command, unknown option, missing option
  value, malformed integer/number, wrong positional count, boolean option with
  `=value`, and bare `--` leaving flags as positionals.
- Exit 1 (runtime/data): missing VCF/population/merge input; missing output
  directory/unwritable output; HWE empty input, wrong field count, uint64 cell
  overflow; counts wrong filename suffix, malformed table header, missing
  `Population` column, table row field mismatch, duplicate population sample,
  missing/duplicate/bad merge headers and unknown targets, missing `#CHROM`,
  record before `#CHROM`, short record, and short record with `--use_groups`.
- `--num_mix_groups 0` and `101` are rejected with exit 1 (runtime range error).
  The original Python silently keeps the default 1; rejecting out-of-range is
  documented intentional behavior, although README's exit-2 examples do not
  mention range errors.
- Preview mode: a synthetic 10-sample/two-group VCF run without
  `--use_groups` exited 0, created no fresh output, left an existing sentinel
  output file byte-unchanged, printed `Total 2 ancestry groups`,
  `AncID_PopA: 5 samples`, `AncID_PopB: 5 samples`, and did not print
  `Saved total`. This is correct and matches the README.

Observed differences, summarized:

| Difference | Severity / assessment |
|---|---|
| Truncated gzip accepted; can exit 0 with incomplete counts | **Genuine defect, High** (see below) |
| Plain uncompressed VCF named `.vcf.gz` accepted | **Genuine defect, Medium** against README |
| `--min_pop_size -1` rejected (exit 2); `--min_MAF nan` rejected (exit 2) | Undocumented stricter validation; Python accepts both (negative keeps all rows, NaN filters all). Low. |
| C++ accepts VCFs with <10 samples or <10 variants; Python rejects | Undocumented relaxation. Low, but likely intentional: `tests/verify_cli.py` itself uses 3 samples/1 variant. |
| Duplicate VCF sample names: C++ marks both unassigned; Python counts both | Undocumented; duplicate VCF sample names are invalid VCF, C++ is safer. Low. |
| Generic empty `Population` with an extra column: C++ unassigned; Python group `""` (`AncID_`) | Undocumented; C++ behavior fits "cannot be assigned". Low. |
| HWE counts file empty: C++ exit 1; Python writes header-only exit 0 | Undocumented stricter validation; empty file is malformed. Low. |
| Preview validates all VCF records; Python preview only reads first 10 variants | Documented in README ("reads and validates"); C++ is stricter. Informational. |
| GT not first, `.`/haploid calls, `0/0/0` coercion | C++ fixes Python bugs and follows the README genotype rules; not listed in README's intentional-differences list. Informational. |
| `--num_mix_groups` out of range rejected; duplicate population samples rejected; 602 quirk retained | Documented intentional differences; verified. |

## Findings: genuine defects

### 1. High: truncated gzip is accepted and can silently produce incomplete counts

`pophwe counts` returns success and writes a counts TSV when the gzip stream is
truncated. The decompressed data can simply stop at an arbitrary point; the
C++ reader treats that as clean EOF, emits a partial header/line, and returns
exit 0. There is also no gzip CRC/ISIZE/trailer verification: removing only the
8-byte gzip trailer still gives exit 0 with the full output, while Python
rejects the file.

Portable reproduction (237-byte gzip of a 10-sample, 11-variant VCF):

```python
import gzip, subprocess
from pathlib import Path

samples = [f"S{i}" for i in range(10)]
text = (
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
    + "\t".join(samples) + "\n"
)
text += "".join(
    f"1\t{i+1}\trs{i+1}\tA\tG\t.\t.\t.\tGT\t" + "\t".join(["0/1"] * 10) + "\n"
    for i in range(11)
)
raw = gzip.compress(text.encode())          # 237 bytes on this machine
Path("trunc.vcf.gz").write_bytes(raw[:-55]) # 182 bytes
Path("pops.txt").write_text(
    "Sample\tPopulation\n" + "".join(f"S{i}\tPopA\n" for i in range(10)),
    encoding="utf-8",
)
```

Then:

```text
build/pophwe.exe counts trunc.vcf.gz pops.txt out.tsv --use_groups
```

Observed on both `build/pophwe.exe` and `build-verify/pophwe.exe`: exit **0**,
stdout ends with `Variants read: 1` / `Saved total 1 lines ...`, and `out.tsv`
contains only the header plus `rs1` (1 of 11 variants). The original Python
exits **1**:

```text
EOFError: Compressed file ended before the end-of-stream marker was reached
```

Removing only the trailer (`raw[:-8]`) also yields C++ exit 0 with all 12
lines, whereas Python rejects it. For other cut positions C++ usually notices
a malformed final VCF record and exits 1, but a truncation that lands at a
record/header boundary (or drops the trailer) succeeds silently. This violates
the README's gzip input contract and data-integrity expectations for a
streaming production tool. Severity: **High** because incomplete genotype
counts are emitted with a success status.

### 2. Medium: plain-text VCF named `.vcf.gz` is accepted

zlib's `gzopen` reads uncompressed files transparently, so a plain-text VCF
renamed to `.vcf.gz` is processed successfully. The README says the input
"must be a gzip-compressed VCF"; the original Python `gzip.open` rejects it.

Smallest reproduction: take the valid plain VCF text above, write it directly
to `plain.vcf.gz` (no gzip compression), then run:

```text
pophwe counts plain.vcf.gz pops.txt out.tsv --use_groups
```

Observed C++ exit **0** with a counts TSV; Python exits 1 with
`gzip.BadGzipFile: Not a gzipped file`. The counts themselves are correct, so
this is a validation/scope gap rather than data corruption. Severity: **Medium**
against the stated input contract.

## Coverage limits

- No sanitizer (ASan/UBSan) build, fuzzing, benchmark, Linux/macOS run, or
  concurrency test was performed.
- The seven plotting manifest cases were not run or PNG-byte-compared; only
  the CTest seam and the manual histogram/scatter above were run.
- `--num_mix_groups` was tested at values 2, 3, 5, 7, and 100 (plus the
  manifest's 5), not every value 2-100.
- No exact-HWE or meta-analysis path, BCF/CRAM, multi-allelic likelihood
  models, giant GrafAnc IDs above 2^53, or exotic Unicode/locale inputs were
  tested.
- `tests/randomized_check.py` is a standalone harness, not registered in
  CTest (CMake was left unchanged per the constraints).

## Post-fix verification (2026-12-29, after ingestion fixes)

Re-verified with the current `build/pophwe.exe` (rebuilt 23:03) and a fresh
`build-verify/pophwe.exe` built from the updated tree with GCC 15.2.0. No
source, header, CMake, README, test, or baseline file was modified for this
re-check; only temporary fixtures/logs were created and then removed.

### Regression suite

- `ctest --test-dir build` and `ctest --test-dir build-verify`: both **4/4
  passed**. `core` 148 checks, `io_hwe` 174/174, `ingest` **173 checks** (up
  from 62), `cli_verification` all checks including expanded count-preview,
  removal-merge, and exit-code checks. The plotting seam still ran
  (`retained PlotPopHwe.py consumes C++ HWE TSV ...`).
- All 11 manifest counts/HWE table-producing cases were re-run on both
  binaries and remained **byte-identical** to their shipped baselines
  (`TgpAncSnps1kMrg10Cnts.txt`, `TgpAncSnps1kCnts.txt`,
  `TgpChr22Snps5kCnts.txt`, `TgpAncSnps1kCntsSp.txt`,
  `TgpAncSnps1kCntsSpRm.txt`, `TgpAncSnps1kCntsRm.txt`,
  `TgpAncSnps1kMrg10Pchi.txt`, `TgpAncSnps1kMrg10PchiMaf05.txt`,
  `TgpChr22Snps5kMaf01.txt`, `TgpChr22Snps5kMaf05.txt`,
  `TgpAncSnps1kMrg10Hwe.txt`).
- `tests/randomized_check.py` exited 0 on both binaries: HWE 17 cases/833
  emitted rows text-identical to Python; counts valid-input cases
  line-for-line identical to Python; missing-sample, GT-not-first, and
  unsupported-call direct-expected checks still pass.

### Previously reported defects

1. **Truncated gzip / missing trailer — fixed for write mode.** Using the
   same 237-byte gzip fixture (`gzip.compress` of the 10-sample, 11-variant
   VCF), cuts of 1, 8, 55, 80, 118, and 213 bytes and the missing-8-byte-trailer
   case all now exit **1** on both binaries with
   `truncated gzip stream (unexpected end of compressed data)` and no success
   status. The earlier silent `raw[:-55]` case no longer succeeds.
2. **Plain text named `.vcf.gz` — fixed.** Both write and preview modes exit
   **1** with no output and output:
   `corrupt or invalid gzip stream (incorrect header check)` (message wording
   differs from “not a gzip-compressed file”, but the file is rejected).
3. **Preview does not scan records — fixed as specified.** A valid gzip VCF
   with 10 good records plus a malformed 11th record returns exit **0** in
   preview, creates no output, prints the correct two groups, contains no
   `Variants read:` line, and prints
   `Preview mode did not scan VCF variant records.` Write mode still exits 1
   with `VCF record 11 ... has 9 columns, expected exactly 19`.
4. **Malformed required GrafAnc numeric cells — fixed with diagnostics.**
   Verified on both binaries:
   `Malformed AncGroupID value 'abc' for sample G0 in row 1 ... (column 27)`;
   a second-row case reports `sample G1`, `row 2`, `(column 27)`;
   `Malformed RawPf value 'oops' ... sample G0 in row 1 ... (column 25)`
   for ID 107 with `--num_mix_groups 5`; and
   `Malformed RawPa value 'bad' ... sample G0 in row 1 ... (column 26)` for
   ID 603 with splitting. Raw cells are still not required
   when they are not used: non-special IDs, ID 602 with split, and ID 107
   without splitting all succeeded with malformed raw cells.
5. **Duplicate/empty VCF sample names — fixed.** A duplicate `S0` in
   `#CHROM` exits 1 in both write and preview with
   `Duplicate sample name 'S0' in VCF file ...`; an empty sample name exits 1
   with `Invalid sample name ... empty sample name in column 11`.
6. **Additional prior low-risk finding fixed.** An empty generic `Population`
   cell now exits 1 with
   `Empty Population value for sample S0 in row 1 ... (column 2)` instead of
   silently marking the sample unassigned.

### Residual issues / notes

- **Preview cannot detect post-header gzip truncation.** Because preview
  intentionally scans no records, `counts` without `--use_groups` still
  returns exit 0 for truncations that leave the header readable (observed for
  the `raw[:-1]`, `raw[:-8]`, and `raw[:-55]` fixtures). Gzip integrity is
  enforced only in write mode. This follows from the requested preview
  behavior but limits what preview validation can catch.
- An empty trailing `AncGroupID` cell is reported as a structural row error
  (`Row 1 has 26 values, expected 27 ...`), not the sample/column numeric
  diagnostic, because trailing tabs are stripped before splitting. It still
  fails with exit 1; non-empty malformed numeric cells get the full
  row/sample/column diagnostics above.
- Previously noted lower-risk differences remain unchanged and were not in
  this fix scope: `--min_pop_size -1` and `--min_MAF nan` still exit 2 while
  Python accepts them; an empty HWE counts file still exits 1 while Python
  writes header-only output; VCFs with fewer than 10 samples/variants are
  still accepted (a 2-sample/2-variant VCF succeeded).
