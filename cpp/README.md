# PopHWE C++ (`pophwe`)

`pophwe` is a C++20 implementation of the data-processing stages of the
PopHWE4AI pipeline:

1. `pophwe counts` reads genotypes from a gzip-compressed VCF or a PLINK 1
   binary set (`.bed`/`.bim`/`.fam`), assigns samples to ancestry groups, and
   counts AA/AB/BB genotypes per group.
2. `pophwe hwe` reads those counts and writes the stratified HWE statistics
   table.
3. `pophwe meta` runs the exact HWE test in each stratum and combines the
   signed stratum z-values with Stouffer's method.

The C++ path ends at the 14-column HWE TSV. Plotting deliberately remains in
Python, using the existing `PlotPopHwe.py`, which accepts the C++-written HWE
TSV unchanged. There is **no C++ plotting command**.

## Responsibilities

| Stage | Implementation | Result |
|---|---|---|
| Ancestry assignment and genotype counts | C++ `pophwe counts` (this build) | Counts TSV, only when `--use_groups` is given |
| Pooled and stratified HWE statistics | C++ `pophwe hwe` (this build) | 14-column HWE TSV |
| Plotting | Python `PlotPopHwe.py` (retained, unchanged) | PNG figures |
| Ancestry inference | GrafAnc, outside this repository | Sample-group table |
| Exact HWE and Stouffer meta-analysis | C++ `pophwe meta` (this build) | Meta-analysis TSV, optional per-stratum exact p/z TSV |

Python is **not** required to build or run the `pophwe` binary. Python *is*
still required for the plotting stage, with the environment already used by
`PlotPopHwe.py` (pandas, NumPy, Matplotlib, SciPy, and the currently imported
scikit-learn).

## Build

Requirements:

- A C++20 compiler with floating-point `std::from_chars`/`std::to_chars`
  support (for example GCC 11+, Clang 14+, or a current MSVC standard library)
- CMake 3.20 or newer
- zlib development headers and library

The CLI uses manual argument parsing and has no other third-party C++
dependencies.

The included `vcpkg.json` declares the zlib dependency for builds that use a
vcpkg toolchain:

```sh
cmake -S . -B build -DCMAKE_TOOLCHAIN_FILE=<vcpkg-root>/scripts/buildsystems/vcpkg.cmake
```

Linux/macOS:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Windows, using the zlib bundled under Git for Windows (hint for this local
workspace; CMake needs `ZLIB_ROOT`):

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DZLIB_ROOT="C:/Program Files/Git/mingw64"
cmake --build build
```

On this workspace the default generator did not find `mingw32-make`; the tested
MinGW invocation also passes the make and compiler paths explicitly:

```powershell
cmake -S . -B build -G "MinGW Makefiles" `
  -DCMAKE_BUILD_TYPE=Release `
  -DCMAKE_MAKE_PROGRAM="C:/Users/yumij/scoop/apps/make/current/bin/make.exe" `
  -DCMAKE_CXX_COMPILER="C:/Users/yumij/scoop/apps/gcc/current/bin/g++.exe" `
  -DZLIB_ROOT="C:/Program Files/Git/mingw64" `
  -DPOPHWE_PLOT_PYTHON="C:/Users/yumij/anaconda3/python.exe"
cmake --build build
```

Use a compiler toolchain compatible with that zlib build. The executable is
`build/pophwe` (`build/pophwe.exe` on Windows) on single-configuration
generators, or `build/Release/pophwe.exe` (under the selected configuration)
with a multi-configuration generator. `cmake --install build` installs the
binary and the headers.

## Commands

```text
pophwe counts <vcf.gz|genotype.bed> <sample_population> <output.tsv> [options]
pophwe hwe <counts.tsv> <output.tsv> [options]
pophwe meta <counts.tsv> <output.tsv> [options]
pophwe help [counts|hwe|meta]
pophwe --help
pophwe --version
```

`pophwe --version` prints `pophwe 0.1.0`. `pophwe --help`,
`pophwe help counts`, and `pophwe counts --help` describe the same commands and
options; `pophwe hwe --help` does the same for `hwe`.
`pophwe meta --help` does the same for `meta`.

### `pophwe counts`

```text
pophwe counts <vcf.gz|genotype.bed> <sample_population> <output.tsv> \
    [--use_sub_anc] [--num_mix_groups N] [--use_groups] [--merge_list FILE]
```

| Option | Default | Meaning |
|---|---|---|
| `--use_sub_anc` | off | Use sub-continental ancestry IDs instead of super-continental grouping |
| `--num_mix_groups N` | `1` | Further divide admixed groups into `N` subgroups (legacy rules; see below). `N` must be between 1 and 100; other values are rejected |
| `--use_groups` | off | Write the counts TSV to `<output.tsv>` |
| `--merge_list FILE` | none | Two-column group merge/remove list |

Without `--use_groups`, the command validates the VCF header / PLINK set
structure and sample table, builds and summarizes the ancestry groups and any
merge list, and then stops **without scanning genotype records or writing a
counts file**. Re-run it with `--use_groups` to write the TSV. With
`--use_groups`, the final report line is
`Saved total <rows> lines to output file <output.tsv>`.

The summary includes the VCF sample count, the number of ancestry groups
(`Total <N> ancestry groups`), the size of each output group
(`AncID_<label>: <samples> samples`), and excluded/unassigned sample counts when
they are nonzero.

### `pophwe hwe`

```text
pophwe hwe <counts.tsv> <output.tsv> [--min_pop_size N] [--min_MAF F]
```

| Option | Default | Meaning |
|---|---|---|
| `--min_pop_size N` | `10` | Minimum pooled genotype count for a variant to be written |
| `--min_MAF F` | `0.01` | Minimum pooled minor allele frequency; a row is kept when its MAF is greater than `F` |

The command reports the input file, the number of ancestry groups, rows read,
rows written, and ends with
`Saved total <rows_written> lines to output file <output.tsv>`.

### `pophwe meta`

```text
pophwe meta <counts.tsv> <output.tsv> [--min_pop_size N] [--min_MAF F] \
    [--strata_out FILE]
```

This is the paper's exact-HWE + Stouffer comparator. In each ancestry group,
it runs the two-sided exact HWE test conditional on the observed allele counts
(the Wigginton/Cutler/Abecasis recurrence used by PLINK). The exact p-value is
converted to a z-value and given a negative sign when the group has
heterozygote excess (observed heterozygotes above the HWE expectation). The
stratum z-values are combined with Stouffer's method:

```text
Zm = sum_i(z_i * sqrt(N_i)) / sqrt(sum_i(N_i))
```

`Zm2` is `Zm^2`, and `p-value` is the two-sided standard-normal tail for `Zm`.
The main output has columns:

```text
VariantID	Naa	Nab	Nbb	HetExc	Zm	Zm2	p-value
```

Rows are filtered with the same pooled `--min_pop_size` and `--min_MAF` rules
as `pophwe hwe`. Strata with zero genotype counts are ignored. With
`--strata_out FILE`, a long table is also written with one row per non-empty
variant/stratum:

```text
VariantID	Group	Naa	Nab	Nbb	ExactP	Z
```

`Group` is copied from the corresponding counts header cell. Exact p-values
are written in scientific notation with six decimals and Z with six decimals.
The 14-column `pophwe hwe` output remains unchanged.

### Argument conventions and exit status

- After the command name, options may appear anywhere, before, between, or
  after positional arguments.
- Value options accept both `--flag value` and `--flag=value`.
- Boolean flags (`--use_sub_anc`, `--use_groups`) take no value.
- `--` ends option parsing.
- Exit `0`: success, including help and version output.
- Exit `1`: runtime or data error (for example a missing input, malformed input
  file, unwritable output, or failed merge validation). The diagnostic is
  written to standard error.
- Exit `2`: command-line usage error (unknown option, wrong positional count,
  missing option value, or malformed number). The diagnostic is written to
  standard error.

The Python originals sometimes called `exit()` from validation paths and
returned status zero; returning nonzero for failures is an intentional change.

## Input formats

All tables are tab-separated. `pophwe counts` requires the genotype filename to
end in `.vcf.gz`, `.bed`, `.bim`, or `.fam` (case-insensitive) and the
sample-population filename to end in `.txt`.

### VCF

`<vcf.gz>` must be a gzip-compressed VCF. Samples are the columns after `FORMAT`
in the `#CHROM` header (column 10 onward). Only best-guess diploid genotypes with
alleles `0` and `1` are countable: `0/0` contributes to AA, `0/1` and `1/0` to
AB, and `1/1` to BB. Unphased `/` and phased `|` separators are accepted for
these exact calls. Other or missing genotype calls are ignored and are not
coerced to `0/1` counts.

The variant identifier written to the output is the VCF `ID` when it starts with
`rs` (case-insensitive); otherwise it is `CHROM_POS_REF_ALT`.

When variant records are scanned (`--use_groups`), the gzip stream is validated
through its trailer and, because VCF.gz files are often BGZF, concatenated gzip
members are supported. Truncated or corrupt compressed data is an error, and a
plain-text file merely renamed `.vcf.gz` is rejected rather than read in zlib's
transparent mode. Zero padding after completed gzip members is tolerated (as in
Python's `gzip`), while trailing non-zero garbage is rejected. Preview mode
reads only up to the header, so truncation after the header is detected by the
write run.

### PLINK binary files

Pass any of the three files of a PLINK 1 binary set; the other two are located
by replacing the `.bed`/`.bim`/`.fam` extension with the sibling extension from
the same base name. For example:

```sh
pophwe counts cohort.bed sample_pops.txt counts.tsv --use_groups
```

The `.bed` file must be SNP-major (magic bytes `6c 1b 01`) and its size must
match the `.bim` variant count and `.fam` sample count. Individual-major BED
files are rejected. The `.fam` individual ID (second whitespace-separated
field) is matched to the sample-population table; duplicate IDs and malformed
six-field rows are errors. Each `.bim` row must have six whitespace-separated
fields (`CHROM ID CM BP A1 A2`).

Genotype decoding follows PLINK: `00` (A1/A1) contributes to AA, `10` (A1/A2)
to AB, `11` (A2/A2) to BB, and `01` (missing) is skipped. Padding bits in the
last byte of each variant are ignored. Note that PLINK stores A1/A2 rather
than VCF REF/ALT, so a variant whose A1 is the VCF ALT allele has its AA and BB
counts swapped relative to VCF input; this is inherent to the file format.

A non-`.` `.bim` variant ID is used verbatim. When the ID is `.`, the output ID
is `CHROM_POS_A1_A2` using the `.bim` columns. Variants appear in `.bim` order.
Preview mode validates the `.fam`/`.bim`/`.bed` headers and sizes and summarizes
the groups without reading genotype data or creating an output file.

### Sample-group table

`<sample_population>` is either a GrafAnc output table or a generic
sample-to-population table. The first header cell must begin with `Sample`
(case-insensitive). Sample IDs are matched to VCF sample names; duplicate
sample IDs in the table are errors.

**GrafAnc table.** The legacy detector treats a table as GrafAnc output when it
has more than 26 columns, its third column is `GD1`, and its last column is
`AncGroupID`. The columns used are `AncGroupID`, `RawPf`, and `RawPa`; the
legacy layout also carries a `RawPe` column that the split does not use. The
first column contains sample IDs.

Grouping from GrafAnc IDs:

- By default, a super-continental ID is `floor(sub_id / 100) * 100`. IDs `107`,
  `601`, `602`, and `603` are kept as their own groups instead of being rounded
  down to a multiple of 100.
- With `--use_sub_anc`, the `AncGroupID` value is used directly.
- With `--num_mix_groups N` above 1, the legacy admixture split rewrites the
  base ID as `base * 100 + offset`. For IDs `107` and `601`, `offset` is
  `bin + 1`, where `bin = clamp(floor(raw / bin_width), 0, 99)` from `RawPf`;
  for ID `603` the same bin comes from `RawPa`. The bin width is
  `int(100 / N)`, so `offset` is between 1 and 100. IDs other than `107`,
  `601`, `603`, and `602` use offset `0`. ID `602` is special but never
  selects a raw score, so it uses offset `1` (for example, `602` becomes
`60201`).

Required GrafAnc numeric fields are validated: a present row with a malformed
`AncGroupID`, or with a malformed required `RawPf`/`RawPa` when splitting needs
it, is an error naming the file, row, sample, and column. This is stricter than
treating the sample as silently unassigned.

**Generic table.** The first column is the sample ID. A column whose header
starts with `Population` (case-insensitive) supplies the group label. Apart
from the legacy exclusion label `0`, any label spelling is allowed. Output
columns are named `AncID_<label>`. A present but empty `Population` cell is an
error rather than a silently unassigned sample.

**Merging and removal.** A merge list has the tab-separated header
`Ancestries` and `MergeTo`. Each data line has a comma-separated list of source
groups and a target group. A target of `0` removes the listed groups; for a
generic table, `none` and `remove` (case-insensitive) do the same. In GrafAnc
mode group IDs and targets are numeric. Each source may appear only once, and a
non-removal target must already exist; unknown or duplicate entries are errors.
Merged samples are relabeled to the target, excluded samples are left out of the
group plan, and the final groups are rebuilt from the samples that remain.

**Missing samples.** Assignments are indexed by VCF sample column. A VCF sample
that cannot be assigned (for example, it is not in the population table) is
reported as unassigned and skipped; it does not shift the group assigned to any
later sample. This fixes the positional misalignment possible in the original
Python implementation.

Empty or duplicate VCF sample names are rejected as malformed input. A VCF with
no sample columns is also rejected. Every VCF record must have exactly the
header's number of columns (`9 + number of samples`).

## Output formats

### Counts TSV

Written only when `--use_groups` is present. The first column is `VariantID`;
each final ancestry group contributes one column named `AncID_<label>`. Each
data row has one `aa/ab/bb` cell per group in the same order as the header.
Variants appear in input VCF order.

```text
VariantID	AncID_10000	AncID_10705
chr1_817341_A_G	264/204/34	67/68/17
```

This file is the direct input to `pophwe hwe`. When a counts TSV is supplied to
`pophwe hwe` from elsewhere, each group cell must be three non-negative
integers separated by `/`. A malformed cell contributes zero counts, matching
the legacy behavior; a row with the wrong number of fields or a count that
overflows a 64-bit unsigned integer is an error.

### HWE TSV

The output is always the default 14-column table, in this exact order:

```text
VariantID	Naa	Nab	Nbb	Saa	Sab	Sbb	HetExc	CChi2	EChi2	DChi2	PChi2	Zp	p-value
```

| Column | Contents |
|---|---|
| `VariantID` | Variant identifier copied from the counts TSV |
| `Naa`, `Nab`, `Nbb` | Pooled observed genotype counts over all groups (integers) |
| `Saa`, `Sab`, `Sbb` | Sum of within-group expected genotype counts under the stratified null (two decimals) |
| `HetExc` | `True` when the pooled observed heterozygote count `Nab` is at least the pooled expected heterozygote count under the pooled null (`>=`); otherwise `False` |
| `CChi2` | Pearson HWE chi-square statistic for the pooled counts (four decimals) |
| `EChi2` | Chi-square statistic computed from the stratified expected counts `S` (four decimals) |
| `DChi2` | `CChi2 - EChi2` (four decimals) |
| `PChi2` | `Zp * Zp` (four decimals) |
| `Zp` | Signed score statistic `(Naa - Saa) / sqrt(variance)` (four decimals) |
| `p-value` | Two-sided normal p-value for `Zp`, in scientific notation with two decimals |

`CChi2` and `EChi2` are diagnostics, not p-values; the only p-value column is
the one belonging to `Zp`. `HetExc` compares the pooled counts with the pooled
null and is deliberately not the sign of `Zp`, which compares the pooled counts
with the within-group expectation `S`.

A counts row is filtered by the pooled values: it is written only when
`Naa + Nab + Nbb >= min_pop_size` and the pooled minor allele frequency (where
MAF is `min(p, 1 - p)`) is strictly greater than `min_MAF`. Remaining rows are
written in input order. The schema is frozen at these 14 columns because
`PlotPopHwe.py` and its `HweResultFile` validation consume it directly.

## Plotting (Python stage)

There is no C++ plot command. After `pophwe hwe` writes the HWE TSV, use the
existing Python plotting script:

```sh
python PlotPopHwe.py hwe.tsv pchi_hist.png
python PlotPopHwe.py hwe.tsv scatter.png --scatter --xvar CChi2 --yvar EChi2 --xmin -10 --xmax 500
```

Run these commands from the repository root, where the original
`PlotPopHwe.py` and its `modules/` package live (or make that root importable,
for example via `PYTHONPATH`). The `cpp/` tree keeps a copy of the Python
scripts but does not duplicate `modules/`.

The first command produces a histogram (the default plot type, `PChi2` by
default); the second produces a scatter plot. All plot options and behaviors
remain those of `PlotPopHwe.py`: `--xvar`, `--yvar`, `--scatter`, `--gw`,
`--gh`, `--bin_size`, axis limits, titles, colors, filters, and distribution
options. No plot option is added to, or implemented by, `pophwe`.

## Tests

The CTest suite is registered by the top-level build. Its tests include
`core`, `io_hwe`, `ingest`, and (when a Python 3 interpreter is found)
`cli_verification`:

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

With a multi-configuration generator, add `-C Release` (or the configuration
you built) to the `ctest` command.

`cli_verification` runs `tests/verify_cli.py`, which exercises `--help`, the
GrafAnc and generic counts paths, the no-`--use_groups` preview mode, the
`--use_sub_anc` and five-way split group counts, removal merges, a
missing-sample case, the HWE paths, and the usage/runtime error exit statuses.
It needs Python 3 for the test driver, but not for the `pophwe` binary. To
include the plotting seam in that CTest target, configure with a Python
interpreter that has the plotting packages installed. The verifier looks for a
`PlotPopHwe.py` next to a `modules/` package in `cpp/` or the repository root,
so no copy of the modules is required under `cpp/`:

```sh
cmake -S . -B build -DPOPHWE_PLOT_PYTHON=/path/to/plot/python
cmake --build build
ctest --test-dir build --output-on-failure
```

Without `POPHWE_PLOT_PYTHON`, the verifier still runs the non-plot checks and
reports the plotting seam as skipped. The same seam can be run directly:

```sh
python tests/verify_cli.py build/pophwe --plot-python /path/to/plot/python
```

The seam feeds the C++-generated HWE TSV to the unchanged Python script with
both plot types:

```sh
pophwe hwe test_counts.tsv test_hwe.tsv
python PlotPopHwe.py test_hwe.tsv test_hist.png
python PlotPopHwe.py test_hwe.tsv test_scatter.png --scatter --xvar CChi2 --yvar EChi2 --xmin -10 --xmax 500
```

Both PNG files must be created and pass the verifier's basic PNG signature/size
check; visual review remains a manual acceptance step. This still catches
schema, column-name, and boolean-spelling breaks across the C++/Python boundary
without adding a C++ renderer.

`tests/randomized_check.py` is an optional, heavier differential harness against
the original Python count/HWE scripts. It needs a Python with SciPy for the HWE
oracle and a Python 3.12+ with pandas for the counts oracle (the original
`SampleAncestryGroups.py` uses a 3.12-only f-string). It is intentionally not a
default CTest target because those environments are external to the C++ build.
See `VERIFICATION.md` for the exact invocation and coverage.

## Known limitations and intentional differences

- **No plotting command.** `pophwe` has no `plot` subcommand; plotting is the
  Python `PlotPopHwe.py` stage and requires its Python environment.
- **Exact HWE and Stouffer meta-analysis use the paper's comparator definition.**
  `pophwe meta` reports the exact-test/Stouffer result only; it does not change
  the default 14-column output of `pophwe hwe`. Its small-sample calibration
  caveats are those described in the paper.
- **Legacy 602 grouping quirk retained.** In the admixture split, `602` is in
  the special-ID set but the original code never selects a raw score for it
  (its branch tests `603` twice). With splitting enabled it therefore receives
  no raw-score split and is mapped to `base * 100 + 1` (for example, `60201`),
  while `107`/`601` split on `RawPf` and `603` splits on `RawPa`. This is
  preserved for compatibility.
- **`--num_mix_groups` range is validated.** `N` must be between 1 and 100.
  Values outside that range are reported as errors; the Python original
  silently kept the default `1` for values outside 2 through 100.
- **Missing-sample handling fixed.** The C++ implementation assigns groups by VCF sample
  column rather than appending assignments only for matched samples, so a
  sample missing from the population table is reported and skipped without
  shifting later samples.
- **Legacy arbitrary VCF size gates are relaxed.** The original scripts rejected
  VCFs with fewer than 10 samples or fewer than 10 variant records. The C++
  reader accepts any structurally valid VCF with at least one sample column;
  this supports small fixtures and does not affect larger files. Malformed
  shapes, including a wrong record width, duplicate/empty sample names, or
  truncated/corrupt gzip data, are still errors.
- **Some malformed inputs fail earlier.** A present but malformed required
  GrafAnc numeric field, an empty generic `Population` label, and an empty
  counts file (legacy produced a header-only result) are errors. Duplicate or
  empty VCF sample names are also errors rather than silently skipped.
- **Input scope.** Supported genotype inputs are gzip-compressed `.vcf.gz`
  with best-guess diploid biallelic `0`/`1` calls, and PLINK 1 binary sets
  (`.bed`/`.bim`/`.fam`, SNP-major BED only). BCF, CRAM, arbitrary compressed
  VCFs, PLINK individual-major BED files, genotype-likelihood models, and
  unsupported VCF calls are not coerced into counts.
- **Ancestry inference is external.** `pophwe` consumes a GrafAnc or generic
  group table; it does not infer ancestry.
- **Frozen HWE schema.** The default output remains the 14-column TSV above.
  Optional extended statistics (such as a paper-style chi-square) are not part
  of this v1 output.
- **Extreme-tail p-values use `erfc`.** In the far tail around `|Zp| > 37.7`,
  SciPy's legacy `norm.sf` can underflow to zero while `std::erfc` still emits a
  subnormal double (for example `2.12e-316` versus `0.00e+00`). Both values are
  statistically zero; ordinary p-values and all other columns agree. At counts
  around `10^11` and above, floating-point last-digit differences are possible
  because CPython's `**2` and C++ multiplication need not round identically;
  use tolerance-based comparisons at those unrealistic genotype-count scales.
- **Input lines are held in memory one at a time.** There is no configurable
  maximum line length; a pathological multi-gigabyte line can consume
  corresponding memory.
- **Windows path handling uses narrow strings.** Non-ASCII input/output paths
  can depend on the active Windows code page; ASCII paths (and normal UTF-8
  paths on Unix-like systems) are the supported case.
- **Errors after output starts can leave a partial output file.** The program
  returns a non-zero status and stops, but, like the legacy writers, it does not
  stage output through a temporary file. Check the exit status before consuming
  a generated TSV; preview mode never creates one.
- **Failure status differs from the Python originals.** Runtime/data failures
  return `1` (usage failures return `2`) instead of possibly returning zero.
