#!/usr/bin/env python3
"""Randomized differential checks for `pophwe hwe` and `pophwe counts`.

Each check runs the C++ executable and, where it is a valid oracle, the original
Python script on the same generated input, then compares the emitted TSV.

The script uses only the standard library itself.  The oracle scripts need
their own interpreters:

  --python-hwe     Python with scipy (ComputePopHWE.py)
  --python-counts  Python with pandas and 3.12+ (GetGenoCntsFromVcf.py; the
                   original SampleAncestryGroups.py contains a 3.12-only
                   f-string)

Examples (from the repository root):

  python tests/randomized_check.py --pophwe build/pophwe.exe \
      --python-hwe C:/Users/yumij/anaconda3/python.exe \
      --python-counts C:/Users/yumij/.dsh/dsh-runtimes/dsh-primary-runtime/dependencies/python/python.exe

  python tests/randomized_check.py --pophwe build/pophwe.exe --only hwe \
      --python-hwe C:/Users/yumij/anaconda3/python.exe

Expected-count checks (missing sample rows, GT not first in FORMAT) are
computed directly from the generated calls because the original Python script
is known to mishandle those inputs; they are not compared against it.
"""

from __future__ import annotations

import argparse
import gzip
import math
import os
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def find_reference_root() -> Path:
    """Locate the original Python scripts together with their modules package.

    The cpp tree keeps copies of the scripts but intentionally no longer
    duplicates the modules package, so run the oracle from the repository
    root where both are present.
    """
    for candidate in (ROOT, ROOT.parent):
        if (
            (candidate / "ComputePopHWE.py").is_file()
            and (candidate / "GetGenoCntsFromVcf.py").is_file()
            and (candidate / "modules" / "GenotypeCounts.py").is_file()
        ):
            return candidate
    return ROOT


REFERENCE_ROOT = find_reference_root()
HWE_HEADER = (
    "VariantID\tNaa\tNab\tNbb\tSaa\tSab\tSbb\tHetExc"
    "\tCChi2\tEChi2\tDChi2\tPChi2\tZp\tp-value"
)
MALFORMED_CELLS = [
    "",
    "abc",
    "1/2",
    "1/2/3/4",
    "-1/2/3",
    "1//3",
    "1 / 2 / 3",
    "1/2/3/",
    "+1/2/3",
    "0x1/2/3",
    "1/2/3.0",
    " 1/2/3 ",
    "01/02/03",
]
GT_STATES = [
    "0/0",
    "0/1",
    "1/0",
    "1/1",
    "0|0",
    "0|1",
    "1|0",
    "1|1",
    "./.",
    "0/.",
    "./0",
    "0/2",
    "2/2",
]
GT_TO_STATE = {
    "0/0": "aa",
    "0|0": "aa",
    "0/1": "ab",
    "0|1": "ab",
    "1/0": "ab",
    "1|0": "ab",
    "1/1": "bb",
    "1|1": "bb",
}


class CheckFailure(RuntimeError):
    pass


def fail(message: str) -> None:
    raise CheckFailure(message)


def run(cmd, timeout=900):
    return subprocess.run(
        [str(part) for part in cmd],
        cwd=REFERENCE_ROOT,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
    )


def write_bytes(path: Path, text: str) -> None:
    path.write_bytes(text.encode("utf-8"))


def write_gzip(path: Path, text: str) -> None:
    with gzip.open(path, "wt", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def workspace_tempdir():
    # Python tempfile.mkdtemp can create directories with restrictive ACLs on
    # Windows sandboxes; a plain mkdir under the workspace stays usable by
    # child processes.
    root = ROOT / ".verify-random"
    root.mkdir(exist_ok=True)
    path = root / f"run-{os.getpid()}-{time.time_ns()}"
    path.mkdir()
    return path, root


def cleanup_tempdir(path: Path, root: Path) -> None:
    shutil.rmtree(path, ignore_errors=True)
    try:
        root.rmdir()
    except OSError:
        pass


# ---------------------------------------------------------------------------
# HWE
# ---------------------------------------------------------------------------


def compare_hwe_outputs(label: str, cpp_path: Path, py_path: Path) -> None:
    cpp_text = cpp_path.read_text(encoding="utf-8")
    py_text = py_path.read_text(encoding="utf-8")
    cpp_lines = cpp_text.splitlines()
    py_lines = py_text.splitlines()
    if not cpp_lines or not py_lines:
        fail(f"{label}: one output is empty (cpp={len(cpp_lines)}, py={len(py_lines)})")
    if cpp_lines[0] != HWE_HEADER or py_lines[0] != HWE_HEADER:
        fail(
            f"{label}: header mismatch\n  cpp: {cpp_lines[0]!r}\n  py:  {py_lines[0]!r}"
        )
    cpp_rows = [line.split("\t") for line in cpp_lines[1:]]
    py_rows = [line.split("\t") for line in py_lines[1:]]
    if len(cpp_rows) != len(py_rows):
        fail(f"{label}: row count cpp={len(cpp_rows)} py={len(py_rows)}")
    exact_rows = 0
    max_s_diff = 0.0
    max_stat_diff = 0.0
    max_p_rel = 0.0
    for index, (cpp_fields, py_fields) in enumerate(zip(cpp_rows, py_rows), start=1):
        if len(cpp_fields) != 14 or len(py_fields) != 14:
            fail(
                f"{label}: row {index} has {len(cpp_fields)}/{len(py_fields)} fields, expected 14"
            )
        if cpp_fields[0] != py_fields[0]:
            fail(
                f"{label}: row {index} variant id cpp={cpp_fields[0]!r} py={py_fields[0]!r}"
            )
        for col in (1, 2, 3):
            if cpp_fields[col] != py_fields[col]:
                fail(
                    f"{label}: row {index} column {col + 1} (integer) "
                    f"cpp={cpp_fields[col]!r} py={py_fields[col]!r}"
                )
            int(cpp_fields[col])
        if cpp_fields[7] != py_fields[7]:
            fail(
                f"{label}: row {index} HetExc cpp={cpp_fields[7]!r} py={py_fields[7]!r}"
            )
        if cpp_fields[7] not in ("True", "False"):
            fail(f"{label}: row {index} HetExc is not True/False: {cpp_fields[7]!r}")
        for col in (4, 5, 6):
            try:
                a = float(cpp_fields[col])
                b = float(py_fields[col])
            except ValueError as exc:
                fail(f"{label}: row {index} column {col + 1} not numeric: {exc}")
            diff = abs(a - b)
            max_s_diff = max(max_s_diff, diff)
            if diff > 0.011:
                fail(
                    f"{label}: row {index} S column {col + 1} cpp={cpp_fields[col]} "
                    f"py={py_fields[col]} (diff {diff})"
                )
        for col in (8, 9, 10, 11, 12):
            try:
                a = float(cpp_fields[col])
                b = float(py_fields[col])
            except ValueError as exc:
                fail(f"{label}: row {index} column {col + 1} not numeric: {exc}")
            diff = abs(a - b)
            max_stat_diff = max(max_stat_diff, diff)
            # Printed four-decimal columns normally allow 0.0002.  At huge
            # counts (documented in README), CPython's x**2 and C++ x*x can
            # differ by a few double ulps; keep the comparison meaningful
            # there without loosening ordinary-cohort checks.
            tolerance = max(0.0002, 16.0 * math.ulp(max(abs(a), abs(b))))
            if diff > tolerance:
                fail(
                    f"{label}: row {index} statistic column {col + 1} "
                    f"cpp={cpp_fields[col]} py={py_fields[col]} (diff {diff})"
                )
        try:
            a = float(cpp_fields[13])
            b = float(py_fields[13])
        except ValueError as exc:
            fail(f"{label}: row {index} p-value not numeric: {exc}")
        # SciPy may underflow to zero slightly before std::erfc in the extreme
        # tail; both values are statistically zero (see README).
        if a == 0.0 and b == 0.0:
            pass
        elif max(a, b) < 1e-300:
            pass
        elif not math.isclose(a, b, rel_tol=1e-2, abs_tol=1e-300):
            fail(
                f"{label}: row {index} p-value cpp={cpp_fields[13]} "
                f"py={py_fields[13]}"
            )
        else:
            if b != 0.0:
                max_p_rel = max(max_p_rel, abs(a - b) / abs(b))
        if cpp_fields == py_fields:
            exact_rows += 1
    print(
        f"ok  HWE {label}: {len(cpp_rows)} rows, identical text rows "
        f"{exact_rows}/{len(cpp_rows)}, max |dS|={max_s_diff:.3g}, "
        f"max |dstat|={max_stat_diff:.3g}, max rel dp={max_p_rel:.3g}"
    )


def run_hwe_case(pophwe: Path, py_hwe: str, tmp: Path, label: str, counts_text: str, options) -> None:
    safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in label)
    counts_path = tmp / f"hwe-{safe}-counts.tsv"
    cpp_path = tmp / f"hwe-{safe}-cpp.tsv"
    py_path = tmp / f"hwe-{safe}-py.tsv"
    write_bytes(counts_path, counts_text)
    cpp = run([pophwe, "hwe", counts_path, cpp_path] + list(options))
    py = run([py_hwe, "ComputePopHWE.py", counts_path, py_path] + list(options))
    if cpp.returncode != 0:
        fail(
            f"HWE {label}: C++ exit {cpp.returncode}\nstdout:\n{cpp.stdout[-1500:]}"
            f"\nstderr:\n{cpp.stderr[-1500:]}"
        )
    if py.returncode != 0:
        fail(
            f"HWE {label}: Python exit {py.returncode}\nstdout:\n{py.stdout[-1500:]}"
            f"\nstderr:\n{py.stderr[-1500:]}"
        )
    if not cpp_path.exists() or not py_path.exists():
        fail(f"HWE {label}: missing output (cpp={cpp_path.exists()}, py={py_path.exists()})")
    compare_hwe_outputs(label, cpp_path, py_path)


def random_hwe_cell(rng: random.Random, allow_large: bool) -> str:
    draw = rng.random()
    if draw < 0.58:
        cell = f"{rng.randint(0, 40)}/{rng.randint(0, 40)}/{rng.randint(0, 40)}"
    elif draw < 0.68:
        cell = "0/0/0"
    elif draw < 0.78:
        cell = rng.choice(["20/0/0", "0/0/20", "0/20/0", "1/0/1", "10/0/0"])
    elif draw < 0.90:
        cell = rng.choice(MALFORMED_CELLS)
    elif allow_large:
        cell = (
            f"{rng.randint(0, 10**18)}/{rng.randint(0, 10**18)}/"
            f"{rng.randint(0, 10**18)}"
        )
    else:
        cell = f"{rng.randint(0, 10**6)}/{rng.randint(0, 10**6)}/{rng.randint(0, 10**6)}"
    if rng.random() < 0.10:
        cell = " " + cell + " "
    return cell


def make_hwe_table(
    rng: random.Random,
    n_groups: int,
    n_rows: int,
    allow_large: bool = False,
    extra_rows=None,
) -> str:
    header = ["VariantID"] + [f"AncID_group{i}" for i in range(n_groups)]
    rows = []
    for index in range(n_rows):
        variant_id = f"var_{index}"
        if index == 4:
            variant_id = f"rs{index}"
        elif index == 5:
            variant_id = "dup_id"
        elif index == 6:
            variant_id = " var_with_space "
        elif index == 7:
            variant_id = "dup_id"
        fields = [variant_id]
        for _ in range(n_groups):
            fields.append(random_hwe_cell(rng, allow_large))
        # Both implementations strip the whole line before splitting, so an
        # empty final cell would remove its trailing tab and be a structural
        # field-count error in both.  Keep the valid-input corpus well formed.
        if n_groups and not fields[-1].strip():
            fields[-1] = "0/0/0"
        rows.append(fields)
    if extra_rows:
        for variant_id, cell in extra_rows:
            fields = [variant_id] + [cell] + ["0/0/0"] * max(0, n_groups - 1)
            rows.append(fields)
    pieces = ["\t".join(header) + ("\r\n" if rng.random() < 0.2 else "\n")]
    for row in rows:
        line = "\t".join(row)
        if rng.random() < 0.15:
            line += "  "
        pieces.append(line + ("\r\n" if rng.random() < 0.2 else "\n"))
    text = "".join(pieces)
    if rng.random() < 0.5 and text.endswith("\n"):
        text = text[:-1]
    return text


def hwe_checks(pophwe: Path, py_hwe: str, tmp: Path, seed: int) -> None:
    rng = random.Random(seed ^ 0x485745)
    for n_groups in (0, 1, 2, 3, 5, 8):
        rows = 8 if n_groups == 0 else 60
        text = make_hwe_table(rng, n_groups, rows)
        run_hwe_case(
            pophwe, py_hwe, tmp, f"groups={n_groups} default filter", text, []
        )
        if n_groups == 0:
            run_hwe_case(
                pophwe,
                py_hwe,
                tmp,
                "groups=0 keep zero-count rows",
                text,
                ["--min_pop_size", "0", "--min_MAF", "-1"],
            )

    boundary_cells = [
        "0/4/196",
        "96/2/0",
        "98/0/2",
        "10/0/0",
        "9/0/0",
        "0/0/0",
        "1/2/1",
        "5/0/0",
        "0/10/0",
        "0/0/10",
        "1/0/9",
        "3/4/3",
    ]
    threshold_text = make_hwe_table(
        rng,
        3,
        80,
        extra_rows=[(f"boundary_{i}", cell) for i, cell in enumerate(boundary_cells)],
    )
    for options in (
        ["--min_pop_size", "0", "--min_MAF", "-1"],
        ["--min_pop_size", "0", "--min_MAF", "0"],
        ["--min_pop_size", "1", "--min_MAF", "0.01"],
        ["--min_pop_size", "5", "--min_MAF", "0.05"],
        ["--min_pop_size", "10", "--min_MAF", "0.01"],
        ["--min_pop_size", "100", "--min_MAF", "0.5"],
        ["--min_pop_size", "1", "--min_MAF", "0.499999"],
        ["--min_pop_size", "50", "--min_MAF", "0.01"],
    ):
        run_hwe_case(
            pophwe,
            py_hwe,
            tmp,
            "thresholds " + " ".join(options),
            threshold_text,
            options,
        )

    large_text = make_hwe_table(rng, 3, 15, allow_large=True)
    run_hwe_case(pophwe, py_hwe, tmp, "large counts", large_text, [])
    run_hwe_case(
        pophwe,
        py_hwe,
        tmp,
        "large counts zero thresholds",
        large_text,
        ["--min_pop_size", "0", "--min_MAF", "-1"],
    )


# ---------------------------------------------------------------------------
# Counts
# ---------------------------------------------------------------------------


def compare_counts_outputs(label: str, cpp_path: Path, other_path: Path, other_name: str) -> None:
    cpp_lines = cpp_path.read_text(encoding="utf-8").splitlines()
    other_lines = other_path.read_text(encoding="utf-8").splitlines()
    if not cpp_lines or not other_lines:
        fail(f"{label}: one output is empty")
    if cpp_lines[0] != other_lines[0]:
        fail(
            f"{label}: header mismatch\n  cpp: {cpp_lines[0]!r}\n  {other_name}: "
            f"{other_lines[0]!r}"
        )
    if len(cpp_lines) != len(other_lines):
        fail(f"{label}: line count cpp={len(cpp_lines)} {other_name}={len(other_lines)}")
    for index, (a, b) in enumerate(zip(cpp_lines, other_lines), start=1):
        if a != b:
            fail(
                f"{label}: first differing line {index}\n  cpp: {a[:300]!r}\n"
                f"  {other_name}: {b[:300]!r}"
            )
    print(f"ok  counts {label}: {len(cpp_lines)} lines match {other_name} exactly")


def make_gt_first_variants(rng: random.Random, n_variants: int, n_samples: int):
    variants = []
    for index in range(n_variants):
        fmt = rng.choice(["GT", "GT:DP", "GT:GQ:DP"])
        calls = []
        for _ in range(n_samples):
            gt = rng.choice(GT_STATES)
            if fmt == "GT":
                call = gt
            elif fmt == "GT:DP":
                call = f"{gt}:{rng.randint(0, 80)}"
            else:
                call = f"{gt}:{rng.randint(0, 99)}:{rng.randint(0, 80)}"
            calls.append(call)
        if index % 5 == 0:
            variant_id = f"rs{rng.randint(1, 999999)}"
        elif index % 5 == 1:
            variant_id = f"RS{rng.randint(1, 999999)}"
        elif index % 5 == 2:
            variant_id = "."
        elif index % 5 == 3:
            variant_id = "rs"
        else:
            variant_id = f"not_rs_{index}"
        variants.append(
            {
                "chrom": rng.choice(["1", "chr1"]),
                "pos": index + 1,
                "id": variant_id,
                "ref": rng.choice(["A", "C"]),
                "alt": rng.choice(["G", "T"]),
                "format": fmt,
                "calls": calls,
            }
        )
    return variants


def vcf_text(samples, variants) -> str:
    lines = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(samples),
    ]
    for variant in variants:
        fields = [
            variant["chrom"],
            str(variant["pos"]),
            variant["id"],
            variant["ref"],
            variant["alt"],
            ".",
            ".",
            ".",
            variant["format"],
        ] + list(variant["calls"])
        lines.append("\t".join(fields))
    return "\n".join(lines) + "\n"


def public_population_table(samples, groups, extra_column=False, extra_rows=False) -> str:
    header = "Sample\tPopulation\tBatch" if extra_column else "Sample\tPopulation"
    rows = []
    for index, (sample, group) in enumerate(zip(samples, groups)):
        row = [sample, group]
        if extra_column:
            row.append(f"batch{index % 3}")
        rows.append("\t".join(row))
    if extra_rows:
        rows.append("TABLE_ONLY_1\tPopZ\tbatchX" if extra_column else "TABLE_ONLY_1\tPopZ")
        rows.append("TABLE_ONLY_2\tPopA\tbatchY" if extra_column else "TABLE_ONLY_2\tPopA")
    return "\n".join([header] + rows) + "\n"


def make_grafanc_table(rng: random.Random, samples, ids, raw_pf, raw_pa) -> str:
    header = [
        "Sample", "SNPs", "GD1", "GD2", "GD3",
        "EA1", "EA2", "EA3", "EA4",
        "AF1", "AF2", "AF3",
        "EU1", "EU2", "EU3",
        "SA1", "SA2",
        "IC1", "IC2", "IC3",
        "Pe", "Pf", "Pa",
        "RawPe", "RawPf", "RawPa", "AncGroupID",
    ]
    lines = ["\t".join(header)]
    for index, (sample, anc_id, pf, pa) in enumerate(zip(samples, ids, raw_pf, raw_pa)):
        scores = [f"{rng.uniform(-4, 4):.5f}" for _ in range(15)]
        row = [
            sample,
            str(rng.randint(100000, 300000)),
            f"{rng.uniform(0, 3):.5f}",
            f"{rng.uniform(0, 3):.5f}",
            f"{rng.uniform(0, 3):.6f}",
        ] + scores + [
            f"{rng.uniform(0, 100):.2f}",
            f"{rng.uniform(0, 100):.2f}",
            f"{rng.uniform(0, 100):.2f}",
            f"{rng.uniform(-5, 5):.2f}",
            pf,
            pa,
            str(anc_id),
        ]
        lines.append("\t".join(row))
    return "\n".join(lines) + "\n"


def labels_from_counts(path: Path):
    header = path.read_text(encoding="utf-8").splitlines()[0]
    return [part[len("AncID_"):] for part in header.split("\t")[1:]]


def write_merge(
    path: Path, target: str, sources, removal: str, generic: bool, removal_token=None
) -> None:
    if removal_token is None:
        removal_token = "none" if generic else "0"
    lines = ["Ancestries\tMergeTo", f"{target}\t{target}"]
    if sources:
        lines.append(",".join(sources) + "\t" + target)
    if removal:
        lines.append(f"{removal}\t{removal_token}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_counts_pair(
    pophwe: Path,
    py_counts: str,
    vcf: Path,
    table: Path,
    label: str,
    options,
    tmp: Path,
):
    safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in label)
    cpp_out = tmp / f"counts-{safe}-cpp.tsv"
    py_out = tmp / f"counts-{safe}-py.tsv"
    for path in (cpp_out, py_out):
        if path.exists():
            path.unlink()
    cpp = run([pophwe, "counts", vcf, table, cpp_out, "--use_groups"] + list(options))
    py = run(
        [py_counts, "GetGenoCntsFromVcf.py", vcf, table, py_out, "--use_groups"]
        + list(options)
    )
    if cpp.returncode != 0:
        fail(
            f"counts {label}: C++ exit {cpp.returncode}\nstdout:\n{cpp.stdout[-1500:]}"
            f"\nstderr:\n{cpp.stderr[-1500:]}"
        )
    if py.returncode != 0:
        fail(
            f"counts {label}: Python exit {py.returncode}\nstdout:\n{py.stdout[-1500:]}"
            f"\nstderr:\n{py.stderr[-1500:]}"
        )
    if not cpp_out.exists() or not py_out.exists():
        fail(f"counts {label}: missing output (cpp={cpp_out.exists()}, py={py_out.exists()})")
    compare_counts_outputs(label, cpp_out, py_out, "python")
    return cpp_out, cpp


def expected_counts_lines(variants, sample_groups, samples):
    header = ["VariantID"] + [f"AncID_{group}" for group in sorted(set(sample_groups.values()))]
    lines = ["\t".join(header)]
    for variant in variants:
        if variant["id"] and variant["id"].lower().startswith("rs"):
            variant_id = variant["id"]
        else:
            variant_id = f"{variant['chrom']}_{variant['pos']}_{variant['ref']}_{variant['alt']}"
        counts = {group: [0, 0, 0] for group in sorted(set(sample_groups.values()))}
        for sample_index, group in sample_groups.items():
            gt_field = variant["calls"][sample_index]
            if variant["format"] == "DP:GT":
                gt = gt_field.split(":")[1]
            else:
                gt = gt_field.split(":")[0]
            state = GT_TO_STATE.get(gt)
            if state == "aa":
                counts[group][0] += 1
            elif state == "ab":
                counts[group][1] += 1
            elif state == "bb":
                counts[group][2] += 1
        row = [variant_id]
        for group in sorted(set(sample_groups.values())):
            row.append("{}/{}/{}".format(*counts[group]))
        lines.append("\t".join(row))
    return lines


def counts_checks(pophwe: Path, py_counts: str, tmp: Path, seed: int) -> None:
    rng = random.Random(seed ^ 0x434f554e)

    # Generic table, GT first in FORMAT.  This path must match Python exactly.
    samples = [f"S{i:02d}" for i in range(12)]
    groups = ["PopA", "PopB", "PopC", "PopD", "PopE"]
    assignments = [groups[i % len(groups)] for i in range(len(samples))]
    variants = make_gt_first_variants(rng, 12, len(samples))
    vcf = tmp / "generic.vcf.gz"
    write_gzip(vcf, vcf_text(samples, variants))
    table = tmp / "generic.pops.txt"
    # Shuffled table order plus table-only samples exercises lookup by sample
    # name rather than by row position.
    shuffled = list(zip(samples, assignments))
    rng.shuffle(shuffled)
    table_text = public_population_table(
        [row[0] for row in shuffled], [row[1] for row in shuffled], extra_column=False
    )
    table_text = table_text.rstrip("\n") + "\nTABLE_ONLY_1\tPopZ\nTABLE_ONLY_2\tPopA\n"
    table.write_text(table_text, encoding="utf-8")
    cpp_out, _ = run_counts_pair(pophwe, py_counts, vcf, table, "generic basic", [], tmp)

    # Extra Population-like column and extra table columns.
    table_extra = tmp / "generic-extra.pops.txt"
    table_extra.write_text(
        public_population_table(
            [row[0] for row in shuffled],
            [row[1] for row in shuffled],
            extra_column=True,
            extra_rows=True,
        ),
        encoding="utf-8",
    )
    run_counts_pair(pophwe, py_counts, vcf, table_extra, "generic extra column", [], tmp)

    # Generic group label 0 excludes the sample, including the all-excluded case.
    zero_assign = list(assignments)
    zero_assign[0] = "0"
    zero_table = tmp / "generic-zero.pops.txt"
    zero_table.write_text(
        public_population_table(samples, zero_assign), encoding="utf-8"
    )
    run_counts_pair(
        pophwe, py_counts, vcf, zero_table, "generic group 0 exclusion", [], tmp
    )
    all_zero_table = tmp / "generic-all-zero.pops.txt"
    all_zero_table.write_text(
        public_population_table(samples, ["0"] * len(samples)), encoding="utf-8"
    )
    run_counts_pair(
        pophwe, py_counts, vcf, all_zero_table, "generic all samples excluded", [], tmp
    )

    # --num_mix_groups and --use_sub_anc are GrafAnc-only; generic must ignore them.
    run_counts_pair(
        pophwe, py_counts, vcf, table, "generic num_mix_groups ignored",
        ["--num_mix_groups", "5", "--use_sub_anc"], tmp,
    )

    # Merge and remove from a generic table.
    labels = labels_from_counts(cpp_out)
    if len(labels) >= 3:
        for removal_token in ("none", "remove", "0"):
            merge_path = tmp / f"generic-merge-{removal_token}.txt"
            write_merge(
                merge_path, labels[0], labels[1:3], labels[3],
                generic=True, removal_token=removal_token,
            )
            run_counts_pair(
                pophwe, py_counts, vcf, table,
                f"generic merge/remove target={removal_token}",
                ["--merge_list", merge_path], tmp,
            )
    else:
        fail(f"generic basic produced only groups {labels}")

    # GrafAnc table: super/sub groups, 107/601/602/603 special cases, excluded 0.
    anc_samples = [f"G{i:02d}" for i in range(14)]
    anc_ids = [0, 100, 101, 200, 300, 400, 500, 601, 602, 603, 107, 800, 100, 200]
    raw_pool = [
        "-10", "-0.1", "0", "0.5", "19.9", "20", "33", "49.5", "50",
        "66", "99", "100", "199.9", "200", "999", "5000",
    ]
    raw_pf = [rng.choice(raw_pool) for _ in anc_samples]
    raw_pa = [rng.choice(raw_pool) for _ in anc_samples]
    grafanc_text = make_grafanc_table(rng, anc_samples, anc_ids, raw_pf, raw_pa)
    grafanc_table = tmp / "grafanc.pops.txt"
    grafanc_table.write_text(grafanc_text, encoding="utf-8")
    # Extra table-only row: append one valid GrafAnc row.
    extra_row = ["TABLE_ONLY_G", "150000", "1.0", "1.0", "0.0"] + [
        "0.0" for _ in range(15)
    ] + ["50.00", "50.00", "50.00", "0.0", "-5", "20", "300"]
    grafanc_table.write_text(
        grafanc_table.read_text(encoding="utf-8") + "\t".join(extra_row) + "\n",
        encoding="utf-8",
    )
    anc_variants = make_gt_first_variants(rng, 12, len(anc_samples))
    anc_vcf = tmp / "grafanc.vcf.gz"
    write_gzip(anc_vcf, vcf_text(anc_samples, anc_variants))

    for label, options in (
        ("grafanc default super", []),
        ("grafanc use_sub_anc", ["--use_sub_anc"]),
        ("grafanc mix 2", ["--num_mix_groups", "2"]),
        ("grafanc mix 3", ["--num_mix_groups", "3"]),
        ("grafanc mix 5", ["--num_mix_groups", "5"]),
        ("grafanc mix 7", ["--num_mix_groups", "7"]),
        ("grafanc mix 100", ["--num_mix_groups", "100"]),
        (
            "grafanc sub mix 3",
            ["--use_sub_anc", "--num_mix_groups", "3"],
        ),
    ):
        out, _ = run_counts_pair(
            pophwe, py_counts, anc_vcf, grafanc_table, label, options, tmp
        )
        if label == "grafanc mix 5":
            mix5_out = out

    labels = labels_from_counts(mix5_out)
    if len(labels) >= 3:
        merge_path = tmp / "grafanc-merge.txt"
        write_merge(merge_path, labels[0], labels[1:3], labels[3], generic=False)
        run_counts_pair(
            pophwe, py_counts, anc_vcf, grafanc_table,
            "grafanc mix5 merge/remove",
            ["--num_mix_groups", "5", "--merge_list", merge_path], tmp,
        )
    else:
        fail(f"grafanc mix5 produced only groups {labels}")

    # ---- Documented missing-sample fix: expected counts computed directly ----
    ms_samples = [f"M{i:02d}" for i in range(12)]
    ms_variants = make_gt_first_variants(rng, 12, len(ms_samples))
    ms_groups = ["PopA" if i % 2 == 0 else "PopB" for i in range(len(ms_samples))]
    ms_assign = {i: ms_groups[i] for i in range(len(ms_samples)) if i != 3}
    ms_table = tmp / "missing.pops.txt"
    ms_table.write_text(
        public_population_table(
            [ms_samples[i] for i in sorted(ms_assign)],
            [ms_assign[i] for i in sorted(ms_assign)],
        ),
        encoding="utf-8",
    )
    ms_vcf = tmp / "missing.vcf.gz"
    write_gzip(ms_vcf, vcf_text(ms_samples, ms_variants))
    ms_cpp = tmp / "missing-cpp.tsv"
    ms_run = run([pophwe, "counts", ms_vcf, ms_table, ms_cpp, "--use_groups"])
    if ms_run.returncode != 0:
        fail(f"missing sample: C++ exit {ms_run.returncode}: {ms_run.stderr[-1000:]}")
    expected = expected_counts_lines(ms_variants, ms_assign, ms_samples)
    actual = ms_cpp.read_text(encoding="utf-8").splitlines()
    if actual != expected:
        for index, (a, b) in enumerate(zip(actual, expected), start=1):
            if a != b:
                fail(
                    f"missing sample: first differing line {index}\n  cpp: {a!r}\n"
                    f"  expected: {b!r}"
                )
        fail(f"missing sample: line counts cpp={len(actual)} expected={len(expected)}")
    if "Unassigned VCF samples: 1" not in ms_run.stdout:
        fail("missing sample: summary did not report one unassigned VCF sample")
    print(
        f"ok  counts missing sample row: {len(actual)} lines match direct expected "
        "counts (skipped sample not shifted)"
    )
    # Show, but do not require, the original Python failure mode.
    ms_py = tmp / "missing-py.tsv"
    ms_py_run = run(
        [py_counts, "GetGenoCntsFromVcf.py", ms_vcf, ms_table, ms_py, "--use_groups"]
    )
    print(
        f"note missing sample: original Python exit={ms_py_run.returncode}, "
        f"output_exists={ms_py.exists()}"
    )

    # ---- GT not first in FORMAT: expected counts computed directly ----
    gt_samples = [f"F{i:02d}" for i in range(10)]
    gt_groups = {i: ("PopA" if i % 2 == 0 else "PopB") for i in range(10)}
    gt_variants = []
    for index in range(12):
        calls = []
        for sample_index in range(10):
            gt = rng.choice(GT_STATES)
            calls.append(f"{rng.randint(0, 60)}:{gt}")
        gt_variants.append(
            {
                "chrom": "1",
                "pos": index + 1,
                "id": f"rs{1000 + index}",
                "ref": "A",
                "alt": "G",
                "format": "DP:GT",
                "calls": calls,
            }
        )
    gt_table = tmp / "gt-not-first.pops.txt"
    gt_table.write_text(
        public_population_table(gt_samples, [gt_groups[i] for i in range(10)]),
        encoding="utf-8",
    )
    gt_vcf = tmp / "gt-not-first.vcf.gz"
    write_gzip(gt_vcf, vcf_text(gt_samples, gt_variants))
    gt_cpp = tmp / "gt-not-first-cpp.tsv"
    gt_run = run([pophwe, "counts", gt_vcf, gt_table, gt_cpp, "--use_groups"])
    if gt_run.returncode != 0:
        fail(f"GT not first: C++ exit {gt_run.returncode}: {gt_run.stderr[-1000:]}")
    expected = expected_counts_lines(gt_variants, gt_groups, gt_samples)
    actual = gt_cpp.read_text(encoding="utf-8").splitlines()
    if actual != expected:
        for index, (a, b) in enumerate(zip(actual, expected), start=1):
            if a != b:
                fail(
                    f"GT not first: first differing line {index}\n  cpp: {a!r}\n"
                    f"  expected: {b!r}"
                )
        fail(f"GT not first: line counts cpp={len(actual)} expected={len(expected)}")
    print(
        f"ok  counts GT not first in FORMAT: {len(actual)} lines match direct "
        "expected counts"
    )
    gt_py = tmp / "gt-not-first-py.tsv"
    gt_py_run = run(
        [py_counts, "GetGenoCntsFromVcf.py", gt_vcf, gt_table, gt_py, "--use_groups"]
    )
    if gt_py.exists():
        py_lines = gt_py.read_text(encoding="utf-8").splitlines()
        differs = py_lines != expected
        print(
            f"note GT not first: original Python exit={gt_py_run.returncode}, "
            f"differs_from_cpp_expected={differs}"
        )
    else:
        print(
            f"note GT not first: original Python exit={gt_py_run.returncode}, "
            "output_exists=False"
        )

    # ---- Unsupported/missing calls must be skipped, not coerced ----
    bad_states = [
        "0/0", ".", "0", "1", "./.", "0/.", "./0", "0/2", "2/2",
        "0/0/0", "0/1", "1/1", "0|1", "1|0", "0/1/2",
    ]
    bad_samples = [f"U{i:02d}" for i in range(10)]
    bad_groups = {i: ("PopA" if i % 2 == 0 else "PopB") for i in range(10)}
    bad_variants = []
    for index in range(12):
        if index == 0:
            calls = [".", "0", "1", ".", "0", "1", ".", "0", "1", "."]
        else:
            calls = [rng.choice(bad_states) for _ in bad_samples]
        bad_variants.append(
            {
                "chrom": "1",
                "pos": index + 1,
                "id": "rs" + str(7000 + index),
                "ref": "A",
                "alt": "G",
                "format": "GT",
                "calls": calls,
            }
        )
    bad_table = tmp / "unsupported-calls.pops.txt"
    bad_table.write_text(
        public_population_table(bad_samples, [bad_groups[i] for i in range(10)]),
        encoding="utf-8",
    )
    bad_vcf = tmp / "unsupported-calls.vcf.gz"
    write_gzip(bad_vcf, vcf_text(bad_samples, bad_variants))
    bad_cpp = tmp / "unsupported-calls-cpp.tsv"
    bad_run = run([pophwe, "counts", bad_vcf, bad_table, bad_cpp, "--use_groups"])
    if bad_run.returncode != 0:
        fail(f"unsupported calls: C++ exit {bad_run.returncode}: {bad_run.stderr[-1000:]}")
    expected = expected_counts_lines(bad_variants, bad_groups, bad_samples)
    actual = bad_cpp.read_text(encoding="utf-8").splitlines()
    if actual != expected:
        for index, (a, b) in enumerate(zip(actual, expected), start=1):
            if a != b:
                fail(
                    f"unsupported calls: first differing line {index}\n"
                    f"  cpp: {a!r}\n  expected: {b!r}"
                )
        fail(f"unsupported calls: line counts cpp={len(actual)} expected={len(expected)}")
    print(
        f"ok  counts unsupported/missing calls: {len(actual)} lines match direct "
        "expected counts"
    )
    bad_py = tmp / "unsupported-calls-py.tsv"
    bad_py_run = run(
        [py_counts, "GetGenoCntsFromVcf.py", bad_vcf, bad_table, bad_py, "--use_groups"]
    )
    print(
        f"note unsupported/missing calls: original Python exit={bad_py_run.returncode}, "
        f"output_exists={bad_py.exists()}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pophwe", required=True, type=Path, help="path to pophwe executable")
    parser.add_argument(
        "--python-hwe",
        default=sys.executable,
        help="Python interpreter with scipy for ComputePopHWE.py",
    )
    parser.add_argument(
        "--python-counts",
        default=sys.executable,
        help="Python 3.12+ interpreter with pandas for GetGenoCntsFromVcf.py",
    )
    parser.add_argument("--seed", type=int, default=20261229)
    parser.add_argument("--only", choices=("all", "hwe", "counts"), default="all")
    args = parser.parse_args()

    pophwe = args.pophwe.resolve()
    if not pophwe.exists():
        print(f"FAIL pophwe executable not found: {pophwe}", file=sys.stderr)
        return 1
    if not Path(args.python_hwe).exists():
        print(f"FAIL --python-hwe not found: {args.python_hwe}", file=sys.stderr)
        return 1
    if not Path(args.python_counts).exists():
        print(f"FAIL --python-counts not found: {args.python_counts}", file=sys.stderr)
        return 1

    tmp, tmp_root = workspace_tempdir()
    try:
        if args.only in ("all", "hwe"):
            print("=== HWE differential checks ===")
            hwe_checks(pophwe, args.python_hwe, tmp, args.seed)
        if args.only in ("all", "counts"):
            print("=== Counts differential checks ===")
            counts_checks(pophwe, args.python_counts, tmp, args.seed)
    except CheckFailure as error:
        print(f"FAIL {error}", file=sys.stderr)
        return 1
    finally:
        cleanup_tempdir(tmp, tmp_root)
    print("all randomized checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
