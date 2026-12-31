#!/usr/bin/env python3
"""End-to-end checks for the pophwe executable.

Uses only the Python standard library for the core checks.  The optional
plotting seam is run with the interpreter passed via --plot-python (or
POPHWE_PLOT_PYTHON); that interpreter needs the original plotting packages.
"""

from __future__ import annotations

import argparse
import contextlib
import gzip
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def read_lines(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8").splitlines()


def assert_same_lines(actual: Path, expected: Path, label: str) -> None:
    got = read_lines(actual)
    want = read_lines(expected)
    if got == want:
        print(f"ok  {label}: {len(got)} lines match {expected.name}")
        return
    limit = min(len(got), len(want))
    for i in range(limit):
        if got[i] != want[i]:
            raise AssertionError(
                f"{label}: first differing line {i + 1}\n"
                f"  actual:   {got[i][:300]}\n"
                f"  expected: {want[i][:300]}"
            )
    raise AssertionError(f"{label}: line count {len(got)} != expected {len(want)}")


def run(
    cmd: list[str], *, expect: int = 0, cwd: Path = ROOT
) -> subprocess.CompletedProcess[str]:
    result = subprocess.run(
        cmd,
        cwd=cwd,
        text=True,
        encoding="utf-8",
        errors="replace",
        capture_output=True,
        timeout=240,
    )
    if result.returncode != expect:
        raise AssertionError(
            f"command failed ({result.returncode}, expected {expect}): {' '.join(cmd)}\n"
            f"stdout:\n{result.stdout[-2000:]}\nstderr:\n{result.stderr[-2000:]}"
        )
    return result


def find_plot_root() -> Path | None:
    """Locate the retained PlotPopHwe.py together with its modules package.

    The cpp tree keeps a reference copy of PlotPopHwe.py but intentionally
    does not duplicate the Python modules package, which lives at the
    repository root.
    """
    for candidate in (ROOT, ROOT.parent):
        if (candidate / "PlotPopHwe.py").is_file() and (
            candidate / "modules" / "HweResultFile.py"
        ).is_file():
            return candidate
    return None


def make_synthetic_inputs(directory: Path) -> tuple[Path, Path]:
    vcf = directory / "missing-sample.vcf.gz"
    header = (
        "##fileformat=VCFv4.2\n"
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
    )
    row = "1\t10\t.\tA\tG\t.\t.\t.\tDP:GT\t10:0/0\t20:0/1\t30:1/1\n"
    with gzip.open(vcf, "wt", encoding="utf-8", newline="\n") as handle:
        handle.write(header)
        handle.write(row)

    table = directory / "missing-sample.pops.txt"
    table.write_text("Sample\tPopulation\nS1\tPopA\nS3\tPopB\n", encoding="utf-8")
    return vcf, table


@contextlib.contextmanager
def workspace_tempdir():
    """Use a directory under the workspace rather than the host temp dir.

    On restricted Windows sandboxes, directories created by Python's tempfile
    in the host temp area can be inaccessible to child processes.
    """
    root = ROOT / ".pophwe-test"
    root.mkdir(exist_ok=True)
    # tempfile.mkdtemp applies a restrictive mode that becomes inaccessible to
    # child processes under restricted Windows sandboxes. A normal mkdir keeps
    # inherited permissions and still gives us a unique directory.
    path = root / f"verify-{os.getpid()}-{time.time_ns()}"
    path.mkdir()
    try:
        yield path
    finally:
        shutil.rmtree(path, ignore_errors=True)
        try:
            root.rmdir()
        except OSError:
            pass


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("pophwe", type=Path)
    parser.add_argument("--plot-python", default=os.environ.get("POPHWE_PLOT_PYTHON"))
    args = parser.parse_args()

    pophwe = args.pophwe.resolve()
    if not pophwe.exists():
        raise SystemExit(f"pophwe executable not found: {pophwe}")

    with workspace_tempdir() as tmpdir:

        run([str(pophwe), "--help"])
        print("ok  --help")

        # The production grouping case from the legacy manifest.
        mrg10 = tmpdir / "mrg10-counts.tsv"
        run(
            [
                str(pophwe),
                "counts",
                str(ROOT / "medium_testing/input/TgpAncSnps1k.vcf.gz"),
                str(ROOT / "medium_testing/input/Tgp282k_pops.txt"),
                str(mrg10),
                "--num_mix_groups",
                "5",
                "--merge_list",
                str(ROOT / "medium_testing/input/MergeList01.txt"),
                "--use_groups",
            ]
        )
        assert_same_lines(
            mrg10,
            ROOT / "medium_testing/output/TgpAncSnps1kMrg10Cnts.txt",
            "counts / GrafAnc merge-5",
        )

        # The generic population-table path, including a merge list.
        generic = tmpdir / "generic-counts.tsv"
        run(
            [
                str(pophwe),
                "counts",
                str(ROOT / "medium_testing/input/TgpAncSnps1k.vcf.gz"),
                str(ROOT / "medium_testing/input/TgpSmpPops.txt"),
                str(generic),
                "--merge_list",
                str(ROOT / "medium_testing/input/MergeList03.txt"),
                "--use_groups",
            ]
        )
        assert_same_lines(
            generic,
            ROOT / "medium_testing/output/TgpAncSnps1kCntsSp.txt",
            "counts / generic populations + merge",
        )

        # Preview mode must summarize but not create the output.
        preview = tmpdir / "preview.tsv"
        result = run(
            [
                str(pophwe),
                "counts",
                str(ROOT / "medium_testing/input/TgpAncSnps1k.vcf.gz"),
                str(ROOT / "medium_testing/input/Tgp282k_pops.txt"),
                str(preview),
            ]
        )
        if preview.exists():
            raise AssertionError("counts without --use_groups created an output file")
        if "Total 9 ancestry groups" not in result.stdout:
            raise AssertionError(
                "counts preview did not report the default 9 groups:\n" + result.stdout
            )
        print("ok  counts preview does not write output")

        for label, flag, expected_groups in (
            ("sub-continental groups", ["--use_sub_anc"], "25"),
            ("five-way admixture split", ["--num_mix_groups", "5"], "16"),
        ):
            preview = tmpdir / f"preview-{expected_groups}.tsv"
            result = run(
                [
                    str(pophwe),
                    "counts",
                    str(ROOT / "medium_testing/input/TgpAncSnps1k.vcf.gz"),
                    str(ROOT / "medium_testing/input/Tgp282k_pops.txt"),
                    str(preview),
                    *flag,
                ]
            )
            if preview.exists():
                raise AssertionError(f"counts preview for {label} created an output file")
            if f"Total {expected_groups} ancestry groups" not in result.stdout:
                raise AssertionError(
                    f"counts preview for {label} did not report {expected_groups} groups:\n"
                    + result.stdout
                )
            print(f"ok  counts preview / {label}: {expected_groups} groups, no output")

        # Legacy removal-merge outputs, one generic and one GrafAnc.
        generic_removed = tmpdir / "generic-removed-counts.tsv"
        run(
            [
                str(pophwe),
                "counts",
                str(ROOT / "medium_testing/input/TgpAncSnps1k.vcf.gz"),
                str(ROOT / "medium_testing/input/TgpSmpPops.txt"),
                str(generic_removed),
                "--merge_list",
                str(ROOT / "medium_testing/input/MergeList04.txt"),
                "--use_groups",
            ]
        )
        assert_same_lines(
            generic_removed,
            ROOT / "medium_testing/output/TgpAncSnps1kCntsSpRm.txt",
            "counts / generic removal merge",
        )

        grafanc_removed = tmpdir / "grafanc-removed-counts.tsv"
        run(
            [
                str(pophwe),
                "counts",
                str(ROOT / "medium_testing/input/TgpAncSnps1k.vcf.gz"),
                str(ROOT / "medium_testing/input/Tgp282k_pops.txt"),
                str(grafanc_removed),
                "--merge_list",
                str(ROOT / "medium_testing/input/MergeList05.txt"),
                "--use_groups",
            ]
        )
        assert_same_lines(
            grafanc_removed,
            ROOT / "medium_testing/output/TgpAncSnps1kCntsRm.txt",
            "counts / GrafAnc removal merge",
        )

        # Missing sample rows must not shift assignments, and GT need not be
        # the first FORMAT subfield.
        vcf, table = make_synthetic_inputs(tmpdir)
        synthetic = tmpdir / "synthetic.tsv"
        run([str(pophwe), "counts", str(vcf), str(table), str(synthetic), "--use_groups"])
        expected = ["VariantID\tAncID_PopA\tAncID_PopB", "1_10_A_G\t1/0/0\t0/0/1"]
        actual = read_lines(synthetic)
        if actual != expected:
            raise AssertionError(f"synthetic counts mismatch:\n{actual}\nexpected:\n{expected}")
        print("ok  missing sample and non-first GT handled")

        # PLINK binary genotype set, selected by the .bed/.bim/.fam extension.
        plink_base = tmpdir / "synthetic-plink"
        (tmpdir / "synthetic-plink.fam").write_text(
            "F1 S1 0 0 0 -9\nF2 S2 0 0 0 -9\nF3 S3 0 0 0 -9\n", encoding="utf-8"
        )
        (tmpdir / "synthetic-plink.bim").write_text(
            "1\t.\t0\t10\tA\tG\n", encoding="utf-8"
        )
        # SNP-major magic plus one byte: S1=00 (A1/A1), S2=10 (A1/A2),
        # S3=11 (A2/A2).
        (tmpdir / "synthetic-plink.bed").write_bytes(
            bytes([0x6C, 0x1B, 0x01, 0x38])
        )
        plink_pops = tmpdir / "synthetic-plink.pops.txt"
        plink_pops.write_text(
            "Sample\tPopulation\nS1\tPopA\nS2\tPopB\nS3\tPopA\n", encoding="utf-8"
        )
        plink_expected = [
            "VariantID\tAncID_PopA\tAncID_PopB",
            "1_10_A_G\t1/0/1\t0/1/0",
        ]
        for extension in (".bed", ".bim", ".fam"):
            plink_out = tmpdir / f"plink{extension}.tsv"
            run(
                [
                    str(pophwe),
                    "counts",
                    str(plink_base) + extension,
                    str(plink_pops),
                    str(plink_out),
                    "--use_groups",
                ]
            )
            if read_lines(plink_out) != plink_expected:
                raise AssertionError(
                    f"PLINK {extension} counts mismatch:\n{read_lines(plink_out)}"
                )
        print("ok  PLINK .bed/.bim/.fam input counts")

        # HWE table from the 22-group input. This is the same input that
        # produced the legacy baseline (despite the baseline's mrg10 name).
        hwe = tmpdir / "hwe.tsv"
        run(
            [
                str(pophwe),
                "hwe",
                str(ROOT / "medium_testing/output/TgpAncSnps1kCntsSp.txt"),
                str(hwe),
            ]
        )
        assert_same_lines(
            hwe, ROOT / "medium_testing/output/TgpAncSnps1kMrg10Hwe.txt", "hwe / main baseline"
        )

        # Filtering threshold case from a C++-generated 10-group counts file.
        filtered = tmpdir / "hwe-maf05.tsv"
        run(
            [
                str(pophwe),
                "hwe",
                str(mrg10),
                str(filtered),
                "--min_MAF",
                "0.05",
            ]
        )
        assert_same_lines(
            filtered,
            ROOT / "medium_testing/output/TgpAncSnps1kMrg10PchiMaf05.txt",
            "hwe / MAF 0.05 filter",
        )

        # Exact HWE per stratum and Stouffer meta-analysis.
        meta_counts = tmpdir / "meta-counts.tsv"
        meta_counts.write_text(
            "VariantID\tAncID_G1\tAncID_G2\n"
            "row1\t393/952/1159\t10/20/10\n"
            "row2\t3/4/3\t4/3/3\n",
            encoding="utf-8",
        )
        meta_out = tmpdir / "meta.tsv"
        meta_strata = tmpdir / "meta-strata.tsv"
        run(
            [
                str(pophwe),
                "meta",
                str(meta_counts),
                str(meta_out),
                "--strata_out",
                str(meta_strata),
            ]
        )
        expected_meta = [
            "VariantID\tNaa\tNab\tNbb\tHetExc\tZm\tZm2\tp-value",
            "row1\t403\t972\t1169\tFalse\t7.9446\t63.1160\t1.95e-15",
            "row2\t7\t7\t6\tFalse\t1.2296\t1.5118\t2.19e-01",
        ]
        if read_lines(meta_out) != expected_meta:
            raise AssertionError(f"meta output mismatch:\n{read_lines(meta_out)}")
        expected_strata = [
            "VariantID\tGroup\tNaa\tNab\tNbb\tExactP\tZ",
            "row1\tAncID_G1\t393\t952\t1159\t1.168167e-15\t8.007760",
            "row1\tAncID_G2\t10\t20\t10\t1.000000e+00\t0.000000",
            "row2\tAncID_G1\t3\t4\t3\t5.635324e-01\t0.577603",
            "row2\tAncID_G2\t4\t3\t3\t2.455347e-01\t1.161264",
        ]
        if read_lines(meta_strata) != expected_strata:
            raise AssertionError(f"meta strata output mismatch:\n{read_lines(meta_strata)}")
        print("ok  exact HWE and Stouffer meta-analysis")

        # Usage errors and runtime errors must have distinct non-zero statuses.
        result = run([str(pophwe), "hwe", "--not-a-real-option"], expect=2)
        if "ERROR:" not in result.stderr:
            raise AssertionError("usage error did not go to stderr with ERROR:")
        missing_output = tmpdir / "missing-input-output.tsv"
        result = run(
            [str(pophwe), "hwe", str(tmpdir / "missing-counts.tsv"), str(missing_output)],
            expect=1,
        )
        if "ERROR:" not in result.stderr:
            raise AssertionError("runtime error did not go to stderr with ERROR:")
        if missing_output.exists():
            raise AssertionError("a failed HWE run created an output file")
        print("ok  CLI usage errors exit 2, runtime errors exit 1")

        # The retained Python plotting stage must consume the C++ output.
        if args.plot_python:
            plot_python = Path(args.plot_python)
            if not plot_python.exists():
                raise AssertionError(f"plot interpreter not found: {plot_python}")
            plot_root = find_plot_root()
            if plot_root is None:
                raise AssertionError(
                    "could not find PlotPopHwe.py next to modules/HweResultFile.py"
                )
            plot_script = plot_root / "PlotPopHwe.py"
            hist = tmpdir / "plot-histo.png"
            scatter = tmpdir / "plot-scatter.png"
            run(
                [
                    str(plot_python),
                    str(plot_script),
                    str(hwe),
                    str(hist),
                    "--xvar",
                    "PChi2",
                    "--ymax",
                    "200",
                    "--chi_dist",
                ],
                cwd=plot_root,
            )
            run(
                [
                    str(plot_python),
                    str(plot_script),
                    str(hwe),
                    str(scatter),
                    "--scatter",
                    "--xvar",
                    "CChi2",
                    "--yvar",
                    "PChi2",
                    "--xmin",
                    "0",
                    "--xmax",
                    "500",
                    "--dot_size",
                    "5",
                    "--title",
                    "C++ HWE output check",
                ],
                cwd=plot_root,
            )
            for png in (hist, scatter):
                data = png.read_bytes()
                if len(data) < 1024 or not data.startswith(b"\x89PNG\r\n\x1a\n"):
                    raise AssertionError(f"plot was not a valid PNG: {png}")
            print("ok  retained PlotPopHwe.py consumes C++ HWE TSV (histogram + scatter)")
        else:
            print("skip  Python plotting seam (pass --plot-python or set POPHWE_PLOT_PYTHON)")

    print("all CLI verification checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
