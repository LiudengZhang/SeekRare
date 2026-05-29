"""
Tests for the X-linked trio filter in stage1_family.

Builds a tiny 3-sample (father, mother, child) VCF with controlled
genotypes on both an autosome and the X chromosome, then asserts which
sites survive `_filter_xlinked`. Requires `bcftools` on PATH; skipped
otherwise.
"""

from __future__ import annotations

import shutil
import subprocess

import pytest

from seekrare.preprocess.stage1_family import _detect_x_contig, _filter_xlinked

pytestmark = pytest.mark.skipif(
    shutil.which("bcftools") is None,
    reason="bcftools not available on PATH",
)


_VCF_HEADER = """\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##contig=<ID=chr1,length=1000000>
##contig=<ID=chrX,length=1000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFATHER\tMOTHER\tCHILD
"""


def _write_trio_vcf(path, records):
    """records: list of (chrom, pos, father_gt, mother_gt, child_gt)."""
    lines = [_VCF_HEADER]
    for chrom, pos, f_gt, m_gt, c_gt in records:
        lines.append(
            f"{chrom}\t{pos}\t.\tA\tG\t100\tPASS\t.\tGT\t{f_gt}\t{m_gt}\t{c_gt}\n"
        )
    path.write_text("".join(lines))


def _surviving(vcf_gz):
    """Return set of (chrom, pos) tuples surviving the filter."""
    out = subprocess.run(
        ["bcftools", "view", "-H", str(vcf_gz)],
        capture_output=True, text=True, check=True,
    ).stdout
    return {
        (line.split("\t")[0], line.split("\t")[1])
        for line in out.splitlines() if line.strip()
    }


def test_xlinked_correct_pattern_and_chrom(tmp_path):
    """
    X-linked recessive keeps only X-chromosome sites with a carrier
    mother (het), unaffected father (ref), and hom-alt affected son.
    """
    vcf_in = tmp_path / "in.vcf"
    vcf_out = tmp_path / "xlinked.vcf.gz"
    _write_trio_vcf(
        vcf_in,
        [
            # chrom, pos, father, mother, child
            ("chrX", 100, "0/0", "0/1", "1/1"),  # correct X-linked -> PASS
            ("chrX", 200, "0/1", "0/0", "1/1"),  # old swapped pattern -> excluded
            ("chrX", 300, "0/0", "0/1", "0/1"),  # het child (carrier) -> excluded
            ("chr1", 400, "0/0", "0/1", "1/1"),  # right pattern, wrong chrom -> excluded
        ],
    )

    _filter_xlinked(str(vcf_in), str(vcf_out))

    assert _surviving(vcf_out) == {("chrX", "100")}


def test_detect_x_contig_from_header(tmp_path):
    vcf_in = tmp_path / "h.vcf"
    _write_trio_vcf(vcf_in, [("chrX", 100, "0/0", "0/1", "1/1")])
    assert _detect_x_contig(str(vcf_in)) == "chrX"
