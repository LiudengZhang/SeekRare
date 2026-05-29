"""
Tests for the trio inheritance filters in stage1_family.

These build a tiny 3-sample (father, mother, child) VCF with controlled
genotypes and assert which sites survive each bcftools-based filter. They
require `bcftools` on PATH and are skipped otherwise.
"""

from __future__ import annotations

import shutil
import subprocess

import pytest

from seekrare.preprocess.stage1_family import _filter_recessive

pytestmark = pytest.mark.skipif(
    shutil.which("bcftools") is None,
    reason="bcftools not available on PATH",
)


_VCF_HEADER = """\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##contig=<ID=chr1,length=1000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFATHER\tMOTHER\tCHILD
"""


def _write_trio_vcf(path, records):
    """records: list of (pos, father_gt, mother_gt, child_gt)."""
    lines = [_VCF_HEADER]
    for pos, f_gt, m_gt, c_gt in records:
        lines.append(
            f"chr1\t{pos}\t.\tA\tG\t100\tPASS\t.\tGT\t{f_gt}\t{m_gt}\t{c_gt}\n"
        )
    path.write_text("".join(lines))


def _surviving_positions(vcf_gz):
    out = subprocess.run(
        ["bcftools", "view", "-H", str(vcf_gz)],
        capture_output=True, text=True, check=True,
    ).stdout
    return {line.split("\t")[1] for line in out.splitlines() if line.strip()}


def test_recessive_excludes_heterozygous_child(tmp_path):
    """A het child (carrier) must NOT pass the recessive filter; only hom-alt."""
    vcf_in = tmp_path / "in.vcf"
    vcf_out = tmp_path / "recessive.vcf.gz"
    _write_trio_vcf(
        vcf_in,
        [
            # pos, father, mother, child
            (100, "0/1", "0/1", "1/1"),  # affected hom-alt child -> PASS
            (200, "0/1", "0/1", "0/1"),  # het child (carrier)    -> excluded
            (300, "0/0", "0/1", "1/1"),  # father not het         -> excluded
        ],
    )

    _filter_recessive(str(vcf_in), str(vcf_out))

    assert _surviving_positions(vcf_out) == {"100"}
