"""
clinvar_annotation.py — ClinVar 注释

输入:
    - 2_gtf_annotated.csv: GTF 注释后的变异列表（含 gene_name）
    - clinvar CSV: CHROM, POS, REF, ALT, CLNDISDB, CLNDN, CLNREVSTAT, CLNSIG, CLNVC, ORIGIN
      或 clinvar VCF.gz: 自动转换为 CSV 后继续

输出:
    - 第一列: CPRA = CHROM:POS:REF:ALT
    - CHROM, POS, REF, ALT, in_gene, gene_name, feature_type, ...
    - CLNDISDB, CLNDN, CLNREVSTAT, CLNSIG, CLNVC, ORIGIN, MC（匹配不上留空）

匹配: CHROM + POS + REF + ALT 四键精确匹配（全字符串，无 dtype 问题）
"""

from __future__ import annotations

import csv
import gzip
from pathlib import Path
from typing import Optional, Union

import pandas as pd
from loguru import logger


# CLNSIG 数值→文字映射
CLNSIG_MAP = {
    "0": "not provided",
    "1": "Pathogenic",
    "2": "Likely pathogenic",
    "3": "Likely benign",
    "4": "Benign",
    "5": "Uncertain significance",
    "6": "Conflicting interpretations",
    "255": "other",
    "247": "Pathogenic/Likely pathogenic",
    "248": "Likely pathogenic/Pathogenic",
    "249": "Likely benign/Benign",
    "250": "not provided",
    "251": "not provided",
}

INFO_FIELDS = [
    "ALLELEID", "CLNDISDB", "CLNDN", "CLNHGVS", "CLNREVSTAT",
    "CLNSIG", "CLNSIGSCV", "CLNVC", "CLNVCSO", "CLNVI",
    "GENEINFO", "MC", "ORIGIN", "RS",
]
FIXED_COLS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"]


def _parse_info(info_str: str) -> dict:
    """Parse VCF INFO field into a dict."""
    info_dict = {}
    if info_str == "." or not info_str:
        return info_dict
    for item in info_str.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info_dict[key] = value
        else:
            info_dict[item] = "True"
    return info_dict


def clinvar_vcf_to_csv(
    clinvar_vcf: Union[str, Path],
    output_csv: Union[str, Path],
) -> str:
    """
    将 ClinVar VCF.gz 转换为 CSV（仅提取必要 INFO 列）。

    Parameters
    ----------
    clinvar_vcf : str   ClinVar VCF.gz 文件路径
    output_csv : str    输出 CSV 路径

    Returns
    -------
    str   输出 CSV 路径
    """
    clinvar_vcf = str(clinvar_vcf)
    output_csv = str(output_csv)

    if Path(output_csv).exists():
        logger.info(f"[clinvar_vcf_to_csv] Skip (already exists): {output_csv}")
        return output_csv

    logger.info(f"[clinvar_vcf_to_csv] Converting: {clinvar_vcf} → {output_csv}")
    n_lines = 0
    with gzip.open(clinvar_vcf, "rt") as vcf_fh, \
            open(output_csv, "w", newline="", encoding="utf-8") as csv_fh:
        writer = csv.writer(csv_fh, delimiter=",", quoting=csv.QUOTE_MINIMAL)
        writer.writerow(FIXED_COLS + INFO_FIELDS)
        for line in vcf_fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos, id_, ref, alt, qual, filter_, info = parts[:8]
            info_dict = _parse_info(info)
            row = [chrom, pos, id_, ref, alt, qual, filter_]
            for field in INFO_FIELDS:
                row.append(info_dict.get(field, ""))
            writer.writerow(row)
            n_lines += 1

    logger.info(f"[clinvar_vcf_to_csv] Done: {n_lines:,} variants → {output_csv}")
    return output_csv


def _build_cpra(df: pd.DataFrame) -> pd.Series:
    """
    向量化构建 CPRA 列: CHROM:POS:REF:ALT
    CHROM 统一去 chr 前缀，REF/ALT 转大写
    """
    return (
        df["CHROM"].str.lstrip("chr").astype(str)
        + ":"
        + df["POS"].astype(str)
        + ":"
        + df["REF"].str.upper()
        + ":"
        + df["ALT"].str.upper()
    )


def stage1_merge_filter_clinvar(
    input_csv: Union[str, Path],
    clinvar_input: Union[str, Path],
    output_csv: Union[str, Path],
) -> pd.DataFrame:
    """
    将 ClinVar 注释合入 GTF 注释后的变异 CSV。

    Parameters
    ----------
    input_csv : str      2_gtf_annotated.csv 路径
    clinvar_input : str  ClinVar 输入（VCF.gz 或 CSV 均可）
                        .vcf.gz → 自动转换 → CSV → 继续
                        .csv → 直接使用
    output_csv : str      输出路径

    Returns
    -------
    pd.DataFrame
        第一列 CPRA，其余列按顺序:
        CHROM, POS, REF, ALT, in_gene, gene_name, feature_type, ...,
        CLNDISDB, CLNDN, CLNREVSTAT, CLNSIG, CLNVC, ORIGIN, MC
    """
    input_csv = str(input_csv)
    clinvar_input = str(clinvar_input)
    output_csv = str(output_csv)

    # ── 0. 自动识别格式：VCF.gz → CSV ──────────────────────────────────────
    clinvar_csv: str
    if clinvar_input.endswith(".vcf.gz"):
        work_dir = Path(output_csv).parent
        clinvar_csv = str(work_dir / "clinvar_converted.csv")
        clinvar_vcf_to_csv(clinvar_input, clinvar_csv)
    elif clinvar_input.endswith(".vcf"):
        work_dir = Path(output_csv).parent
        clinvar_csv = str(work_dir / "clinvar_converted.csv")
        clinvar_vcf_to_csv(clinvar_input, clinvar_csv)
    else:
        clinvar_csv = clinvar_input

    # ── 1. 加载 GTF CSV ─────────────────────────────────────────────────────
    logger.info(f"Loading GTF CSV: {input_csv}")
    df = pd.read_csv(input_csv, dtype=str)
    logger.info(f"  Variants: {len(df)}")

    # ── 2. 向量化构建 CPRA ──────────────────────────────────────────────────
    logger.info("Building CPRA keys (vectorized)...")
    df["CPRA"] = _build_cpra(df)
    logger.info(f"  CPRA built, sample: {df['CPRA'].iloc[0]}")

    # ── 3. 加载 ClinVar ─────────────────────────────────────────────────────
    logger.info(f"Loading ClinVar: {clinvar_csv}")

    cv = pd.read_csv(clinvar_csv, dtype=str, low_memory=False)
    cv.columns = cv.columns.str.strip()

    if "#CHROM" in cv.columns:
        cv.rename(columns={"#CHROM": "CHROM"}, inplace=True)

    clinvar_cols = ["CLNDISDB", "CLNDN", "CLNREVSTAT", "CLNSIG", "CLNVC", "ORIGIN", "MC"]
    for col in clinvar_cols:
        if col not in cv.columns:
            cv[col] = ""

    cv = cv[["CHROM", "POS", "REF", "ALT"] + clinvar_cols].copy()

    # 归一化 CHROM（去 chr 前缀，chrM→MT）
    cv["CHROM"] = cv["CHROM"].str.lstrip("chr").str.replace("M", "MT", regex=False)

    # 构建 ClinVar CPRA
    cv["CPRA"] = (
        cv["CHROM"].astype(str)
        + ":"
        + cv["POS"].astype(str)
        + ":"
        + cv["REF"].str.upper()
        + ":"
        + cv["ALT"].str.upper()
    )

    # CLNSIG 数字→文字
    cv["CLNSIG"] = cv["CLNSIG"].map(CLNSIG_MAP).fillna(cv["CLNSIG"])

    # 去重：同 CPRA 保留第一个
    cv = cv.drop_duplicates(subset=["CPRA"], keep="first")

    # ── 4. pandas merge（CPRA 对 CPRA，字符串对字符串）──────────────────────────
    logger.info("Merging on CPRA...")
    n_before = len(df)
    df = df.merge(
        cv[["CPRA"] + clinvar_cols],
        on="CPRA",
        how="left",
    )
    n_matched = df["CLNSIG"].notna().sum()
    logger.info(f"  Matched: {n_matched}/{n_before} variants with ClinVar records")

    # ── 5. 整理列顺序 ────────────────────────────────────────────────────────
    first_cols = ["CPRA", "CHROM", "POS", "REF", "ALT"]
    gtf_cols = ["in_gene", "gene_name", "feature_type"]
    last_cols = clinvar_cols

    ordered = []
    for c in first_cols:
        if c in df.columns:
            ordered.append(c)
    for c in df.columns:
        if c not in first_cols and c not in last_cols:
            ordered.append(c)
    for c in last_cols:
        if c in df.columns:
            ordered.append(c)

    df = df[ordered]

    # ── 6. 保存 ──────────────────────────────────────────────────────────────
    df.to_csv(output_csv, index=False)
    logger.info(f"ClinVar annotation saved → {output_csv}")
    logger.info(f"  Columns: {df.columns.tolist()}")

    return df