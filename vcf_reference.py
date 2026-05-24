"""Build PRS reference distributions from 1000 Genomes VCF files.

This module expects bgzipped + indexed VCF files and uses pysam.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, List, Optional

import numpy as np
import pandas as pd
import pysam


def read_sample_panel(panel_path: str | Path) -> pd.DataFrame:
    panel = pd.read_csv(panel_path, sep="\t", dtype=str)
    # Common columns: sample, pop, super_pop, gender
    if "sample" not in panel.columns:
        raise ValueError("Sample panel must contain a 'sample' column.")
    return panel


def _chrom_vcf_path(vcf_dir: str | Path, chrom: str) -> Path:
    vcf_dir = Path(vcf_dir)
    patterns = [
        f"ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
        f"ALL.chr{chrom}*.vcf.gz",
    ]
    for pattern in patterns:
        matches = sorted(vcf_dir.glob(pattern))
        if matches:
            return matches[0]
    raise FileNotFoundError(f"Could not find VCF for chromosome {chrom} in {vcf_dir}")


def dosage_from_vcf_record(record, effect_allele: str) -> Optional[np.ndarray]:
    alleles = list(record.alleles)  # REF, ALT1, ALT2...
    alleles = [a.upper() if a else a for a in alleles]
    effect_allele = effect_allele.upper()
    if effect_allele not in alleles:
        return None
    effect_index = alleles.index(effect_allele)
    dosages = []
    for sample in record.samples.values():
        gt = sample.get("GT")
        if gt is None or any(a is None for a in gt):
            dosages.append(np.nan)
        else:
            dosages.append(sum(1 for a in gt if a == effect_index))
    return np.asarray(dosages, dtype=float)


def build_reference_distribution(
    score_df: pd.DataFrame,
    vcf_dir: str | Path,
    sample_panel: str | Path | None = None,
    max_variants: int | None = None,
) -> pd.DataFrame:
    """Compute PRS for all samples in 1000 Genomes VCFs.

    Accuracy notes:
    - Matches by chromosome + position.
    - Uses REF/ALT alleles from VCF to count effect allele dosage.
    - Skips a variant when the effect allele is not represented in the VCF alleles.
    """
    score_df = score_df.copy()
    if max_variants:
        score_df = score_df.head(max_variants)

    sample_names = None
    sample_scores = None
    matched_variants = 0
    skipped_variants = 0

    for chrom, chrom_df in score_df.groupby("chr_name"):
        vcf_path = _chrom_vcf_path(vcf_dir, str(chrom))
        vcf = pysam.VariantFile(str(vcf_path))
        if sample_names is None:
            sample_names = list(vcf.header.samples)
            sample_scores = np.zeros(len(sample_names), dtype=float)

        for row in chrom_df.itertuples(index=False):
            pos = int(getattr(row, "chr_position"))
            effect = getattr(row, "effect_allele")
            weight = float(getattr(row, "effect_weight"))
            records = list(vcf.fetch(str(chrom), pos - 1, pos))
            rec = None
            for r in records:
                if int(r.pos) == pos:
                    rec = r
                    break
            if rec is None:
                skipped_variants += 1
                continue
            dosage = dosage_from_vcf_record(rec, effect)
            if dosage is None:
                skipped_variants += 1
                continue
            sample_scores += np.nan_to_num(dosage, nan=0.0) * weight
            matched_variants += 1

    if sample_names is None or sample_scores is None:
        raise RuntimeError("No samples were read from VCF files.")

    out = pd.DataFrame({"sample_id": sample_names, "score": sample_scores})
    out["matched_variants"] = matched_variants
    out["skipped_variants"] = skipped_variants

    if sample_panel:
        panel = read_sample_panel(sample_panel)
        out = out.merge(panel, left_on="sample_id", right_on="sample", how="left")
    return out
