"""Core PRS utilities for an educational BMI PRS calculator.

Accuracy-first design:
- Uses chromosome + position matching when rsID is absent.
- Skips variants with uncertain allele alignment.
- Reports coverage and skipped/missing variants instead of silently guessing.
"""
from __future__ import annotations

import gzip
import io
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Optional, Tuple

import numpy as np
import pandas as pd

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIGUOUS = {frozenset(("A", "T")), frozenset(("C", "G"))}


@dataclass
class PRSResult:
    raw_score: float
    matched_variants: int
    missing_variants: int
    skipped_variants: int
    coverage: float
    details: pd.DataFrame


def _open_text_any(path_or_file):
    """Open plain text or gzip from a path or Streamlit UploadedFile."""
    if hasattr(path_or_file, "read"):
        data = path_or_file.read()
        if isinstance(data, str):
            return io.StringIO(data)
        if data[:2] == b"\x1f\x8b":
            return io.StringIO(gzip.decompress(data).decode("utf-8", errors="replace"))
        return io.StringIO(data.decode("utf-8", errors="replace"))

    path = Path(path_or_file)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def parse_pgs_metadata(path_or_file) -> Dict[str, str]:
    meta = {}
    with _open_text_any(path_or_file) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            line = line.strip()
            if line.startswith("#") and "=" in line:
                k, v = line.lstrip("#").split("=", 1)
                meta[k.strip()] = v.strip()
    return meta


def read_pgs_score(path_or_file) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """Read a PGS Catalog scoring file and normalize key columns."""
    meta = parse_pgs_metadata(path_or_file)
    with _open_text_any(path_or_file) as fh:
        df = pd.read_csv(fh, sep="\t", comment="#", dtype=str)

    required = {"effect_allele", "effect_weight"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"PGS score file is missing required columns: {sorted(missing)}")

    if "chr_name" not in df.columns and "hm_chr" in df.columns:
        df["chr_name"] = df["hm_chr"]
    if "chr_position" not in df.columns and "hm_pos" in df.columns:
        df["chr_position"] = df["hm_pos"]

    if "chr_name" not in df.columns or "chr_position" not in df.columns:
        raise ValueError("PGS score file needs chr_name/chr_position or hm_chr/hm_pos for this pipeline.")

    keep = [c for c in [
        "chr_name", "chr_position", "effect_allele", "other_allele", "effect_weight",
        "hm_rsID", "hm_chr", "hm_pos", "hm_match_chr", "hm_match_pos", "hm_inferOtherAllele"
    ] if c in df.columns]
    df = df[keep].copy()
    df["chr_name"] = df["chr_name"].astype(str).str.replace("chr", "", regex=False)
    df["chr_position"] = pd.to_numeric(df["chr_position"], errors="coerce").astype("Int64")
    df["effect_allele"] = df["effect_allele"].astype(str).str.upper()
    if "other_allele" in df.columns:
        df["other_allele"] = df["other_allele"].astype(str).str.upper()
    df["effect_weight"] = pd.to_numeric(df["effect_weight"], errors="coerce")

    df = df.dropna(subset=["chr_position", "effect_weight", "effect_allele"])
    df = df[df["effect_allele"].isin(["A", "C", "G", "T"])]
    df["variant_key"] = df["chr_name"].astype(str) + ":" + df["chr_position"].astype(str)
    df = df.drop_duplicates("variant_key", keep="first")
    return df, meta


def read_23andme(path_or_file) -> pd.DataFrame:
    """Read 23andMe/AncestryDNA-like raw genotype file."""
    with _open_text_any(path_or_file) as fh:
        df = pd.read_csv(
            fh,
            sep="\t",
            comment="#",
            header=None,
            names=["rsid", "chromosome", "position", "genotype"],
            dtype=str,
        )
    df = df.dropna(subset=["chromosome", "position", "genotype"])
    df["chromosome"] = df["chromosome"].astype(str).str.replace("chr", "", regex=False)
    df["position"] = pd.to_numeric(df["position"], errors="coerce").astype("Int64")
    df["genotype"] = df["genotype"].astype(str).str.upper().str.replace("--", "", regex=False)
    df = df.dropna(subset=["position"])
    df["variant_key"] = df["chromosome"].astype(str) + ":" + df["position"].astype(str)
    return df.drop_duplicates("variant_key", keep="first")


def allele_count_conservative(genotype: str, effect: str, other: Optional[str] = None) -> Tuple[Optional[int], str]:
    """Return effect allele dosage 0/1/2 or None with reason.

    This function does not perform strand flipping for direct-to-consumer text files.
    For VCF reference building, allele dosage is handled with REF/ALT explicitly.
    """
    if not genotype or len(genotype) != 2:
        return None, "bad_or_missing_genotype"
    a1, a2 = genotype[0], genotype[1]
    if a1 not in COMPLEMENT or a2 not in COMPLEMENT or effect not in COMPLEMENT:
        return None, "non_acgt"
    if other and other in COMPLEMENT and frozenset((effect, other)) in AMBIGUOUS:
        return None, "ambiguous_AT_or_CG_skipped"
    if other and other in COMPLEMENT and any(a not in {effect, other} for a in (a1, a2)):
        return None, "genotype_alleles_do_not_match_score_file"
    return int(a1 == effect) + int(a2 == effect), "matched"


def calculate_prs_from_23andme(genotype_df: pd.DataFrame, score_df: pd.DataFrame) -> PRSResult:
    geno_map = genotype_df.set_index("variant_key")["genotype"].to_dict()
    rows = []
    score = 0.0
    matched = skipped = missing = 0

    has_other = "other_allele" in score_df.columns
    for row in score_df.itertuples(index=False):
        key = getattr(row, "variant_key")
        effect = getattr(row, "effect_allele")
        other = getattr(row, "other_allele") if has_other else None
        weight = float(getattr(row, "effect_weight"))
        genotype = geno_map.get(key)
        if genotype is None:
            missing += 1
            continue
        dosage, status = allele_count_conservative(genotype, effect, other)
        if dosage is None:
            skipped += 1
            rows.append({"variant_key": key, "genotype": genotype, "effect_allele": effect, "other_allele": other, "weight": weight, "dosage": np.nan, "contribution": np.nan, "status": status})
            continue
        contribution = dosage * weight
        score += contribution
        matched += 1
        rows.append({"variant_key": key, "genotype": genotype, "effect_allele": effect, "other_allele": other, "weight": weight, "dosage": dosage, "contribution": contribution, "status": status})

    denom = matched + missing + skipped
    coverage = matched / denom if denom else 0.0
    return PRSResult(score, matched, missing, skipped, coverage, pd.DataFrame(rows))


def reference_stats(score: float, reference_df: pd.DataFrame) -> Dict[str, float]:
    if "score" not in reference_df.columns:
        raise ValueError("Reference distribution CSV must contain a 'score' column.")
    scores = pd.to_numeric(reference_df["score"], errors="coerce").dropna().to_numpy()
    if len(scores) == 0:
        raise ValueError("Reference distribution has no numeric scores.")
    mean = float(np.mean(scores))
    sd = float(np.std(scores, ddof=1)) if len(scores) > 1 else float("nan")
    percentile = float((np.sum(scores <= score) / len(scores)) * 100)
    z = float((score - mean) / sd) if sd and not np.isnan(sd) else float("nan")
    return {"mean": mean, "sd": sd, "percentile": percentile, "z_score": z, "n_reference": int(len(scores))}
