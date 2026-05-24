#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from prs_core import read_pgs_score
from vcf_reference import build_reference_distribution


def main():
    parser = argparse.ArgumentParser(description="Build a 1000 Genomes PRS reference distribution.")
    parser.add_argument("--scorefile", required=True, help="PGS Catalog score file, e.g. data/pgs/PGS000027_hmPOS_GRCh37.txt.gz")
    parser.add_argument("--vcf-dir", required=True, help="Directory containing 1000 Genomes VCF files")
    parser.add_argument("--sample-panel", default=None, help="1000 Genomes sample panel file")
    parser.add_argument("--out", required=True, help="Output CSV path")
    parser.add_argument("--max-variants", type=int, default=None, help="Optional quick-test limit")
    args = parser.parse_args()

    score_df, meta = read_pgs_score(args.scorefile)
    print(f"Loaded score file: {meta.get('pgs_id', 'unknown')} with {len(score_df):,} variants")

    ref = build_reference_distribution(
        score_df=score_df,
        vcf_dir=args.vcf_dir,
        sample_panel=args.sample_panel,
        max_variants=args.max_variants,
    )
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    ref.to_csv(out, index=False)
    print(f"Wrote {out} with {len(ref):,} samples")


if __name__ == "__main__":
    main()
