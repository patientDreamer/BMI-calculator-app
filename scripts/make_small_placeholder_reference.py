#!/usr/bin/env python3
"""Create a tiny fake reference CSV for UI testing only. Do not use for real analysis."""
from pathlib import Path
import numpy as np
import pandas as pd

rng = np.random.default_rng(42)
out = Path("data/reference/demo_placeholder_reference.csv")
out.parent.mkdir(parents=True, exist_ok=True)

df = pd.DataFrame({
    "sample_id": [f"DEMO_{i:04d}" for i in range(200)],
    "score": rng.normal(0, 1, 200),
    "pop": rng.choice(["CEU", "GBR", "YRI", "CHB", "PEL"], 200),
    "super_pop": rng.choice(["EUR", "AFR", "EAS", "AMR"], 200),
})
df.to_csv(out, index=False)
print(f"Wrote {out}")
