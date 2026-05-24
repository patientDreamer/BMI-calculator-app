from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from scipy.stats import gaussian_kde, norm
from prs_core import calculate_prs_from_23andme, read_23andme, read_pgs_score, reference_stats

st.set_page_config(page_title="BMI Genetic Risk Explorer", page_icon="🧬", layout="wide")

CUSTOM_CSS = """
<style>
.report-header {
    background: linear-gradient(90deg,#0b7f7a,#0aa39f);
    padding: 28px;
    border-radius: 18px;
    color: white;
}
.card {
    border: 1px solid #e6e8eb;
    border-radius: 16px;
    padding: 18px;
    background: #ffffff;
    box-shadow: 0 1px 8px rgba(0,0,0,0.04);
}
.small-muted {
    color: #65717c;
    font-size: 0.92rem;
}
.metric-label {
    font-size: 0.85rem;
    color:#65717c;
}
.metric-value {
    font-size: 1.55rem;
    font-weight: 700;
    color:#102a43;
}
.warning-box {
    border-left: 5px solid #f5a623;
    background:#fff8e7;
    color: #102a43;
    padding: 12px;
    border-radius: 8px;
}
.good-box {
    border-left: 5px solid #0b7f7a;
    background:#eefaf9;
    color: #102a43;
    padding: 12px;
    border-radius: 8px;
}
</style>
"""
st.markdown(CUSTOM_CSS, unsafe_allow_html=True)

st.markdown(
    """
<div class="report-header">
  <h1>BMI Genetic Risk Explorer</h1>
  <p>Educational polygenic score calculator using PGS Catalog scoring files and public reference distributions.</p>
</div>
""",
    unsafe_allow_html=True,
)


def find_default(paths: list[str]) -> str | None:
    for p in paths:
        if Path(p).exists():
            return p
    return None


PGS_PROFILES = {
    "PGS000027 — GPS_BMI, general BMI score": {
        "pgs_id": "PGS000027",
        "name": "GPS_BMI",
        "ancestry": "General / mainly European development context",
        "score_paths": [
            "data/pgs/PGS000027_hmPOS_GRCh37.txt",
            "data/pgs/PGS000027_hmPOS_GRCh37.txt.gz",
        ],
        "reference_paths": [
            "data/reference/reference_distribution_1000g_BMI_PGS000027.csv",
        ],
    },
    "PGS005102 — O_MetPRS_AFR, African-optimized BMI score": {
        "pgs_id": "PGS005102",
        "name": "O_MetPRS_AFR",
        "ancestry": "African",
        "score_paths": [
            "data/pgs/PGS005102_hmPOS_GRCh37.txt",
            "data/pgs/PGS005102_hmPOS_GRCh37.txt.gz",
        ],
        "reference_paths": [
            "data/reference/reference_distribution_1000g_BMI_PGS005102.csv",
        ],
    },
    "PGS005103 — O_MetPRS_EAS, East Asian-optimized BMI score": {
        "pgs_id": "PGS005103",
        "name": "O_MetPRS_EAS",
        "ancestry": "East Asian",
        "score_paths": [
            "data/pgs/PGS005103_hmPOS_GRCh37.txt",
            "data/pgs/PGS005103_hmPOS_GRCh37.txt.gz",
        ],
        "reference_paths": [
            "data/reference/reference_distribution_1000g_BMI_PGS005103.csv",
        ],
    },
    "PGS005331 — O_MetPRS_EUR, European-optimized BMI score": {
        "pgs_id": "PGS005331",
        "name": "O_MetPRS_EUR",
        "ancestry": "European",
        "score_paths": [
            "data/pgs/PGS005331_hmPOS_GRCh37.txt",
            "data/pgs/PGS005331_hmPOS_GRCh37.txt.gz",
        ],
        "reference_paths": [
            "data/reference/reference_distribution_1000g_BMI_PGS005331.csv",
        ],
    },
    "PGS005332 — O_MetPRS_SAS, South Asian-optimized BMI score": {
        "pgs_id": "PGS005332",
        "name": "O_MetPRS_SAS",
        "ancestry": "South Asian",
        "score_paths": [
            "data/pgs/PGS005332_hmPOS_GRCh37.txt",
            "data/pgs/PGS005332_hmPOS_GRCh37.txt.gz",
        ],
        "reference_paths": [
            "data/reference/reference_distribution_1000g_BMI_PGS005332.csv",
        ],
    },
}


def make_distribution_figure(
    ref_df: pd.DataFrame,
    user_score: float | None = None,
    mode: str = "Both",
    histogram_color: str = "#4C78A8",
    kde_color: str = "#F58518",
    user_line_color: str = "#E45756",
):
    if "score" not in ref_df.columns:
        raise ValueError("Reference distribution CSV must contain a 'score' column.")

    scores = pd.to_numeric(ref_df["score"], errors="coerce").dropna().to_numpy()

    if len(scores) == 0:
        raise ValueError("Reference distribution has no numeric scores.")

    fig = go.Figure()

    show_hist = mode in {"Discrete histogram", "Both"}
    show_kde = mode in {"Continuous KDE", "Both"}

    if show_hist:
        fig.add_trace(
            go.Histogram(
                x=scores,
                histnorm="probability density" if show_kde else "probability",
                nbinsx=60,
                name="Discrete empirical bins",
                opacity=0.65,
                marker=dict(color=histogram_color),
            )
        )

    if show_kde:
        if len(scores) < 3 or np.std(scores) == 0:
            fig.add_annotation(
                text="KDE needs at least 3 non-identical scores.",
                xref="paper",
                yref="paper",
                x=0.5,
                y=0.9,
                showarrow=False,
            )
        else:
            xs = np.linspace(scores.min(), scores.max(), 600)
            kde = gaussian_kde(scores)
            ys = kde(xs)

            fig.add_trace(
                go.Scatter(
                    x=xs,
                    y=ys,
                    mode="lines",
                    name="Continuous KDE estimate",
                    line=dict(color=kde_color, width=3),
                )
            )

    if user_score is not None:
        fig.add_vline(
            x=user_score,
            line_dash="dash",
            line_color=user_line_color,
            annotation_text="User score",
        )

    y_title = "Density" if show_kde else "Probability"

    fig.update_layout(
        title="Reference PRS distribution",
        xaxis_title="PRS score",
        yaxis_title=y_title,
        bargap=0.02,
    )

    return fig


def continuous_reference_stats(raw_score: float, ref_df: pd.DataFrame) -> dict:
    if "score" not in ref_df.columns:
        raise ValueError("Reference distribution CSV must contain a 'score' column.")

    scores = pd.to_numeric(ref_df["score"], errors="coerce").dropna().to_numpy()

    if len(scores) == 0:
        raise ValueError("Reference distribution has no numeric scores.")

    mean = float(np.mean(scores))
    sd = float(np.std(scores, ddof=1)) if len(scores) > 1 else float("nan")

    if not np.isfinite(sd) or sd == 0:
        z = float("nan")
        percentile = float("nan")
    else:
        z = float((raw_score - mean) / sd)
        percentile = float(norm.cdf(z) * 100.0)

    return {
        "mean": mean,
        "sd": sd,
        "percentile": percentile,
        "z_score": z,
        "n_reference": int(len(scores)),
    }


st.sidebar.title("Input files")
st.sidebar.markdown("Use built-in placeholders for UI testing, or upload your own files.")

genotype_file = st.sidebar.file_uploader(
    "1. User genotype file: 23andMe/AncestryDNA-like .txt",
    type=["txt", "tsv", "csv", "gz"],
)

score_upload = st.sidebar.file_uploader(
    "2. Optional custom PGS Catalog score file",
    type=["txt", "tsv", "gz"],
)

ref_upload = st.sidebar.file_uploader(
    "3. Optional reference distribution CSV",
    type=["csv"],
)

st.sidebar.divider()
st.sidebar.subheader("PGS package selection")

selected_profile_name = st.sidebar.selectbox(
    "Choose default BMI PGS package",
    list(PGS_PROFILES.keys()),
    index=0,
    help=(
        "Choose which PGS Catalog BMI score to use when no custom score file is uploaded. "
        "If you upload a custom PGS score file, the uploaded file overrides this selection."
    ),
)

selected_profile = PGS_PROFILES[selected_profile_name]

score_default = find_default(selected_profile["score_paths"])
ref_default = find_default(
    selected_profile["reference_paths"]
    + [
        "data/reference/demo_placeholder_reference.csv",
        "data/reference/PLACE_REFERENCE_DISTRIBUTION_HERE.csv",
    ]
)

st.sidebar.markdown(
    f"""
**Selected package:** `{selected_profile["pgs_id"]}`  
**Score name:** `{selected_profile["name"]}`  
**Ancestry context:** {selected_profile["ancestry"]}
"""
)

st.sidebar.divider()
st.sidebar.subheader("Distribution display")

distribution_mode = st.sidebar.radio(
    "Reference distribution type",
    ["Discrete histogram", "Continuous KDE", "Both"],
    index=2,
    help=(
        "Discrete uses the actual empirical reference samples. "
        "Continuous uses a smoothed KDE curve. "
        "Both is recommended for reports."
    ),
)

percentile_mode = st.sidebar.radio(
    "Percentile calculation",
    ["Empirical percentile", "Continuous normal approximation"],
    index=0,
    help=(
        "Empirical percentile is usually safer. "
        "Continuous normal approximation fits a smooth normal curve to the reference scores."
    ),
)

st.sidebar.markdown("### Distribution colors")

histogram_color = st.sidebar.color_picker(
    "Discrete histogram color",
    "#4C78A8",
)

kde_color = st.sidebar.color_picker(
    "Continuous KDE curve color",
    "#F58518",
)

user_line_color = st.sidebar.color_picker(
    "User score line color",
    "#E45756",
)

st.sidebar.divider()
st.sidebar.subheader("Built-in paths")
st.sidebar.code(
    f"Selected score: {selected_profile['pgs_id']}\n"
    f"Score file found: {score_default if score_default else 'Missing'}\n"
    f"Reference file found: {ref_default if ref_default else 'Missing'}"
)

main_tab, science_tab, reference_tab, advanced_tab, methodology_tab, faq_tab = st.tabs([
    "Summary Report",
    "Scientific Details",
    "Reference Dataset",
    "Advanced Uploads",
    "Methodology",
    "FAQ & Limitations",
])

with main_tab:
    st.subheader("Run BMI PRS calculation")
    st.markdown(
        """
<div class="warning-box">
This tool is for education/research demonstration only. It does not diagnose BMI, obesity, or health status.
BMI is influenced by environment, diet, activity, socioeconomic factors, ancestry, and measurement context.
</div>
""",
        unsafe_allow_html=True,
    )

    col1, col2, col3 = st.columns(3)

    with col1:
        st.markdown(
            """
<div class='card'>
  <div class='metric-label'>Trait</div>
  <div class='metric-value'>BMI</div>
  <div class='small-muted'>Body mass index</div>
</div>
""",
            unsafe_allow_html=True,
        )

    with col2:
        st.markdown(
            f"""
<div class='card'>
  <div class='metric-label'>Selected PGS</div>
  <div class='metric-value'>{selected_profile["pgs_id"]}</div>
  <div class='small-muted'>{selected_profile["name"]}, {selected_profile["ancestry"]}</div>
</div>
""",
            unsafe_allow_html=True,
        )

    with col3:
        ref_status = "Available" if (ref_upload or ref_default) else "Missing"
        st.markdown(
            f"""
<div class='card'>
  <div class='metric-label'>Reference distribution</div>
  <div class='metric-value'>{ref_status}</div>
  <div class='small-muted'>Must match selected PGS package</div>
</div>
""",
            unsafe_allow_html=True,
        )

    run = st.button("Calculate PRS", type="primary")

    if run:
        if genotype_file is None:
            st.error("Please upload a user genotype file first.")
            st.stop()

        score_source = score_upload if score_upload is not None else score_default
        if score_source is None:
            st.error(
                f"Missing selected PGS score file for {selected_profile['pgs_id']}. "
                f"Place the file in data/pgs or upload a custom score file."
            )
            st.stop()

        ref_source = ref_upload if ref_upload is not None else ref_default
        if ref_source is None:
            st.error(
                f"Missing reference distribution CSV for {selected_profile['pgs_id']}. "
                f"Upload one or build it with scripts/build_1000g_reference.py."
            )
            st.stop()

        with st.spinner("Reading files and calculating score..."):
            score_df, meta = read_pgs_score(score_source)
            geno_df = read_23andme(genotype_file)
            result = calculate_prs_from_23andme(geno_df, score_df)
            ref_df = pd.read_csv(ref_source)
            stats = reference_stats(result.raw_score, ref_df)
            cont_stats = continuous_reference_stats(result.raw_score, ref_df)
            display_stats = cont_stats if percentile_mode == "Continuous normal approximation" else stats

        st.success("Calculation complete")

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Raw PRS", f"{result.raw_score:.6g}")
        c2.metric("Reference percentile", f"{display_stats['percentile']:.1f}%")
        c3.metric("Z-score", f"{display_stats['z_score']:.2f}")
        c4.metric("Variant coverage", f"{100 * result.coverage:.2f}%")

        st.caption(
            f"Selected PGS package: {selected_profile['pgs_id']} — {selected_profile['name']}. "
            f"Distribution view: {distribution_mode}. "
            f"Percentile method: {percentile_mode}."
        )

        fig = make_distribution_figure(
            ref_df,
            user_score=result.raw_score,
            mode=distribution_mode,
            histogram_color=histogram_color,
            kde_color=kde_color,
            user_line_color=user_line_color,
        )
        st.plotly_chart(fig, use_container_width=True)

        with st.expander("Compare empirical vs continuous summary statistics"):
            comparison_df = pd.DataFrame(
                [
                    {
                        "method": "Empirical percentile",
                        "percentile": stats["percentile"],
                        "z_score": stats["z_score"],
                        "mean": stats["mean"],
                        "sd": stats["sd"],
                        "n_reference": stats["n_reference"],
                    },
                    {
                        "method": "Continuous normal approximation",
                        "percentile": cont_stats["percentile"],
                        "z_score": cont_stats["z_score"],
                        "mean": cont_stats["mean"],
                        "sd": cont_stats["sd"],
                        "n_reference": cont_stats["n_reference"],
                    },
                ]
            )
            st.dataframe(comparison_df, use_container_width=True)

        st.subheader("Coverage summary")
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "selected_pgs_id": selected_profile["pgs_id"],
                        "selected_pgs_name": selected_profile["name"],
                        "matched_variants": result.matched_variants,
                        "missing_variants": result.missing_variants,
                        "skipped_variants": result.skipped_variants,
                        "coverage": result.coverage,
                        "reference_n": stats["n_reference"],
                    }
                ]
            ),
            use_container_width=True,
        )

        with st.expander("Variant-level contributions"):
            st.dataframe(result.details.head(5000), use_container_width=True)
            st.download_button(
                "Download contribution table",
                result.details.to_csv(index=False),
                "variant_contributions.csv",
            )

with science_tab:
    st.subheader("Score model")

    st.markdown(
        f"""
**Selected PGS ID:** `{selected_profile["pgs_id"]}`  
**Score name:** `{selected_profile["name"]}`  
**Ancestry context:** {selected_profile["ancestry"]}
"""
    )

    if score_default:
        score_df, meta = read_pgs_score(score_default)
        left, right = st.columns(2)

        with left:
            st.json(meta)

        with right:
            st.write("Preview of normalized score file")
            st.dataframe(score_df.head(20), use_container_width=True)
    else:
        st.info(
            f"Place the selected BMI score file for {selected_profile['pgs_id']} in data/pgs "
            f"to preview it here."
        )

with reference_tab:
    st.subheader("Reference dataset")

    st.markdown(
        f"""
**Selected PGS package:** `{selected_profile["pgs_id"]}` — `{selected_profile["name"]}`  
**Expected reference file:** `{selected_profile["reference_paths"][0]}`
"""
    )

    if ref_default:
        ref_df = pd.read_csv(ref_default)
        st.write(f"Loaded reference rows: {len(ref_df):,}")
        st.dataframe(ref_df.head(50), use_container_width=True)

        if "super_pop" in ref_df.columns:
            st.plotly_chart(
                px.histogram(ref_df, x="super_pop", title="Reference super-population counts"),
                use_container_width=True,
            )

        st.plotly_chart(
            make_distribution_figure(
                ref_df,
                mode=distribution_mode,
                histogram_color=histogram_color,
                kde_color=kde_color,
                user_line_color=user_line_color,
            ),
            use_container_width=True,
        )
    else:
        st.info(
            f"No embedded reference distribution found for {selected_profile['pgs_id']}. "
            f"Build it with scripts/build_1000g_reference.py."
        )

with advanced_tab:
    st.subheader("Advanced workflow")

    selected_score_example = selected_profile["score_paths"][0]
    selected_reference_example = selected_profile["reference_paths"][0]

    st.markdown(
        f"""
### Build the reference distribution for the selected PGS package

Current selected package:

```text
{selected_profile["pgs_id"]} — {selected_profile["name"]}
```

Run:

```bash
python scripts/build_1000g_reference.py \\
  --scorefile {selected_score_example} \\
  --vcf-dir data/1000g/vcf \\
  --sample-panel data/1000g/integrated_call_samples_v3.20130502.ALL.panel \\
  --out {selected_reference_example}
```

If your score file is `.txt.gz` instead of `.txt`, change the `--scorefile` path accordingly.

### Build all five reference distributions

```bash
python scripts/build_1000g_reference.py \\
  --scorefile data/pgs/PGS000027_hmPOS_GRCh37.txt \\
  --vcf-dir data/1000g/vcf \\
  --sample-panel data/1000g/integrated_call_samples_v3.20130502.ALL.panel \\
  --out data/reference/reference_distribution_1000g_BMI_PGS000027.csv

python scripts/build_1000g_reference.py \\
  --scorefile data/pgs/PGS005102_hmPOS_GRCh37.txt \\
  --vcf-dir data/1000g/vcf \\
  --sample-panel data/1000g/integrated_call_samples_v3.20130502.ALL.panel \\
  --out data/reference/reference_distribution_1000g_BMI_PGS005102.csv

python scripts/build_1000g_reference.py \\
  --scorefile data/pgs/PGS005103_hmPOS_GRCh37.txt \\
  --vcf-dir data/1000g/vcf \\
  --sample-panel data/1000g/integrated_call_samples_v3.20130502.ALL.panel \\
  --out data/reference/reference_distribution_1000g_BMI_PGS005103.csv

python scripts/build_1000g_reference.py \\
  --scorefile data/pgs/PGS005331_hmPOS_GRCh37.txt \\
  --vcf-dir data/1000g/vcf \\
  --sample-panel data/1000g/integrated_call_samples_v3.20130502.ALL.panel \\
  --out data/reference/reference_distribution_1000g_BMI_PGS005331.csv

python scripts/build_1000g_reference.py \\
  --scorefile data/pgs/PGS005332_hmPOS_GRCh37.txt \\
  --vcf-dir data/1000g/vcf \\
  --sample-panel data/1000g/integrated_call_samples_v3.20130502.ALL.panel \\
  --out data/reference/reference_distribution_1000g_BMI_PGS005332.csv
```

### Run the app

```bash
python -m streamlit run app.py
```
"""
    )

    st.warning(
        "Each selected PGS package should have its own matching reference distribution CSV. "
        "Do not compare a score calculated from one PGS package against another package's reference distribution."
    )

with faq_tab:
    st.subheader("Disclaimer, FAQ & Limitations")

    st.markdown(
        """
<div class="warning-box">
This tool is for educational and research demonstration purposes only. It is not a medical device,
does not diagnose any condition, and should not be used to guide health decisions without consulting
a qualified healthcare professional.
</div>
""",
        unsafe_allow_html=True,
    )

    st.markdown(
        """
### What Is a Polygenic Score?

Your polygenic score for **Body Mass Index (BMI)** is calculated by looking at many small genetic
variants across your DNA and adding up their combined estimated effects on BMI.

Each variant contributes only a tiny amount on its own. The purpose of the score is to summarize
their collective influence into one number.

Your result is then compared against a reference population to estimate where your genetic score
falls relative to others.

A few important things to understand before reading your result:

- This score reflects **genetic predisposition only**.
- It does **not** predict your actual BMI.
- It does **not** tell you whether you will develop any health condition.
- Genetics is only one piece of a much larger picture.
- Lifestyle, diet, physical activity, sleep, stress, environment, socioeconomic factors, and many other
  factors can influence BMI independently of genetics.
"""
    )

    st.markdown("---")


    st.markdown("""
### Tool Interpretation Text
### What Is a Polygenic Score?
Your polygenic score for Body mass index (BMI) is calculated by looking at over one million small 
genetic variants across your DNA and adding up their combined effect on BMI. Each variant 
contributes only a tiny amount on its own — this score captures their collective influence.
Your result is then compared to a large reference population of people with similar genetic ancestry to
give you a sense of where you fall relative to others.
A few important things to understand before you read your result:
- This score reflects genetic predisposition only — it does not predict your actual BMI, and 
does not tell you whether you will develop any health condition.
- Genetics is simply one piece of a much larger picture. Lifestyle, diet, physical activity, sleep, 
stress, environment, and many other factors all shape BMI independently of genetics.
- This is a research-grade tool. It is not a medical device and should not be used as the basis for 
any health decision without consulting a qualified healthcare professional.
### Limitations
We believe it is important to be transparent about what this tool can and cannot do. Please read the 
following before drawing any conclusions from your result.
### 1. This score explains only a fraction of BMI Variation.
Even in the ancestry group with the highest predictive performance, the score explains roughly 18% 
of the variation in BMI across individuals. The remaining 82% is influenced by lifestyle, 
environment, socioeconomic factors, and many other things genetics does not capture
### 2. Polygenic scores are not deterministic
Your score describes a statistical tendency across large populations — it does not predict what will 
happen to you as an individual. Two people with identical scores can have very different BMIs and 
very different health outcomes.
### 3. Ancestry matching is imperfect
Polygenic scores assume a relatively homogeneous genetic background. If you have mixed ancestry, 
or if your ancestry does not match any of the four available scores, your result may be less accurate.
### 4. These scores were not designed for clinical use
This tool is intended for educational and research purposes only. It should not be used to diagnose any
conditional, guide clinical decisions, or replace advice from a qualified medical professional.
### 5. GWAS data remain unequally distributed across ancestries
Despite using ancestry optimized scores, the genome-wide association studies underlying all four 
scores are still predominantly composed of European ancestry participants. This means that effect size
estimates may be less accurate for non-European individuals.
### 6. Your DNA file does not cover all variants
Consumer genotyping platforms like 23andMe do not sequence the entire genome, but rather a subset 
of variants. Some variants included in the score may be missing from your file. Our tool handles this 
by excluding missing variants from the calculation and flagging the proportion of variants 
successfully matched, but this can affect score accuracy nontheless.""")

    st.markdown("---")
    st.markdown(
        """
## How to Interpret Your Result

### What does a high percentile mean?

A high percentile means that the uploaded sample’s BMI polygenic score is higher than that percentage
of people in the selected reference distribution.

For example, if the result is in the 80th percentile, that means the sample’s genetic score is higher than
about 80% of the reference samples.

It does **not** mean:

- the person has a high BMI,
- the person will definitely develop obesity,
- the person has a medical condition,
- or the result should be used for health decisions.

It only means that, based on the selected score model and reference population, the sample has a higher
or lower genetic predisposition relative to that reference group.

### What is the difference between raw PRS, percentile, and z-score?

**Raw PRS** is the direct weighted sum calculated from the genotype file and the PGS score file.

**Percentile** compares the raw score to a reference distribution. This is usually easier for users to
understand.

**Z-score** shows how far the sample is from the reference mean in standard deviation units.

### What is variant coverage?

Variant coverage tells you what percentage of score variants were found and successfully matched in
the uploaded genotype file.

Consumer DNA files from services like 23andMe or AncestryDNA usually do not contain every variant
used in a full polygenic score. Lower coverage can make the result less reliable.
"""
    )

    st.markdown("---")
    st.markdown(
        """
## Distribution Display FAQ

### What is the difference between discrete and continuous distribution display?

The **discrete histogram** shows the actual reference samples grouped into bins.

The **continuous KDE curve** smooths those reference sample scores into a curve for easier visual
reading.

The **Both** option overlays the continuous curve on top of the empirical histogram.

For scientific reporting, the empirical percentile should usually remain the main result. The continuous
curve is best used as a visualization aid.

### What do the color options do?

The sidebar lets you choose separate colors for:

- the discrete histogram,
- the continuous KDE curve,
- and the user-score marker line.

These options only change the visualization. They do not change the calculation.
"""
    )

    st.markdown("---")
    st.markdown(
        """
## Project Purpose

This project is designed to demonstrate how public genetic resources can be combined into an
educational polygenic score calculator.

The basic workflow is:

1. Load a user genotype file from a consumer-style DNA format.
2. Load a public PGS Catalog score file.
3. Match variants between the genotype file and the score file.
4. Count the number of effect alleles carried by the sample.
5. Multiply those counts by published effect weights.
6. Sum the weighted effects into a raw polygenic score.
7. Compare the score against a public reference distribution.
8. Report percentile, z-score, coverage, and limitations.

The goal is not to provide a medical result, but to make the statistical and genetic ideas behind
polygenic scoring easier to understand.
"""
    )

with methodology_tab:
    st.subheader("Methodology")
    st.markdown(
        """
    ### Trait and Score Selection
    ### Why BMI?
    Body mass index (BMI) was selected as the target phenotype for this project for several reasons. BMI 
    is a quantitative, continuously distributed trait robust polygenic architecture, making it well-suited for
    polygenic score analysis. As a non-diagnostic trait, it carries fewer ethical and clinical risks compared 
    to disease-specific outcomes, reducing the potential for psychological harm or misinterpretation of 
    results by users. BMI is also among the most extensively studied complex traits in human genetics, 
    ensuring a well-validated and reproducible evidence base.
    
    ### Score Selection and Rationale
    
    A central limitation of most existing polygenic score tools is their reliance on a single score derived 
    predominantly from European ancestry populations. Polygenic scores do not transfer equally across 
    ancestries due to differences in linkage disequilibrium structure, allele frequencies, and casual 
    variance representation, resulting in systemically lower predictive performance for non-European 
    individuals. To address this directly, this project implements a suite of four ancestry-optimized scores 
    rather than a single universal score.
    All four scores were sourced from the PGS Catalog, an open-access, curated repository of published 
    polygenic scores. The scores selected are:
    
    | PGS ID | Name | Optimized Ancestry |
    |---|---|---|
    | PGS005102 | O_MetPRS_AFR | African |
    | PGS005103 | O_MetPRS_EAS | East Asian |
    | PGS005331 | O_MetPRS_EUR | European |
    | PGS005332 | O_MetPRS_SAS | South Asian |
    
    All four scores were published as part of a single study by Kim MS et al. (Cell Metabolism, 2026), 
    ensuring methodological consistency across the suite. Each score was constructed using LDpred2, a 
    Bayesian polygenic scoring method that accounts for linkage disequilibrium when estimating variant 
    effect sizes, representing a methodological improvement over simpler pruning-and-thresholding 
    approaches.
    The scores incorporate 1,297,046 variants each, capturing genome-wide polygenic signals rather than 
    relying on a limited subset of top GWAS hits. The underlying variance associations were drawn from 
    a large multi-ancestry GWAS of over 8.3 million individuals spanning European, East Asian, African,
    South Asian, Latin American, and South Asian cohorts. Each ancestry-specific score was then 
    optimized by linearly combining multi-ancestry polygenic scores within the relevant ancestry testing 
    population from the UK Biobank.
    """
        )

    st.markdown(
            """
    ### Ancestry Assignment and Score Application
    Users are assigned to the most appropriate ancestry-specific score based on self-reported ancestry. Per
    the PGS Catalog’s own recommendations for this score suite, ancestry-specific scores are prioritized 
    when a match is available. In cases where the user’s ancestry does not correspond to one of the four 
    available scores, the European score (PGS005331) is applied as a default, and this limitation is clearly
    communicated to the user in the output.
    """
    )

    st.markdown("---")
    st.markdown("""
    ### Acknowledged Limitations
    Although this project represents a meaningful step toward ancestry-inclusive polygenic scoring, 
    several limitations remain. The discovery GWAS data remain predominantly European in 
    composition (66.9%). Score training was conducted exclusively in European UK Biobank 
    participants, which may introduce residual ancestry bias in the optimized weights. Additionally, all 
    scores were validated primarily in cohorts of self-reported ancestry, therefore performance may vary 
    for individuals with mixed or underrepresented genetic backgrounds. These limitations are explicitly 
    communicated to users within the tool’s interpretation layer.
    """)






#python -m streamlit run app.py