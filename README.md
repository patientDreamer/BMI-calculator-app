# BMI Genetic Risk Explorer

An educational Streamlit app for calculating a BMI polygenic score using a PGS Catalog score file and comparing the result against a public reference distribution, ideally generated from 1000 Genomes Phase 3.

This project is designed for an accuracy-first student/research demo. It is **not** a medical diagnosis tool.

## Project structure

```text
bmi_prs_project_placeholder/
├── app.py
├── prs_core.py
├── vcf_reference.py
├── requirements.txt
├── README.md
├── scripts/
│   ├── download_public_files.sh
│   ├── build_1000g_reference.py
│   └── make_small_placeholder_reference.py
├── data/
│   ├── pgs/
│   │   └── PLACE_SCORE_FILE_HERE.txt
│   ├── 1000g/
│   │   ├── PLACE_PANEL_FILE_HERE.panel
│   │   └── vcf/
│   │       └── .gitkeep
│   └── reference/
│       └── PLACE_REFERENCE_DISTRIBUTION_HERE.csv
└── examples/
    └── demo_23andme_placeholder.txt
```

## Required public files for the real BMI version

### 1. BMI PGS Catalog score file

Recommended file:

```text
data/pgs/PGS000027_hmPOS_GRCh37.txt.gz
```

Download command:

```bash
mkdir -p data/pgs
curl -L -o data/pgs/PGS000027_hmPOS_GRCh37.txt.gz \
  https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000027/ScoringFiles/Harmonized/PGS000027_hmPOS_GRCh37.txt.gz
```

You may also use an uncompressed file:

```text
data/pgs/PGS000027_hmPOS_GRCh37.txt
```

### 2. 1000 Genomes sample panel

```bash
mkdir -p data/1000g
curl -L -o data/1000g/integrated_call_samples_v3.20130502.ALL.panel \
  https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
```

### 3. 1000 Genomes Phase 3 VCF files

These are large. Download chromosomes 1–22 plus `.tbi` indexes:

```bash
mkdir -p data/1000g/vcf
BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"

for chr in {1..22}; do
  curl -L -o "data/1000g/vcf/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz" \
    "${BASE}/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
  curl -L -o "data/1000g/vcf/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi" \
    "${BASE}/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi"
done
```

Or run the helper script:

```bash
bash scripts/download_public_files.sh
```

## Install and run

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python3.12 -m pip install -r requirements.txt
python3.12 -m streamlit run app.py
```

Open:

```text
https://jjlzjbmi.streamlit.app
```

## Build the 1000 Genomes BMI reference distribution

After downloading the PGS file, sample panel, and VCF files, run:

```bash
python3.12 scripts/build_1000g_reference.py \
  --scorefile data/pgs/PGS000027_hmPOS_GRCh37.txt.gz \
  --vcf-dir data/1000g/vcf \
  --sample-panel data/1000g/integrated_call_samples_v3.20130502.ALL.panel \
  --out data/reference/reference_distribution_1000g_BMI_PGS000027.csv
```

For a quick test only, limit the number of variants:

```bash
python3.12 scripts/build_1000g_reference.py \
  --scorefile data/pgs/PGS000027_hmPOS_GRCh37.txt.gz \
  --vcf-dir data/1000g/vcf \
  --sample-panel data/1000g/integrated_call_samples_v3.20130502.ALL.panel \
  --out data/reference/reference_distribution_1000g_BMI_PGS000027_TEST.csv \
  --max-variants 1000
```

## Use placeholder demo reference

For UI testing without downloading 1000 Genomes:

```bash
python3.12 scripts/make_small_placeholder_reference.py
python3.12 -m streamlit run app.py
```

This generates:

```text
data/reference/demo_placeholder_reference.csv
```

Do not use this placeholder CSV for real analysis.

## Online deployment recommendation

For a public website, do not make every user download or process 1000 Genomes data. Instead:

1. Build `reference_distribution_1000g_BMI_PGS000027.csv` offline once.
2. Include the CSV in the app repository or private storage.
3. Let users upload only their genotype file and optionally a custom PGS score file.
4. Delete uploaded files immediately after calculation and do not store genetic data.

## Privacy and safety

Genetic data is extremely sensitive. This app should be presented as an educational demonstration only. Avoid storing user-uploaded genotype files. Do not make medical claims.
