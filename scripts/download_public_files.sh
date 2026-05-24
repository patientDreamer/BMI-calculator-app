#!/usr/bin/env bash
set -euo pipefail

# Run this from the project root.
# It downloads the BMI PGS score file and the 1000 Genomes Phase 3 panel + autosome VCF files.

mkdir -p data/pgs data/1000g/vcf

# BMI PGS Catalog score file: PGS000027, harmonized GRCh37/hg19
curl -L -o data/pgs/PGS000027_hmPOS_GRCh37.txt.gz \
  https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000027/ScoringFiles/Harmonized/PGS000027_hmPOS_GRCh37.txt.gz

# Optional checksum
curl -L -o data/pgs/PGS000027_hmPOS_GRCh37.txt.gz.md5 \
  https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000027/ScoringFiles/Harmonized/PGS000027_hmPOS_GRCh37.txt.gz.md5

# 1000 Genomes sample panel
curl -L -o data/1000g/integrated_call_samples_v3.20130502.ALL.panel \
  https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel

# 1000 Genomes Phase 3 autosome VCFs + indexes
BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"
for chr in {1..22}; do
  curl -L -o "data/1000g/vcf/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz" \
    "${BASE}/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
  curl -L -o "data/1000g/vcf/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi" \
    "${BASE}/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi"
done
