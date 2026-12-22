#!/usr/bin/env bash
#SBATCH --job-name=sex_fst_obs
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --account=pheagles
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Windowed Weir & Cockerham Fst between males and females.
# Reads the VCF only; nothing in the input files is modified.

set -euo pipefail

mkdir -p logs

# ---- edit per HPC / per run -------------------------------------------
VCFTOOLS="hpc biocontainers/vcftools:v0.1.16-1-deb_cv1 vcftools"          # replace with your biocontainer invocation
BCFTOOLS="hpc quay.io/biocontainers/bcftools:1.22--h3a4d415_1 bcftools"          # replace with your biocontainer invocation

VCF="pe_popgen/data/wild_perm_filtered_pa001_ps01.vcf.gz"    # .vcf or .vcf.gz
SEX_TSV="samples_sex.tsv"    # "<id> <M|F>", whitespace separated
SAMPLE_PREFIX=""             # prepended to TSV ids to match VCF sample names
SAMPLE_SUFFIX=""             # appended to TSV ids
EXCLUDE_IDS="23"             # space separated TSV ids to drop (e.g. the Leyte/Samar bird); "" for none

WIN=100000                   # window size (bp)
STEP=50000                   # window step (bp)
MAF=0.05
MAX_MISSING=0.9              # vcftools: 1 = no missing allowed
OUTDIR="sex_fst_wild_perm_filtered_pa001_ps01"
# ------------------------------------------------------------------------

mkdir -p "${OUTDIR}"

if [[ "${VCF}" == *.gz ]]; then VCF_FLAG="--gzvcf"; else VCF_FLAG="--vcf"; fi

# 1. sample lists (VCF-style names)
awk -v pre="${SAMPLE_PREFIX}" -v suf="${SAMPLE_SUFFIX}" -v ex="${EXCLUDE_IDS}" '
  BEGIN { n = split(ex, e, " "); for (i = 1; i <= n; i++) drop[e[i]] = 1 }
  NF >= 2 && !($1 in drop) {
    s = toupper(substr($2, 1, 1))
    if (s == "M") print pre $1 suf > "'"${OUTDIR}"'/males.txt"
    else if (s == "F") print pre $1 suf > "'"${OUTDIR}"'/females.txt"
  }' "${SEX_TSV}"

cat "${OUTDIR}/males.txt" "${OUTDIR}/females.txt" > "${OUTDIR}/keep.txt"

# 2. make sure every sample is actually in the VCF
${BCFTOOLS} query -l "${VCF}" | sort > "${OUTDIR}/vcf_samples.txt"
sort "${OUTDIR}/keep.txt" > "${OUTDIR}/keep.sorted.txt"
MISSING=$(comm -23 "${OUTDIR}/keep.sorted.txt" "${OUTDIR}/vcf_samples.txt" || true)
if [[ -n "${MISSING}" ]]; then
  echo "ERROR: these samples are not in the VCF (fix SAMPLE_PREFIX / SAMPLE_SUFFIX):" >&2
  echo "${MISSING}" >&2
  exit 1
fi
echo "Males: $(wc -l < "${OUTDIR}/males.txt")  Females: $(wc -l < "${OUTDIR}/females.txt")"

COMMON="${VCF_FLAG} ${VCF} --keep ${OUTDIR}/keep.txt --maf ${MAF} --max-missing ${MAX_MISSING} --remove-indels"

# 3. windowed Fst (WEIGHTED_FST = ratio of sums, the preferred estimate)
${VCFTOOLS} ${COMMON} \
  --weir-fst-pop "${OUTDIR}/males.txt" \
  --weir-fst-pop "${OUTDIR}/females.txt" \
  --fst-window-size "${WIN}" --fst-window-step "${STEP}" \
  --out "${OUTDIR}/obs_win${WIN}"

# 4. per-SNP Fst (for a Manhattan-style plot)
${VCFTOOLS} ${COMMON} \
  --weir-fst-pop "${OUTDIR}/males.txt" \
  --weir-fst-pop "${OUTDIR}/females.txt" \
  --out "${OUTDIR}/obs_snp"

echo "Done. Main output: ${OUTDIR}/obs_win${WIN}.windowed.weir.fst"
