#!/usr/bin/env bash
#SBATCH --job-name=sample_qc
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --account=pheagles
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Per-sample QC from the ORIGINAL snps VCF, restricted to the samples in
# samples_sex.tsv. Singletons, Ti/Tv etc. are computed relative to that set.
# The input VCF is only read; everything is written to OUTDIR.

set -euo pipefail

# ---- edit per HPC / per run -------------------------------------------
BCFTOOLS="hpc quay.io/biocontainers/bcftools:1.22--h3a4d415_1 bcftools"          # replace with your biocontainer invocation

VCF="hwe_perm_pa001_ps01/wild_perm_filtered.vcf.gz"    # .vcf or .vcf.gz (the ORIGINAL snps vcf)
SEX_TSV="samples_sex.tsv"    # "<id> <M|F>"
SAMPLE_PREFIX=""             # prepended to TSV ids to match VCF sample names
SAMPLE_SUFFIX=""
EXCLUDE_IDS=""               # optional: TSV ids to drop (e.g. "23")
OUTDIR="sample_qc_wild_het_perm_pa001_ps01"
THREADS="${SLURM_CPUS_PER_TASK:-2}"
# ------------------------------------------------------------------------

mkdir -p "${OUTDIR}"

# 1. sample list, checked against the VCF header
awk -v pre="${SAMPLE_PREFIX}" -v suf="${SAMPLE_SUFFIX}" -v ex="${EXCLUDE_IDS}" '
  BEGIN { n = split(ex, e, " "); for (i = 1; i <= n; i++) drop[e[i]] = 1 }
  NF >= 2 && !($1 in drop) { print pre $1 suf }' "${SEX_TSV}" > "${OUTDIR}/keep_samples.txt"

${BCFTOOLS} query -l "${VCF}" | sort > "${OUTDIR}/vcf_samples.txt"
MISSING=$(sort "${OUTDIR}/keep_samples.txt" | comm -23 - "${OUTDIR}/vcf_samples.txt" || true)
if [[ -n "${MISSING}" ]]; then
  echo "ERROR: samples not in the VCF (fix SAMPLE_PREFIX / SAMPLE_SUFFIX):" >&2
  echo "${MISSING}" >&2
  exit 1
fi

# 2. per-sample stats on the wild-only subset
${BCFTOOLS} view --threads "${THREADS}" -S "${OUTDIR}/keep_samples.txt" -Ou "${VCF}" \
  | ${BCFTOOLS} stats -s - > "${OUTDIR}/bcftools_stats.txt"

# 3. tidy table (one row per sample)
grep '^PSC' "${OUTDIR}/bcftools_stats.txt" | awk 'BEGIN {
    OFS = "\t"
    print "sample", "n_ref_hom", "n_nonref_hom", "n_het", "n_ts", "n_tv", "n_indel", "avg_dp", "n_singletons", "n_missing", "tstv", "het_rate", "missing_rate"
  }
  {
    called = $4 + $5 + $6
    tstv = ($8 > 0) ? $7 / $8 : "NA"
    het  = (called > 0) ? $6 / called : "NA"
    miss = (called + $14 > 0) ? $14 / (called + $14) : "NA"
    print $3, $4, $5, $6, $7, $8, $9, $10, $11, $14, tstv, het, miss
  }' > "${OUTDIR}/sample_qc.tsv"

echo "Wrote ${OUTDIR}/sample_qc.tsv ($(($(wc -l < "${OUTDIR}/sample_qc.tsv") - 1)) samples)"
head -n 5 "${OUTDIR}/sample_qc.tsv" | column -t
