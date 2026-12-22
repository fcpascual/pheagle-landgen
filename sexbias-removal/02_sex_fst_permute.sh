#!/usr/bin/env bash
#SBATCH --job-name=sex_fst_perm
#SBATCH --array=1-100
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --account=pheagles
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Null distribution: shuffle the sex labels (keeping 15 F / 20 M style counts),
# recompute windowed Fst. Run 01_sex_fst_observed.sh first (it makes keep.txt etc).
# Settings below must match script 01.

set -euo pipefail

# ---- edit per HPC / per run -------------------------------------------
VCFTOOLS="hpc biocontainers/vcftools:v0.1.16-1-deb_cv1 vcftools"          # replace with your biocontainer invocation

VCF="../snps.vcf"
WIN=100000
STEP=50000
MAF=0.05
MAX_MISSING=0.9
OUTDIR="sex_fst"
# ------------------------------------------------------------------------

TASK="${SLURM_ARRAY_TASK_ID:-1}"
PDIR="${OUTDIR}/perm"
mkdir -p "${PDIR}"

if [[ "${VCF}" == *.gz ]]; then VCF_FLAG="--gzvcf"; else VCF_FLAG="--vcf"; fi

# build a shuffled label assignment: same sample set, same group sizes
NM=$(wc -l < "${OUTDIR}/males.txt")
cat "${OUTDIR}/keep.txt" | awk -v seed="${TASK}" -v nm="${NM}" '
  BEGIN { srand(seed) }
  { id[NR] = $1 }
  END {
    n = NR
    for (i = n; i > 1; i--) {            # Fisher-Yates shuffle
      j = int(rand() * i) + 1
      t = id[i]; id[i] = id[j]; id[j] = t
    }
    for (i = 1; i <= n; i++) {
      if (i <= nm) print id[i] > "'"${PDIR}"'/perm_'"${TASK}"'_A.txt"
      else         print id[i] > "'"${PDIR}"'/perm_'"${TASK}"'_B.txt"
    }
  }'

${VCFTOOLS} ${VCF_FLAG} "${VCF}" \
  --keep "${OUTDIR}/keep.txt" --maf "${MAF}" --max-missing "${MAX_MISSING}" --remove-indels \
  --weir-fst-pop "${PDIR}/perm_${TASK}_A.txt" \
  --weir-fst-pop "${PDIR}/perm_${TASK}_B.txt" \
  --fst-window-size "${WIN}" --fst-window-step "${STEP}" \
  --out "${PDIR}/perm_${TASK}"

# keep disk use down: only the windowed table is needed
rm -f "${PDIR}/perm_${TASK}_A.txt" "${PDIR}/perm_${TASK}_B.txt" "${PDIR}/perm_${TASK}.log"
