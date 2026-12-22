#!/usr/bin/env bash
#SBATCH --job-name=count_arms
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --account=pheagles
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# How many SNPs were removed by each arm / filter, and how many were retained.
# "Removed" is taken from the two VCFs themselves (sites in PRE but not in POST),
# then each removed site is labelled with the arm that flagged it.
# Nothing is modified; everything is written to OUTDIR.

set -euo pipefail

# ---- edit per run -------------------------------------------------------
BCFTOOLS="hpc quay.io/biocontainers/bcftools:1.22--h3a4d415_1 bcftools"                                           # replace with your biocontainer invocation

PRE_VCF="hwe_filter_pa001_ps01/wild.vcf.gz"                   # before filtering (wild birds only)
POST_VCF="hwe_perm_pa001_ps01/wild_perm_filtered.vcf.gz"      # after filtering
PERM_DIR="hwe_perm_pa001_ps01"                                # folder with perm_summary.tsv etc.
FDR_TARGET=0.05                                               # same value used in the filtering run
OUTDIR="arm_counts"
# ------------------------------------------------------------------------

mkdir -p "${OUTDIR}"
export LC_ALL=C

for f in "${PERM_DIR}/perm_summary.tsv" "${PERM_DIR}/site_p_le_0.01.tsv" "${PERM_DIR}/remove_sites_perm.tsv"; do
  if [[ ! -e "${f}" ]]; then echo "ERROR: ${f} not found" >&2; exit 1; fi
done

# 1. site positions before and after, and what actually disappeared
${BCFTOOLS} query -f '%CHROM\t%POS\n' "${PRE_VCF}"  | sort > "${OUTDIR}/pre_pos.tsv"
${BCFTOOLS} query -f '%CHROM\t%POS\n' "${POST_VCF}" | sort > "${OUTDIR}/post_pos.tsv"
N_PRE=$(wc -l < "${OUTDIR}/pre_pos.tsv")
N_POST=$(wc -l < "${OUTDIR}/post_pos.tsv")

comm -23 "${OUTDIR}/pre_pos.tsv" "${OUTDIR}/post_pos.tsv" > "${OUTDIR}/removed_actual.tsv"
if [[ -n "$(comm -13 "${OUTDIR}/pre_pos.tsv" "${OUTDIR}/post_pos.tsv" | head -n 1)" ]]; then
  echo "ERROR: POST_VCF contains sites that are not in PRE_VCF" >&2
  exit 1
fi
N_REMOVED=$(wc -l < "${OUTDIR}/removed_actual.tsv")

# 2. cutoff chosen for each arm (most permissive p_cut with observed > 0 and est_FDR <= FDR_TARGET)
read -r T_F T_M < <(awk -v f="${FDR_TARGET}" 'BEGIN { FS = "\t"; tf = -1; tm = -1 }
  NR > 1 && $3 > 0 && $6 <= f {
    if ($1 == "F" && $2 + 0 > tf) tf = $2 + 0
    if ($1 == "M" && $2 + 0 > tm) tm = $2 + 0
  }
  END { print tf, tm }' "${PERM_DIR}/perm_summary.tsv")
echo "Chosen cutoffs: female arm p <= ${T_F}   male arm p <= ${T_M}   (-1 = no cutoff passed)"

# 3. arm label for every permutation-removed site (female arm if the female-excess p is below its cutoff)
awk -v tf="${T_F}" -v tm="${T_M}" 'BEGIN { FS = OFS = "\t" }
  NR > 1 && $9 == 1 { print $1, $2, ($7 + 0 <= tf + 0) ? "F" : "M" }' \
  "${PERM_DIR}/site_p_le_0.01.tsv" > "${OUTDIR}/perm_sites_arm.tsv"

# filter A list (may be missing or empty if filter A was off)
A_FILE="${PERM_DIR}/remove_sites_A.tsv"
if [[ ! -e "${A_FILE}" ]]; then : > "${OUTDIR}/remove_sites_A.tsv"; A_FILE="${OUTDIR}/remove_sites_A.tsv"; fi

# 4. label every removed site
awk 'BEGIN { FS = OFS = "\t" }
  FILENAME == ARGV[1] { perm[$1 SUBSEP $2] = 1; next }
  FILENAME == ARGV[2] { arm[$1 SUBSEP $2] = $3; next }
  FILENAME == ARGV[3] { a[$1 SUBSEP $2] = 1; next }
  {
    k = $1 SUBSEP $2
    inperm = (k in perm); ina = (k in a); ar = (k in arm) ? arm[k] : ""
    if (inperm && ar == "")      reason = "permutation filter, arm unlabelled"
    else if (inperm && !ina)     reason = ar " arm only"
    else if (inperm && ina)      reason = ar " arm + filter A"
    else if (ina)                reason = "filter A only"
    else                         reason = "unexplained"
    print $1, $2, reason
  }' "${PERM_DIR}/remove_sites_perm.tsv" "${OUTDIR}/perm_sites_arm.tsv" "${A_FILE}" \
     "${OUTDIR}/removed_actual.tsv" > "${OUTDIR}/removed_annotated.tsv"

# 5. summary
{
  echo "==== SNPs before and after filtering ===="
  echo "before (PRE_VCF):   ${N_PRE}"
  echo "after  (POST_VCF):  ${N_POST}"
  echo "removed:            ${N_REMOVED}"
  echo
  echo "==== removed sites, by what flagged them ===="
  awk -v n="${N_PRE}" 'BEGIN { FS = "\t" } { c[$3]++ }
    END { for (r in c) printf "%-38s %10d  %6.3f%% of sites before\n", r, c[r], 100 * c[r] / n }' \
    "${OUTDIR}/removed_annotated.tsv" | sort
  echo
  echo "==== totals per arm / filter (a site flagged by both counts in both) ===="
  awk -v n="${N_PRE}" 'BEGIN { FS = "\t" }
    $3 ~ /^F arm/   { f++ }
    $3 ~ /^M arm/   { m++ }
    $3 ~ /filter A/ { a++ }
    END {
      printf "female arm:         %10d  %6.3f%%\n", f, 100 * f / n
      printf "male arm:           %10d  %6.3f%%\n", m, 100 * m / n
      printf "filter A:           %10d  %6.3f%%\n", a, 100 * a / n
    }' "${OUTDIR}/removed_annotated.tsv"
  echo
  echo "==== consistency checks ===="
  cat "${PERM_DIR}/remove_sites_perm.tsv" "${A_FILE}" | sort -u > "${OUTDIR}/listed_sites.tsv"
  echo "sites on the removal lists:                       $(wc -l < "${OUTDIR}/listed_sites.tsv")"
  echo "sites actually missing from POST_VCF:             ${N_REMOVED}"
  echo "listed but not in PRE_VCF (should be 0):          $(comm -23 "${OUTDIR}/listed_sites.tsv" "${OUTDIR}/pre_pos.tsv" | wc -l)"
  echo "listed but still in POST_VCF (should be 0):       $(comm -12 "${OUTDIR}/listed_sites.tsv" "${OUTDIR}/post_pos.tsv" | wc -l)"
  echo "removed but not on any list (should be 0):        $(awk -F'\t' '$3 == "unexplained"' "${OUTDIR}/removed_annotated.tsv" | wc -l)"
  echo "permutation sites without an arm label (want 0):  $(awk -F'\t' '$3 ~ /unlabelled/' "${OUTDIR}/removed_annotated.tsv" | wc -l)"
} | tee "${OUTDIR}/arm_counts_summary.txt"

echo
echo "Per-site table: ${OUTDIR}/removed_annotated.tsv   Summary: ${OUTDIR}/arm_counts_summary.txt"