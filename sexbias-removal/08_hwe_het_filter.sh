#!/usr/bin/env bash
#SBATCH --job-name=hwe_het_filter
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --account=pheagles
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Remove sites with excess heterozygosity from the ORIGINAL snps VCF, restricted
# to the samples in samples_sex.tsv (wild birds). The input VCF is only read.
#
#   Filter A: excess heterozygosity (HWE, one-sided) across all kept birds.
#   Filter B: excess heterozygosity in FEMALES only, with females more
#             heterozygous than males at that site. This is the signature of
#             W-derived reads mapping onto a Z or autosomal copy.
#   Control : the mirror-image test in MALES (same thresholds). If the W idea
#             is right, B should flag many more sites than this control.
#
# Output: OUTDIR/wild_hwe_filtered.vcf.gz (wild samples only), plus a per-site
# table of every test so you can inspect or change thresholds without rerunning
# the heavy steps.

set -euo pipefail

# ---- edit per HPC / per run -------------------------------------------
BCFTOOLS="hpc quay.io/biocontainers/bcftools:1.22--h3a4d415_1 bcftools"          # replace with your biocontainer invocation

VCF="../snps.vcf"    # .vcf or .vcf.gz (the ORIGINAL snps vcf)
SEX_TSV="samples_sex.tsv"    # "<id> <M|F>"
SAMPLE_PREFIX=""             # prepended to TSV ids to match VCF sample names
SAMPLE_SUFFIX=""
EXCLUDE_IDS=""               # optional: TSV ids to drop (e.g. "23")
EXCLUDE_CONTIGS=""           # optional: space separated contigs to drop (e.g. the Z)

FILTER_A="yes"               # yes/no
FILTER_B="yes"               # yes/no
P_ALL=0.001                  # filter A: remove if ExcHet p < P_ALL (all birds)
P_SEX=0.05                   # filter B and control: remove if ExcHet p < P_SEX (one sex)
OUTDIR="hwe_filter_pa001_ps05"
THREADS="${SLURM_CPUS_PER_TASK:-2}"
# ------------------------------------------------------------------------

mkdir -p "${OUTDIR}"

# 1. sample lists (VCF-style names), checked against the VCF header
awk -v pre="${SAMPLE_PREFIX}" -v suf="${SAMPLE_SUFFIX}" -v ex="${EXCLUDE_IDS}" -v od="${OUTDIR}" '
  BEGIN { n = split(ex, e, " "); for (i = 1; i <= n; i++) drop[e[i]] = 1 }
  NF >= 2 && !($1 in drop) {
    s = toupper(substr($2, 1, 1))
    print pre $1 suf > od "/keep.txt"
    if (s == "F") print pre $1 suf > od "/females.txt"
    else if (s == "M") print pre $1 suf > od "/males.txt"
  }' "${SEX_TSV}"

${BCFTOOLS} query -l "${VCF}" | sort > "${OUTDIR}/vcf_samples.txt"
MISSING=$(sort "${OUTDIR}/keep.txt" | comm -23 - "${OUTDIR}/vcf_samples.txt" || true)
if [[ -n "${MISSING}" ]]; then
  echo "ERROR: samples not in the VCF (fix SAMPLE_PREFIX / SAMPLE_SUFFIX):" >&2
  echo "${MISSING}" >&2
  exit 1
fi
echo "Kept: $(wc -l < "${OUTDIR}/keep.txt")  Females: $(wc -l < "${OUTDIR}/females.txt")  Males: $(wc -l < "${OUTDIR}/males.txt")"

# 2. wild-only working copy (optionally without some contigs)
TARGET_ARGS=""
if [[ -n "${EXCLUDE_CONTIGS}" ]]; then
  TARGET_ARGS="-t ^$(echo ${EXCLUDE_CONTIGS} | tr ' ' ',')"
fi
${BCFTOOLS} view --threads "${THREADS}" -S "${OUTDIR}/keep.txt" ${TARGET_ARGS} \
  -Oz -o "${OUTDIR}/wild.vcf.gz" "${VCF}"
${BCFTOOLS} index -f "${OUTDIR}/wild.vcf.gz"
echo "Sites in wild working copy: $(${BCFTOOLS} index -n "${OUTDIR}/wild.vcf.gz")"

# 3. per-site tag tables: all birds, females only, males only
tag_table () {   # $1 = output tsv, $2 = optional sample file
  local sargs=""
  if [[ -n "${2:-}" ]]; then sargs="-S $2"; fi
  ${BCFTOOLS} view ${sargs} -Ou "${OUTDIR}/wild.vcf.gz" \
    | ${BCFTOOLS} +fill-tags -Ou -- -t NS,AC_Het,ExcHet \
    | ${BCFTOOLS} query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/NS\t%INFO/AC_Het\t%INFO/ExcHet\n' > "$1"
}
tag_table "${OUTDIR}/tags_all.tsv"
tag_table "${OUTDIR}/tags_F.tsv" "${OUTDIR}/females.txt"
tag_table "${OUTDIR}/tags_M.tsv" "${OUTDIR}/males.txt"

NA=$(wc -l < "${OUTDIR}/tags_all.tsv"); NF_=$(wc -l < "${OUTDIR}/tags_F.tsv"); NM=$(wc -l < "${OUTDIR}/tags_M.tsv")
if [[ "${NA}" != "${NF_}" || "${NA}" != "${NM}" ]]; then
  echo "ERROR: tag tables have different row counts (${NA} / ${NF_} / ${NM})" >&2
  exit 1
fi

# 4. per-site table with all three tests
paste "${OUTDIR}/tags_all.tsv" \
      <(cut -f5-7 "${OUTDIR}/tags_F.tsv") \
      <(cut -f5-7 "${OUTDIR}/tags_M.tsv") \
  | awk -v pa="${P_ALL}" -v ps="${P_SEX}" -v fa="${FILTER_A}" -v fb="${FILTER_B}" '
      BEGIN {
        OFS = "\t"
        print "CHROM", "POS", "REF", "ALT", "het_all", "het_F", "het_M", "exchet_all", "exchet_F", "exchet_M", "flag_A", "flag_B", "flag_ctrlM", "remove"
      }
      function num(v) { return (v == "." || v == "") ? -1 : v + 0 }
      {
        hall = ($5 > 0 && $6 != ".") ? $6 / $5 : "NA"
        hf   = ($8 > 0 && $9 != ".") ? $9 / $8 : "NA"
        hm   = ($11 > 0 && $12 != ".") ? $12 / $11 : "NA"
        ea = num($7); ef = num($10); em = num($13)
        A = (ea >= 0 && ea < pa) ? 1 : 0
        B = (ef >= 0 && ef < ps && hf != "NA" && hm != "NA" && hf > hm) ? 1 : 0
        C = (em >= 0 && em < ps && hf != "NA" && hm != "NA" && hm > hf) ? 1 : 0
        rm = ((fa == "yes" && A) || (fb == "yes" && B)) ? 1 : 0
        print $1, $2, $3, $4, hall, hf, hm, $7, $10, $13, A, B, C, rm
      }' > "${OUTDIR}/site_tests.tsv"

# 5. remove flagged sites from the wild working copy
awk 'NR > 1 && $14 == 1 { print $1 "\t" $2 }' "${OUTDIR}/site_tests.tsv" > "${OUTDIR}/remove_sites.tsv"
if [[ -s "${OUTDIR}/remove_sites.tsv" ]]; then
  ${BCFTOOLS} view --threads "${THREADS}" -T "^${OUTDIR}/remove_sites.tsv" \
    -Oz -o "${OUTDIR}/wild_hwe_filtered.vcf.gz" "${OUTDIR}/wild.vcf.gz"
else
  cp "${OUTDIR}/wild.vcf.gz" "${OUTDIR}/wild_hwe_filtered.vcf.gz"
fi
${BCFTOOLS} index -f "${OUTDIR}/wild_hwe_filtered.vcf.gz"

# 6. report
echo "==== summary ===="
awk 'NR > 1 { n++; a += $11; b += $12; c += $13; r += $14; ab += ($11 && $12) }
     END { printf "sites tested: %d\nflag A (excess het, all birds): %d\nflag B (excess het, females, F>M): %d\ncontrol (excess het, males, M>F): %d\nA and B: %d\nremoved total: %d (%.2f%%)\n", n, a, b, c, ab, r, 100 * r / n }' \
    "${OUTDIR}/site_tests.tsv"
echo "Sites left in ${OUTDIR}/wild_hwe_filtered.vcf.gz: $(${BCFTOOLS} index -n "${OUTDIR}/wild_hwe_filtered.vcf.gz")"

# Ti/Tv of flagged-B sites vs all sites (errors and paralog artefacts shift Ti/Tv)
awk 'function ts(r, a) { return ((r == "A" && a == "G") || (r == "G" && a == "A") || (r == "C" && a == "T") || (r == "T" && a == "C")) }
     NR > 1 { if (ts($3, $4)) { at++ } else { av++ }
              if ($12 == 1) { if (ts($3, $4)) { bt++ } else { bv++ } } }
     END { printf "Ti/Tv all sites: %.3f   Ti/Tv flag-B sites: %.3f\n", (av > 0 ? at / av : 0), (bv > 0 ? bt / bv : 0) }' \
    "${OUTDIR}/site_tests.tsv"

echo "Flagged-B sites per contig (top 15):"
awk 'NR > 1 { tot[$1]++; if ($12 == 1) fb[$1]++; if ($13 == 1) fm[$1]++ }
     END { OFS = "\t"; for (c in tot) print c, tot[c], fb[c] + 0, fm[c] + 0, (fb[c] + 0) / tot[c] }' \
    "${OUTDIR}/site_tests.tsv" | sort -k5,5gr | head -n 15 \
  | awk 'BEGIN { print "contig\tn_sites\tflag_B\tctrl_M\tfrac_B" } { print }' \
  | tee "${OUTDIR}/flagB_per_contig_top15.txt"

echo "Done. Next: set VCF=${OUTDIR}/wild_hwe_filtered.vcf.gz in 05_sample_qc.sh"
