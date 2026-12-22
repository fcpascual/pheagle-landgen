#!/usr/bin/env bash
#SBATCH --job-name=sex_het_perm
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --account=pheagles
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Permutation-based replacement for the hand-picked P_SEX in 07_hwe_het_filter.sh.
#
# For every site: one-sided Fisher exact p-value for "more heterozygous
# females than males" (female arm) and the mirror image (male arm).
# The sex labels are then shuffled NPERM times (same group sizes) and the same
# counts are made. For each cutoff t:
#     expected false hits = mean count over shuffles
#     FDR(t)              = expected false hits / observed hits
# The cutoff used is the most permissive t whose FDR is <= FDR_TARGET.
# If no cutoff gets there, nothing is removed for that arm.
#
# Needs the OUTPUT FOLDER of 08_hwe_het_filter.sh (wild.vcf.gz, females.txt,
# males.txt, site_tests.tsv). Input files are only read.

set -euo pipefail

# ---- edit per HPC / per run -------------------------------------------
BCFTOOLS="hpc quay.io/biocontainers/bcftools:1.22--h3a4d415_1 bcftools"          # replace with your biocontainer invocation
PYTHON="python3"             # needs numpy

INDIR="hwe_filter_pa001_ps01"           # output folder of 07_hwe_het_filter.sh
OUTDIR="hwe_perm_pa001_ps01"

NPERM=1000                   # label shuffles
FDR_TARGET=0.05              # accepted share of false hits among removed sites
ARMS="F M"                   # which arms to remove when significant: "F", "M" or "F M"
SEED=1

FILTER_A="yes"               # also drop overall excess-het sites (ExcHet, all birds)
P_ALL=0.001                  # filter A threshold (standard, kept as a fixed cleaning step)
THREADS="${SLURM_CPUS_PER_TASK:-2}"
# ------------------------------------------------------------------------

mkdir -p "${OUTDIR}"
for f in wild.vcf.gz females.txt males.txt site_tests.tsv; do
  if [[ ! -e "${INDIR}/${f}" ]]; then
    echo "ERROR: ${INDIR}/${f} not found. Run 07_hwe_het_filter.sh first or fix INDIR." >&2
    exit 1
  fi
done

export OMP_NUM_THREADS="${THREADS}" OPENBLAS_NUM_THREADS="${THREADS}"

# 1. permutation test (genotypes are read once, then shuffled in memory)
${PYTHON} - "${BCFTOOLS}" "${INDIR}/wild.vcf.gz" "${INDIR}/females.txt" "${INDIR}/males.txt" \
            "${OUTDIR}" "${NPERM}" "${FDR_TARGET}" "${ARMS}" "${SEED}" << 'PYEOF'
import sys, shlex, subprocess, math
import numpy as np

bcftools, vcf, fem_file, mal_file, outdir, nperm, fdr, arms, seed = sys.argv[1:10]
nperm = int(nperm); fdr = float(fdr); arms = arms.split(); seed = int(seed)

def read_list(p):
    return [l.strip() for l in open(p) if l.strip()]

bc = shlex.split(bcftools)
samples = subprocess.run(bc + ["query", "-l", vcf], capture_output=True, text=True, check=True).stdout.split()
fem = set(read_list(fem_file)); mal = set(read_list(mal_file))
isF = np.array([s in fem for s in samples]); isM = np.array([s in mal for s in samples])
if not np.all(isF | isM):
    sys.exit("ERROR: some VCF samples are in neither females.txt nor males.txt")
nS = len(samples); nF_s = int(isF.sum()); nM_s = int(isM.sum())
print("Samples: %d (%d F, %d M)" % (nS, nF_s, nM_s), flush=True)

# ---- genotypes -> het / called matrices -------------------------------
gtmap = {}
def hc(g):
    r = gtmap.get(g)
    if r is None:
        a = g.replace("|", "/").split("/")
        called = all(x != "." for x in a)
        het = 1 if (called and len(a) >= 2 and len(set(a)) > 1) else 0
        r = (het, 1 if called else 0)
        gtmap[g] = r
    return r

proc = subprocess.Popen(bc + ["query", "-f", "%CHROM\t%POS[\t%GT]\n", vcf], stdout=subprocess.PIPE, text=True)
chrom = []; pos = []; Hc = []; Cc = []; bufH = []; bufC = []
for line in proc.stdout:
    f = line.rstrip("\n").split("\t")
    chrom.append(f[0]); pos.append(f[1])
    r = [hc(g) for g in f[2:]]
    bufH.append([x[0] for x in r]); bufC.append([x[1] for x in r])
    if len(bufH) >= 100000:
        Hc.append(np.array(bufH, dtype=np.float32)); Cc.append(np.array(bufC, dtype=np.float32))
        bufH = []; bufC = []
if bufH:
    Hc.append(np.array(bufH, dtype=np.float32)); Cc.append(np.array(bufC, dtype=np.float32))
if proc.wait() != 0:
    sys.exit("ERROR: bcftools query failed")
H = np.vstack(Hc); C = np.vstack(Cc); del Hc, Cc
nsite = H.shape[0]
print("Sites read: %d" % nsite, flush=True)
chrom = np.array(chrom); pos = np.array(pos)
hetAll = H.sum(1).astype(np.int64); nAll = C.sum(1).astype(np.int64)

# ---- Fisher lookup table: P[hA, nA, hB, nB] = P(X >= hA), X ~ Hypergeom -----
m = max(nF_s, nM_s); D = m + 1
P = np.ones((D, D, D, D))
for nA in range(1, D):
    for nB in range(1, D):
        N = nA + nB
        for hA in range(nA + 1):
            for hB in range(nB + 1):
                K = hA + hB
                tot = math.comb(N, K)
                s = 0
                for x in range(hA, min(nA, K) + 1):
                    if 0 <= K - x <= nB:
                        s += math.comb(nA, x) * math.comb(nB, K - x)
                P[hA, nA, hB, nB] = s / tot
Pflat = P.ravel()

ts = [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.001, 5e-4, 1e-4, 5e-5, 1e-5, 1e-6]
sel = [Pflat <= t for t in ts]

def arm_idx(maskF):
    hF = (H @ maskF).astype(np.int64); nF = (C @ maskF).astype(np.int64)
    hM = hetAll - hF; nM = nAll - nF
    iF = ((hF * D + nF) * D + hM) * D + nM        # female-excess arm
    iM = ((hM * D + nM) * D + hF) * D + nF        # male-excess arm
    return iF, iM, hF, nF, hM, nM

def counts(idx):
    b = np.bincount(idx, minlength=D ** 4)
    return np.array([b[s].sum() for s in sel])

# ---- observed ---------------------------------------------------------
maskObs = isF.astype(np.float32)
iF, iM, hF, nF, hM, nM = arm_idx(maskObs)
obs = {"F": counts(iF), "M": counts(iM)}
pF_site = Pflat[iF]; pM_site = Pflat[iM]

# ---- shuffles ---------------------------------------------------------
rng = np.random.default_rng(seed)
null = {"F": np.zeros((nperm, len(ts))), "M": np.zeros((nperm, len(ts)))}
for b in range(nperm):
    mk = np.zeros(nS, dtype=np.float32)
    mk[rng.permutation(nS)[:nF_s]] = 1.0
    jF, jM = arm_idx(mk)[:2]
    null["F"][b] = counts(jF); null["M"][b] = counts(jM)
    if (b + 1) % 100 == 0:
        print("  shuffles done: %d / %d" % (b + 1, nperm), flush=True)

# ---- summary table and chosen cutoffs ---------------------------------
tstar = {}
with open(outdir + "/perm_summary.tsv", "w") as fh:
    fh.write("arm\tp_cut\tn_observed\tnull_mean\tnull_p95\test_FDR\tglobal_p\n")
    for arm in ["F", "M"]:
        best = None
        for j, t in enumerate(ts):
            o = obs[arm][j]; nm = null[arm][:, j].mean(); p95 = np.percentile(null[arm][:, j], 95)
            f = min(1.0, nm / o) if o > 0 else 1.0
            gp = (1 + (null[arm][:, j] >= o).sum()) / (1 + nperm)
            fh.write("%s\t%g\t%d\t%.2f\t%.1f\t%.4f\t%.4f\n" % (arm, t, o, nm, p95, f, gp))
            if o > 0 and f <= fdr and best is None:
                best = t       # ts is descending, so the first hit is the most permissive
        tstar[arm] = best

print("\n==== permutation summary (female arm = excess het in F, male arm = excess het in M) ====")
print("arm  p_cut     observed  null_mean  null_p95  est_FDR  global_p")
for line in open(outdir + "/perm_summary.tsv").read().strip().split("\n")[1:]:
    a, t, o, nm, p95, f, gp = line.split("\t")
    print("%-4s %-9s %-9s %-10s %-9s %-8s %s" % (a, t, o, nm, p95, f, gp))
for arm in ["F", "M"]:
    print("Chosen cutoff, %s arm (FDR <= %g): %s" % (arm, fdr, "none (nothing removed)" if tstar[arm] is None else "p <= %g" % tstar[arm]))

# ---- removal list -----------------------------------------------------
rm = np.zeros(nsite, dtype=bool)
if "F" in arms and tstar["F"] is not None: rm |= (pF_site <= tstar["F"])
if "M" in arms and tstar["M"] is not None: rm |= (pM_site <= tstar["M"])
with open(outdir + "/remove_sites_perm.tsv", "w") as fh:
    for c, p in zip(chrom[rm], pos[rm]):
        fh.write("%s\t%s\n" % (c, p))
print("Sites removed by the permutation filter: %d (%.2f%%)" % (rm.sum(), 100.0 * rm.sum() / nsite))

# ---- per-site table for the interesting sites -------------------------
inter = (pF_site <= 0.01) | (pM_site <= 0.01)
with open(outdir + "/site_p_le_0.01.tsv", "w") as fh:
    fh.write("CHROM\tPOS\thetF\tnF\thetM\tnM\tp_F_excess\tp_M_excess\tremoved\n")
    for i in np.where(inter)[0]:
        fh.write("%s\t%s\t%d\t%d\t%d\t%d\t%.3g\t%.3g\t%d\n" % (chrom[i], pos[i], hF[i], nF[i], hM[i], nM[i], pF_site[i], pM_site[i], rm[i]))

# ---- per-contig report ------------------------------------------------
print("\nRemoved sites per contig (top 15 by fraction):")
rows = []
for c in np.unique(chrom):
    k = chrom == c
    rows.append((c, int(k.sum()), int(rm[k].sum())))
rows.sort(key=lambda r: -r[2] / r[1])
print("contig\tn_sites\tremoved\tfrac")
for c, n, r in rows[:15]:
    print("%s\t%d\t%d\t%.4f" % (c, n, r, r / n))

# ---- heterozygosity before / after (descriptive only; see caveat) ------
def hdiff(k):
    return hF[k].sum() / max(nF[k].sum(), 1) - hM[k].sum() / max(nM[k].sum(), 1)
print("\nMean het_F - het_M over all sites:  before %.5f   after %.5f" % (hdiff(np.ones(nsite, bool)), hdiff(~rm)))
print("(After-removal difference is not independent evidence: removal selected on this statistic.)")
PYEOF

# 2. combine with the standard overall excess-heterozygosity filter and write the VCF
cp /dev/null "${OUTDIR}/remove_sites_A.tsv"
if [[ "${FILTER_A}" == "yes" ]]; then
  # column 8 of site_tests.tsv is exchet_all (07 output); positions only, so row order does not matter
  awk -v pa="${P_ALL}" 'BEGIN { FS = OFS = "\t" } NR > 1 && $8 != "NA" && $8 != "." && $8 + 0 < pa { print $1, $2 }' \
    "${INDIR}/site_tests.tsv" > "${OUTDIR}/remove_sites_A.tsv"
fi
cat "${OUTDIR}/remove_sites_perm.tsv" "${OUTDIR}/remove_sites_A.tsv" | sort -k1,1 -k2,2n -u > "${OUTDIR}/remove_sites_all.tsv"
echo "Removal list: perm $(wc -l < "${OUTDIR}/remove_sites_perm.tsv"), filter A $(wc -l < "${OUTDIR}/remove_sites_A.tsv"), union $(wc -l < "${OUTDIR}/remove_sites_all.tsv")"

if [[ -s "${OUTDIR}/remove_sites_all.tsv" ]]; then
  ${BCFTOOLS} view --threads "${THREADS}" -T "^${OUTDIR}/remove_sites_all.tsv" \
    -Oz -o "${OUTDIR}/wild_perm_filtered.vcf.gz" "${INDIR}/wild.vcf.gz"
else
  cp "${INDIR}/wild.vcf.gz" "${OUTDIR}/wild_perm_filtered.vcf.gz"
fi
${BCFTOOLS} index -f "${OUTDIR}/wild_perm_filtered.vcf.gz"
echo "Sites in ${OUTDIR}/wild_perm_filtered.vcf.gz: $(${BCFTOOLS} index -n "${OUTDIR}/wild_perm_filtered.vcf.gz")"
echo "Done. Next: set VCF=${OUTDIR}/wild_perm_filtered.vcf.gz in 05_sample_qc.sh"
