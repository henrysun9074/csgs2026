#!/bin/bash
#SBATCH --job-name=csgs_gwas_cox
#SBATCH --partition=schultzlab
#SBATCH --output=/work/hs325/csgs2026/src/logs/csgs_gwas_cox.out
#SBATCH --error=/work/hs325/csgs2026/src/logs/csgs_gwas_cox.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=hs325@duke.edu

# GWAS of Cox phenotype with GEMMA LMM
# Runs (each with its own kinship matrix):
# selected all
# 22n9
# wild all
# 22dbw

set -euo pipefail
module load Plink/1.90
module load GEMMA/0.98.5

OUT_DIR="/work/hs325/csgs2026/gwas_out/maf05"
TRAIT="cox"
PHENO_DIR="/work/hs325/csgs2026/data/pheno"
cd "${OUT_DIR}"

THREADS=${SLURM_CPUS_PER_TASK:-4}
export OPENBLAS_NUM_THREADS=${THREADS}
PLINK="plink --chr-set 10 --allow-no-sex --threads ${THREADS} --memory 28000"

# phenotype files
csv_to_pheno () {
  python3 - "$1" > "$2" <<'PY'
import csv, sys
for r in csv.DictReader(open(sys.argv[1], newline="")):
    v = r["phenotype_gwas"].strip()
    if v not in ("", "NA"):
        print(r["SampleID"], v)
PY
  echo "$(basename "$1"): $(wc -l < "$2") animals with phenotype_gwas"
}

csv_to_pheno "${PHENO_DIR}/SelectedLines_Phenotypes_V1.csv" pheno_cox_selected.txt
csv_to_pheno "${PHENO_DIR}/Wild_(Both)_Phenotypes_V1.csv"   pheno_cox_wild.txt
csv_to_pheno "${PHENO_DIR}/22N9_Phenotypes_V1.csv"          pheno_cox_22N9.txt
csv_to_pheno "${PHENO_DIR}/Wild_(22DBW)_Phenotypes_V1.csv"  pheno_cox_22DBW.txt

run_gemma () {
  local label=$1 lines=$2 pheno=$3 outdir=$4
  local work="${outdir}/input"
  mkdir -p "${work}"

  # FID IID line value
  awk -v L="${lines}" 'BEGIN { n = split(L, a, " "); for (i = 1; i <= n; i++) keep[a[i]] }
       NR == FNR { if ($2 != "NA" && $2 != "") val[$1] = $2; next }
       ($3 in keep) && ($2 in val) { print $1, $2, $3, val[$2] }' \
    "${pheno}" group_status.txt > "${work}/${label}_samples.txt"
  awk '{ print $1, $2 }' "${work}/${label}_samples.txt" > "${work}/${label}_keep.txt"

  ${PLINK} --bfile master_qc --keep "${work}/${label}_keep.txt" --maf 0.01 \
    --make-bed --out "${work}/${label}_qc"

  # phenotype into .fam column 6
  awk 'NR == FNR { v[$2] = $4; next } { $6 = v[$2]; print }' \
    "${work}/${label}_samples.txt" "${work}/${label}_qc.fam" > "${work}/${label}_qc.fam.tmp"
  mv "${work}/${label}_qc.fam.tmp" "${work}/${label}_qc.fam"

  # covariates: intercept + dummy per line (first present line = reference)
  local present covar_arg=()
  present=$(awk -v L="${lines}" 'BEGIN { n = split(L, a, " ") } { seen[$3] }
                END { for (i = 1; i <= n; i++) if (a[i] in seen) printf "%s ", a[i] }' \
            "${work}/${label}_samples.txt")
  if [[ $(wc -w <<< "${present}") -gt 1 ]]; then
    awk -v L="${present}" 'BEGIN { n = split(L, a, " ") }
         NR == FNR { grp[$2] = $3; next }
         { row = "1"; for (i = 2; i <= n; i++) row = row " " (grp[$2] == a[i] ? 1 : 0); print row }' \
      "${work}/${label}_samples.txt" "${work}/${label}_qc.fam" > "${work}/${label}_covar.txt"
    covar_arg=(-c "${work}/${label}_covar.txt")
  fi

  gemma -bfile "${work}/${label}_qc" -gk 1 -outdir "${work}" -o "${label}_grm"
  gemma -bfile "${work}/${label}_qc" \
    -k "${work}/${label}_grm.cXX.txt" \
    ${covar_arg[@]+"${covar_arg[@]}"} \
    -lmm 4 -maf 0.01 -miss 0.1 \
    -outdir "${outdir}" -o "${label}"
  grep -i "pve estimate\|se(pve)" "${outdir}/${label}.log.txt" || true
}

run_gemma "selected_${TRAIT}" "20D4 20N1 21N2 22N9" pheno_cox_selected.txt "${OUT_DIR}/gemma"
run_gemma "wild_${TRAIT}"     "21DW 22DBW"          pheno_cox_wild.txt     "${OUT_DIR}/gemma"
run_gemma "22N9_${TRAIT}"     "22N9"                pheno_cox_22N9.txt     "${OUT_DIR}/n9_only"
run_gemma "22DBW_${TRAIT}"    "22DBW"               pheno_cox_22DBW.txt    "${OUT_DIR}/dbw_only"