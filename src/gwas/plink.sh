#!/bin/bash
#SBATCH --job-name=csgs_gwas_qc_maf05
#SBATCH --partition=schultzlab
#SBATCH --output=/work/hs325/csgs2026/src/logs/csgs_gwas_qc_maf05.out
#SBATCH --error=/work/hs325/csgs2026/src/logs/csgs_gwas_qc_maf05.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=hs325@duke.edu

# Genotype QC + group files for the GWAS scripts .csv
# QC applied sequentially on all  individuals
# SNP call rate > 90%  
# Individual call rate > 95% 
# MAF > 0.05

set -euo pipefail
module load Plink/1.90

DATA_DIR="/work/hs325/csgs2026/data/gwas"
PHENO_CSV="/work/hs325/csgs2026/data/master_gebvs_13nov.csv"
OUT_DIR="/work/hs325/csgs2026/gwas_out/maf05"
mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}"

THREADS=${SLURM_CPUS_PER_TASK:-4}
PLINK="plink --chr-set 10 --allow-no-sex --threads ${THREADS} --memory 28000"

# drop MT markers
grep -v '^#' "${DATA_DIR}/21.map" > master.map

#!!!!!!!!!!!!!!!!!!!!!!
# Master.ped has the "T" allele turned into "TRUE" for
# the 20D4/20N1/21DW/21N2 rows (~813k genotype calls), probably an artifact of saving 
# Checked against 21DW21N2_allSNPs.ped: TRUE -> T is the only difference, so restore "T" for all "TRUE"
awk 'BEGIN { FS = OFS = "\t" } { for (i = 7; i <= NF; i++) if ($i == "TRUE") $i = "T"; print }' \
  "${DATA_DIR}/Master.ped" > master.ped

${PLINK} --ped master.ped --map master.map \
  --chr 1-10 \
  --make-bed --out master_raw

# QC
${PLINK} --bfile master_raw --geno 0.10 --make-bed --out qc1_geno
${PLINK} --bfile qc1_geno   --mind 0.05 --make-bed --out qc2_mind
${PLINK} --bfile qc2_mind   --maf 0.05  --make-bed --out master_qc

# missingness/frequency reports on the final set
${PLINK} --bfile master_qc --missing --freq --out master_qc_stats

# print QC summary
echo "raw:   $(wc -l < master_raw.bim) SNPs, $(wc -l < master_raw.fam) individuals"
echo "geno:  $(wc -l < qc1_geno.bim) SNPs"
echo "mind:  $(wc -l < qc2_mind.fam) individuals"
echo "final: $(wc -l < master_qc.bim) SNPs, $(wc -l < master_qc.fam) individuals"

# generate phenotype + group files
awk -F',' 'NR > 1 { gsub(/"/, ""); if (!($7 in seen)) { seen[$7]; print $7, $8, $12 } }' \
  "${PHENO_CSV}" > id_group_status.txt

awk 'NR == FNR { grp[$1] = $2; st[$1] = $3; next }
     ($2 in st) { print $1, $2, grp[$2], st[$2] }' \
  id_group_status.txt master_qc.fam > group_status.txt
  
echo "phenotyped animals passing QC: $(wc -l < group_status.txt)"
awk '{print $3}' group_status.txt | sort | uniq -c

# GWAS is run separately after this script
