#!/usr/bin/env bash
set -euo pipefail

PHENO_ROOT="$HOME/cly/Pheno"
MP="$HOME/cly/Geno/MP"
VCF="$MP/FQtoVCF/MP_Imp.vcf.gz"
BLUP="$PHENO_ROOT/HSW_Block3_out/05_blup.csv"
OUT="$MP/GS/HSW/SimCross/EMLGP"
EMLGP="$HOME/cly/software/EMLGP"
mkdir -p "$OUT"

{
    printf 'IND\tHSW\n'
    awk -F, 'BEGIN{OFS="\t"} NR>1 {gsub(/"/, "", $1); gsub(/"/, "", $2); if ($1=="HSW") print $2,$3}' "$BLUP" | LC_ALL=C sort -k1,1
} > "$OUT/MP_HSW_BLUP.txt"

tail -n +2 "$OUT/MP_HSW_BLUP.txt" | cut -f1 > "$OUT/MP.samples.txt"
bcftools view -S "$OUT/MP.samples.txt" -Oz -o "$OUT/MP_HSW.vcf.gz" "$VCF"

cd "$EMLGP"
python train_main.py --vcf "$OUT/MP_HSW.vcf.gz" \
    --pheno "$OUT/MP_HSW_BLUP.txt" --out "$OUT/MP.train"

python cross_main.py --vcf "$OUT/MP_HSW.vcf.gz" \
    --model "$OUT/MP.train.HSW.EMLGP.model" --out "$OUT/MP.cross.tsv"
