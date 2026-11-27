#!/usr/bin/env bash
set -euo pipefail

ROOT="$HOME/cly/Geno/MP/GS/HSW"
VCF="$ROOT/input/All.vcf.gz"
PHENO="$ROOT/input/MP_BLUP.tsv"
POP="$ROOT/SimCross/populations"
OUT="$ROOT/SimCross/simcross_predict"
CROSS_LIST="$HOME/cly/Geno/SimCross/simcross.list"
WORK="$(mktemp -d "$ROOT/.jx_enet.XXXXXX")"
trap 'rm -rf -- "$WORK"' EXIT

while IFS=$'\t' read -r cross p1 p2 fixed || [[ -n "$cross" ]]; do
    [[ -z "$cross" || "$cross" == Cross || "$cross" == \#* ]] && continue
    for branch in fixed random; do
        target="$POP/$cross/${cross}_RILf7_500_${branch}.vcf.gz"
        work="$(mktemp -d "$WORK/cross.XXXXXX")"
        dest="$OUT/JXgs_pred_$cross/${branch}_all"
        mkdir -p "$work/jx" "$dest"

        bcftools merge -m none --threads 8 -Oz -o "$work/All.vcf.gz" "$VCF" "$target"
        bcftools index -f -t "$work/All.vcf.gz"

        jx gs -vcf "$work/All.vcf.gz" -p "$PHENO" -ENET -maf 0 -geno 1 -cv 10 \
            -t 8 -o "$work/jx" -prefix pred

        awk -F '\t' 'NR==1 || $1 ~ /^Offspring_[0-9]+$/' \
            "$work/jx/pred.HSW_BLUP.gs.tsv" > "$dest/pred.HSW_BLUP.gs.tsv"
        rm -rf -- "$work"
    done
done < "$CROSS_LIST"
