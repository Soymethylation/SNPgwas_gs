#!/usr/bin/env bash
set -euo pipefail

# 1.Argument
DNA_ROOT="$HOME/cly/Geno"
POP=MP
TASSEL="$HOME/cly/software/tassel/run_pipeline.pl"
THREADS="${THREADS:-8}"
JAVA_MEM="${JAVA_MEM:-32g}"

VCF="$DNA_ROOT/$POP/FQtoVCF/${POP}_Imp.vcf.gz"
OUT="$DNA_ROOT/$POP/Genotype"
mkdir -p "$OUT"/{PLINK,HMP,logs}

# 2.BED/BIM/FAM
plink --vcf "$VCF" --double-id --chr-set 20 no-xy \
    --keep-allele-order --indiv-sort 0 --threads "$THREADS" \
    --make-bed --out "$OUT/PLINK/$POP" \
    > "$OUT/logs/PLINK.log" 2>&1

# 3.HMP
(
    cd "$(dirname "$TASSEL")"
    perl "$(basename "$TASSEL")" "-Xmx${JAVA_MEM}" -maxThreads "$THREADS" \
        -fork1 -vcf "$VCF" \
        -export "$OUT/HMP/${POP}.diploid.hmp.txt" -exportType HapmapDiploid \
        > "$OUT/logs/TASSEL.HapmapDiploid.log" 2>&1
)
