#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

GENOME_DIR="$HOME/cly/Lib/Genome"
ZH13_FA="$GENOME_DIR/ZH13.v2.fa"
WM82_FA="$GENOME_DIR/WM82.a2.v1.fa"
DATA_DIR="$HOME/cly/PublicData/SoyGVD"
THREADS="${THREADS:-8}"
WORK="$DATA_DIR/liftover_work"
IN_PREFIX="$WORK/Soybean4414_SoyGVD"
FINAL="$DATA_DIR/SoyGVD_ZH13"
CHAIN="$DATA_DIR/WM82_to_ZH13.chain"
mkdir -p "$WORK"

# 1. PLINK binary files to VCF
for ext in bed bim fam; do
    gzip -dc "$DATA_DIR/Soybean4414_SoyGVD.$ext.gz" > "$IN_PREFIX.$ext"
done

samtools faidx "$WM82_FA"
samtools faidx "$ZH13_FA"

plink --bfile "$IN_PREFIX" --chr-set 20 --allow-extra-chr \
    --keep-allele-order --threads "$THREADS" \
    --recode vcf-iid bgz --out "$WORK/SoyGVD.WM82.raw"

awk 'BEGIN {OFS="\t"}
    NR==FNR {
        k=$1; sub(/^(Chr|chr|Gm|gm)/,"",k)
        if (k ~ /^[0-9]+$/) ref[k+0]=$1
        next
    }
    /^##contig=<ID=/ {
        name=$0; sub(/^##contig=<ID=/,"",name); sub(/[,>].*$/,"",name)
        k=name; sub(/^(Chr|chr|Gm|gm)/,"",k)
        if (k ~ /^[0-9]+$/ && (k+0) in ref) print name,ref[k+0]
    }' "$WM82_FA.fai" \
    <(bcftools view -h "$WORK/SoyGVD.WM82.raw.vcf.gz") \
    > "$WORK/WM82.chromosome_names.tsv"

bcftools annotate --rename-chrs "$WORK/WM82.chromosome_names.tsv" \
    -Ou "$WORK/SoyGVD.WM82.raw.vcf.gz" \
    | bcftools norm -f "$WM82_FA" -c s -Oz \
        -o "$WORK/SoyGVD.WM82.alleles.vcf.gz"
bcftools reheader --fai "$WM82_FA.fai" \
    -o "$WORK/SoyGVD.WM82.ref.vcf.gz" "$WORK/SoyGVD.WM82.alleles.vcf.gz"

# 2. WM82 to ZH13.v2
minimap2 -t "$THREADS" -cx asm5 --cs "$ZH13_FA" "$WM82_FA" \
    > "$WORK/WM82_to_ZH13.paf"

transanno minimap2chain "$WORK/WM82_to_ZH13.paf" --output "$CHAIN"

transanno liftvcf \
    --original-assembly "$WM82_FA" --new-assembly "$ZH13_FA" \
    --chain "$CHAIN" --vcf "$WORK/SoyGVD.WM82.ref.vcf.gz" \
    --output "$WORK/SoyGVD.ZH13.unsorted.vcf" \
    --fail "$WORK/SoyGVD.liftover_failed.vcf"

bcftools sort "$WORK/SoyGVD.ZH13.unsorted.vcf" \
    -T "$WORK/lifted.sort" -Oz -o "$WORK/SoyGVD.ZH13.sorted.vcf.gz"

awk 'BEGIN {OFS="\t"} {
    k=$1; sub(/^(Chr|chr|Gm|gm)/,"",k)
    if (k ~ /^[0-9]+$/) print $1,k+0
}' "$ZH13_FA.fai" > "$WORK/ZH13.plink_chromosomes.tsv"

bcftools annotate --rename-chrs "$WORK/ZH13.plink_chromosomes.tsv" \
    --set-id '%CHROM:%POS:%REF:%FIRST_ALT' \
    -Oz -o "$WORK/SoyGVD.ZH13.plink.vcf.gz" "$WORK/SoyGVD.ZH13.sorted.vcf.gz"

plink --vcf "$WORK/SoyGVD.ZH13.plink.vcf.gz" \
    --double-id --chr-set 20 --allow-extra-chr --keep-allele-order \
    --threads "$THREADS" --make-bed --out "$WORK/SoyGVD.ZH13.raw"

# 3. Sample heterozygosity <= 0.20 and missingness <= 0.10
plink --bfile "$WORK/SoyGVD.ZH13.raw" --chr-set 20 --allow-extra-chr \
    --nonfounders --het --missing --threads "$THREADS" \
    --out "$WORK/sample_counts"

awk 'BEGIN {OFS="\t"}
    NR==FNR {
        if (FNR>1) called[$1 SUBSEP $2]=$5-$4
        next
    }
    FNR>1 {
        n=called[$1 SUBSEP $2]
        if (n>0 && ($5-$3)/n <= 0.20) print $1,$2
    }' "$WORK/sample_counts.imiss" "$WORK/sample_counts.het" \
    > "$WORK/samples.keep"

plink --bfile "$WORK/SoyGVD.ZH13.raw" --chr-set 20 --allow-extra-chr \
    --keep "$WORK/samples.keep" --mind 0.10 --keep-allele-order \
    --threads "$THREADS" --make-bed --out "$WORK/SoyGVD.ZH13.sampleQC"

# 4. Site heterozygosity <= 0.20, missingness <= 0.10, and MAF >= 0.05
plink --bfile "$WORK/SoyGVD.ZH13.sampleQC" --chr-set 20 --allow-extra-chr \
    --nonfounders --freqx --threads "$THREADS" --out "$WORK/site_counts"

awk 'NR>1 {
    n=$5+$6+$7
    if (n>0 && $6/n <= 0.20) print $2
}' "$WORK/site_counts.frqx" > "$WORK/sites.keep"

plink --bfile "$WORK/SoyGVD.ZH13.sampleQC" --chr-set 20 --allow-extra-chr \
    --extract "$WORK/sites.keep" --geno 0.10 --maf 0.05 --nonfounders \
    --keep-allele-order --threads "$THREADS" --make-bed --out "$FINAL"

plink --bfile "$FINAL" --chr-set 20 --allow-extra-chr \
    --keep-allele-order --real-ref-alleles --threads "$THREADS" \
    --recode vcf-iid bgz --out "$WORK/SoyGVD.ZH13.final_export"

awk 'BEGIN {OFS="\t"} {print $2,$1}' "$WORK/ZH13.plink_chromosomes.tsv" \
    > "$WORK/ZH13.fasta_chromosomes.tsv"

bcftools annotate --rename-chrs "$WORK/ZH13.fasta_chromosomes.tsv" \
    -Ou "$WORK/SoyGVD.ZH13.final_export.vcf.gz" \
    | bcftools norm -f "$ZH13_FA" -c e -Ou \
    | bcftools sort -T "$WORK/final.sort" -Oz -o "$WORK/SoyGVD.ZH13.final_sorted.vcf.gz"
bcftools reheader --fai "$ZH13_FA.fai" \
    -o "$FINAL.vcf.gz" "$WORK/SoyGVD.ZH13.final_sorted.vcf.gz"
bcftools index -t "$FINAL.vcf.gz"
