#!/usr/bin/env bash
set -euo pipefail

# 1.Argument
VCF="$HOME/cly/Geno/MP/FQtoVCF/MP_Imp.vcf.gz"
OUT="$HOME/cly/Geno/MP/PopStr"

# PLINK
PLINK_THREADS=8
LD_WINDOW=100
LD_STEP=25
LD_R2=0.1

# ADMIXTURE
MIN_K=1
MAX_K=15
REPS=20
CV_FOLDS=10
MAX_PROC=2
THREADS=4
SEED_BASE=20260521

mkdir -p "$OUT"/{PLINK,PCA,ADMIXTURE/input,ADMIXTURE/runs,ADMIXTURE/best,GWAS,logs,tmp}
VCF=$(realpath "$VCF")
OUT=$(realpath "$OUT")
exec > >(tee "$OUT/logs/pipeline.log") 2>&1

# 2.PLINK PCA
plink --vcf "$VCF" --double-id --chr-set 20 \
    --allow-extra-chr --keep-allele-order \
    --threads "$PLINK_THREADS" --make-bed \
    --out "$OUT/PLINK/MP.all" > "$OUT/logs/PLINK_makebed.log" 2>&1
plink --bfile "$OUT/PLINK/MP.all" --chr-set 20 --allow-extra-chr \
    --threads "$PLINK_THREADS" \
    --pca 10 header tabs --out "$OUT/PCA/MP.PCA10" > "$OUT/logs/PLINK_PCA.log" 2>&1

# 3.LD pruning for ADMIXTURE
plink --bfile "$OUT/PLINK/MP.all" --chr-set 20 --allow-extra-chr \
    --threads "$PLINK_THREADS" \
    --indep-pairwise "$LD_WINDOW" "$LD_STEP" "$LD_R2" \
    --out "$OUT/PLINK/MP.LD" > "$OUT/logs/PLINK_LD.log" 2>&1
plink --bfile "$OUT/PLINK/MP.all" --chr-set 20 --allow-extra-chr \
    --extract "$OUT/PLINK/MP.LD.prune.in" --keep-allele-order \
    --threads "$PLINK_THREADS" --make-bed \
    --out "$OUT/PLINK/MP.LD" > "$OUT/logs/PLINK_LD_extract.log" 2>&1

for ext in bed fam; do
    ln -sf "$OUT/PLINK/MP.LD.$ext" "$OUT/ADMIXTURE/input/MP.LD.$ext"
done
printf 'Original_CHR\tADMIXTURE_CHR\n' > "$OUT/ADMIXTURE/chromosome_aliases.tsv"
awk -v map="$OUT/ADMIXTURE/chromosome_aliases.tsv" 'BEGIN {OFS="\t"}
    NR==FNR {if ($1~/^[0-9]+$/ && $1+0>max) max=$1+0; next}
    {
        original=$1
        if (!(original in alias)) {
            alias[original]=($1~/^[0-9]+$/ && $1+0>0 ? $1 : ++max)
            print original,alias[original] >> map
        }
        $1=alias[original]; print
    }' "$OUT/PLINK/MP.LD.bim" "$OUT/PLINK/MP.LD.bim" > "$OUT/ADMIXTURE/input/MP.LD.bim"

# 4.ADMIXTURE
run_k() {
    local k=$1 rep seed d ext
    for ((rep=1; rep<=REPS; rep++)); do
        seed=$((SEED_BASE + k*1000 + rep))
        printf -v d '%s/ADMIXTURE/runs/K%02d/R%02d' "$OUT" "$k" "$rep"
        mkdir -p "$d"
        (
            cd "$d"
            for ext in bed bim fam; do
                ln -sf "$OUT/ADMIXTURE/input/MP.LD.$ext" "MP.LD.$ext"
            done
            admixture --cv="$CV_FOLDS" -j"$THREADS" -s "$seed" MP.LD.bed "$k" \
                > admixture.log 2>&1
        )
    done
}
pids=()
for ((k=MIN_K; k<=MAX_K; k++)); do
    run_k "$k" &
    pids+=( "$!" )
    if (( ${#pids[@]} == MAX_PROC || k == MAX_K )); then
        for pid in "${pids[@]}"; do
            wait "$pid"
        done
        pids=()
    fi
done

awk 'BEGIN {OFS="\t"} {print $1,$2}' "$OUT/PLINK/MP.LD.fam" > "$OUT/tmp/sample_order.tsv"
printf 'K\tRep\tSeed\tCV_error\tLogLikelihood\n' > "$OUT/ADMIXTURE/all_runs.tsv"
printf 'K\tBest_rep_by_LL\tSeed\tCV_of_best_LL\tMax_LogLikelihood\tMean_CV\tSD_CV\n' \
    > "$OUT/ADMIXTURE/K_summary.tsv"
for ((k=MIN_K; k<=MAX_K; k++)); do
    rows="$OUT/tmp/K${k}.tsv"
    : > "$rows"
    for ((rep=1; rep<=REPS; rep++)); do
        printf -v d '%s/ADMIXTURE/runs/K%02d/R%02d' "$OUT" "$k" "$rep"
        seed=$((SEED_BASE + k*1000 + rep))
        awk -v k="$k" -v rep="$rep" -v seed="$seed" '
        BEGIN {OFS="\t"}
        /Loglikelihood:/ {s=$0; sub(/^.*Loglikelihood:[[:space:]]*/,"",s); split(s,a,/ +/); ll=a[1]}
        $0 ~ ("CV error \\(K=" k "\\):") {s=$0; sub(/^.*:[[:space:]]*/,"",s); split(s,a,/ +/); cv=a[1]}
        END {
            print k,rep,seed,cv,ll
        }' "$d/admixture.log" >> "$rows"
    done
    cat "$rows" >> "$OUT/ADMIXTURE/all_runs.tsv"
    sort -t $'\t' -k5,5gr -k2,2n "$rows" > "$OUT/tmp/K${k}.sorted.tsv"
    IFS=$'\t' read -r best_k best_rep best_seed best_cv best_ll < "$OUT/tmp/K${k}.sorted.tsv"
    for ext in Q P; do
        printf -v d '%s/ADMIXTURE/runs/K%02d/R%02d' "$OUT" "$k" "$best_rep"
        cp "$d/MP.LD.${k}.${ext}" "$OUT/ADMIXTURE/best/MP.K${k}.best.${ext}"
    done
    stats=$(awk '{n++; delta=$4-mean; mean+=delta/n; m2+=delta*($4-mean)}
        END {printf "%.12g\t%.12g",mean,(n>1 ? sqrt(m2/(n-1)) : 0)}' "$rows")
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$best_k" "$best_rep" "$best_seed" "$best_cv" "$best_ll" "$stats" \
        >> "$OUT/ADMIXTURE/K_summary.tsv"
done
awk 'NR>1' "$OUT/ADMIXTURE/K_summary.tsv" | sort -t $'\t' -k4,4g -k1,1n > "$OUT/tmp/K_ranked.tsv"
IFS=$'\t' read -r OPT_K OPT_REP OPT_SEED OPT_CV OPT_LL _ < "$OUT/tmp/K_ranked.tsv"
printf '%s\n' "$OPT_K" > "$OUT/ADMIXTURE/optimal_K.txt"
for ext in Q P; do
    cp "$OUT/ADMIXTURE/best/MP.K${OPT_K}.best.${ext}" "$OUT/ADMIXTURE/MP.optimal.${ext}"
done
{ printf 'FID\tIID\n'; cat "$OUT/tmp/sample_order.tsv"; } > "$OUT/ADMIXTURE/Q_sample_order.tsv"

# 5.GWAS Q covariates
paste "$OUT/tmp/sample_order.tsv" "$OUT/ADMIXTURE/MP.optimal.Q" | awk -v k="$OPT_K" 'BEGIN {
    OFS="\t"; printf "FID\tIID"; for (i=1;i<=k;i++) printf "\tQ%d",i; printf "\n"
} {for (i=1;i<=NF;i++) printf "%s%s",$i,(i==NF ? ORS : OFS)}' > "$OUT/GWAS/MP.Q.full.tsv"
awk 'BEGIN {OFS="\t"} {for (i=1;i<NF;i++) printf "%s%s",$i,(i==NF-1 ? ORS : OFS)}' \
    "$OUT/GWAS/MP.Q.full.tsv" > "$OUT/GWAS/MP.Q.Kminus1.tsv"
printf 'DONE: optimal K=%s, rep=%s, seed=%s, CV=%s, LL=%s\n' "$OPT_K" "$OPT_REP" "$OPT_SEED" "$OPT_CV" "$OPT_LL"
echo "Results: $OUT"
