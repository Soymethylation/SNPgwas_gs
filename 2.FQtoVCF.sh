#!/usr/bin/env bash

set -euo pipefail

# 1. Argument
DNA_ROOT="$HOME/cly/Geno"
REF="$HOME/cly/Lib/Genome/ZH13.v2.fa"
BEAGLE_JAR="$HOME/cly/software/beagle.29Oct24.c8e.jar"
THREADS=8
JAVA_MEM="32g"
BEAGLE_MEM="32g"
MAX_MISSING=0.20
MIN_MAF=0.05

for POP in MP VP; do
    echo "Starting population: $POP"
    (
        RAW_DIR="$DNA_ROOT/$POP/raw_fastq"
        OUT_DIR="$DNA_ROOT/$POP/FQtoVCF"
        mkdir -p "$OUT_DIR"/{clean,bam,gvcf,joint,filter,plink,logs,tmp}
        exec > "$OUT_DIR/logs/pipeline.log" 2>&1

        # 2. FASTQ pairs
        find -L "$RAW_DIR" -type f \( -name '*.fq' -o -name '*.fq.gz' \
            -o -name '*.fastq' -o -name '*.fastq.gz' \) -print0 \
            | sort -z > "$OUT_DIR/fastq_files.nul"
        : > "$OUT_DIR/samples.tsv"
        while IFS= read -r -d '' fq; do
            name=${fq##*/}
            [[ "$name" =~ ^(.+)([._]R|[._])1(_001)?\.(fastq|fq)(\.gz)?$ ]] || continue
            sample=${BASH_REMATCH[1]}
            separator=${BASH_REMATCH[2]}
            lane_suffix=${BASH_REMATCH[3]}
            extension=${BASH_REMATCH[4]}
            compression=${BASH_REMATCH[5]}
            mate="${fq%/*}/${sample}${separator}2${lane_suffix}.${extension}${compression}"
            printf '%s\t%s\t%s\n' "$sample" "$fq" "$mate" >> "$OUT_DIR/samples.tsv"
        done < "$OUT_DIR/fastq_files.nul"

        # 3. Reference indices
        [[ -s "${REF}.bwt" ]] || bwa index "$REF"
        [[ -s "${REF}.fai" ]] || samtools faidx "$REF"
        DICT="${REF%.*}.dict"
        [[ -s "$DICT" ]] || gatk CreateSequenceDictionary -R "$REF" -O "$DICT"
        cut -f1 "${REF}.fai" > "$OUT_DIR/chromosomes.txt"

        # 4. Loop through samples
        gvcf_args=()
        while IFS=$'\t' read -r sample r1 r2; do
            clean1="$OUT_DIR/clean/${sample}.R1.fq.gz"
            clean2="$OUT_DIR/clean/${sample}.R2.fq.gz"
            sorted_bam="$OUT_DIR/bam/${sample}.sorted.bam"
            marked_bam="$OUT_DIR/bam/${sample}.markdup.bam"
            gvcf="$OUT_DIR/gvcf/${sample}.g.vcf.gz"

            fastp -i "$r1" -I "$r2" -o "$clean1" -O "$clean2" \
                --thread "$THREADS" \
                --html "$OUT_DIR/logs/${sample}.fastp.html" \
                --json "$OUT_DIR/logs/${sample}.fastp.json" \
                > "$OUT_DIR/logs/${sample}.fastp.log" 2>&1

            bwa mem -t "$((THREADS-2))" \
                -R "@RG\tID:${sample}\tSM:${sample}\tLB:${sample}\tPL:ILLUMINA" \
                "$REF" "$clean1" "$clean2" 2> "$OUT_DIR/logs/${sample}.bwa.log" \
                | samtools sort -@ 1 -m 1G -T "$OUT_DIR/tmp/${sample}.sort" \
                    -o "$sorted_bam" - 2> "$OUT_DIR/logs/${sample}.sort.log"

            gatk --java-options "-Xmx${JAVA_MEM}" MarkDuplicates \
                -I "$sorted_bam" -O "$marked_bam" \
                -M "$OUT_DIR/logs/${sample}.duplicate_metrics.txt" \
                --REMOVE_DUPLICATES false --CREATE_INDEX true \
                --TMP_DIR "$OUT_DIR/tmp" \
                > "$OUT_DIR/logs/${sample}.markdup.log" 2>&1

            gatk --java-options "-Xmx${JAVA_MEM}" HaplotypeCaller \
                -R "$REF" -I "$marked_bam" -O "$gvcf" \
                -ERC GVCF --sample-ploidy 2 --native-pair-hmm-threads "$THREADS" \
                > "$OUT_DIR/logs/${sample}.HaplotypeCaller.log" 2>&1
            gvcf_args+=( -V "$gvcf" )
        done < "$OUT_DIR/samples.tsv"

        # 5. Joint genotyping
        gather_args=()
        chr_index=0
        while IFS= read -r chr; do
            chr_index=$((chr_index+1))
            prefix="$OUT_DIR/joint/contig_${chr_index}"
            gatk --java-options "-Xmx${JAVA_MEM}" CombineGVCFs \
                -R "$REF" "${gvcf_args[@]}" -L "$chr" -O "${prefix}.g.vcf.gz" \
                > "$OUT_DIR/logs/contig_${chr_index}.CombineGVCFs.log" 2>&1
            gatk --java-options "-Xmx${JAVA_MEM}" GenotypeGVCFs \
                -R "$REF" -V "${prefix}.g.vcf.gz" -L "$chr" \
                -O "${prefix}.raw.vcf.gz" \
                > "$OUT_DIR/logs/contig_${chr_index}.GenotypeGVCFs.log" 2>&1
            gather_args+=( -I "${prefix}.raw.vcf.gz" )
        done < "$OUT_DIR/chromosomes.txt"
        gatk --java-options "-Xmx${JAVA_MEM}" GatherVcfs \
            "${gather_args[@]}" -O "$OUT_DIR/joint/cohort.raw.vcf.gz"

        # 6. Select SNPs
        gatk --java-options "-Xmx${JAVA_MEM}" SelectVariants \
            -R "$REF" -V "$OUT_DIR/joint/cohort.raw.vcf.gz" \
            --select-type-to-include SNP -O "$OUT_DIR/filter/cohort.raw.snps.vcf.gz"
        gatk --java-options "-Xmx${JAVA_MEM}" VariantFiltration \
            -R "$REF" -V "$OUT_DIR/filter/cohort.raw.snps.vcf.gz" \
            --filter-name QD2 --filter-expression 'QD < 2.0' \
            --filter-name QUAL30 --filter-expression 'QUAL < 30.0' \
            --filter-name FS60 --filter-expression 'FS > 60.0' \
            --filter-name SOR3 --filter-expression 'SOR > 3.0' \
            --filter-name MQ40 --filter-expression 'MQ < 40.0' \
            --filter-name MQRankSum --filter-expression 'MQRankSum < -12.5' \
            --filter-name ReadPosRankSum --filter-expression 'ReadPosRankSum < -8.0' \
            -O "$OUT_DIR/filter/cohort.tagged.snps.vcf.gz"
        gatk --java-options "-Xmx${JAVA_MEM}" SelectVariants \
            -R "$REF" -V "$OUT_DIR/filter/cohort.tagged.snps.vcf.gz" \
            --exclude-filtered true -O "$OUT_DIR/filter/cohort.PASS.snps.vcf.gz"

        # 7. Biallelic SNPs, missingness <= 0.20, MAF >= 0.05
        bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' \
            -Oz -o "$OUT_DIR/filter/cohort.PASS.ids.vcf.gz" \
            "$OUT_DIR/filter/cohort.PASS.snps.vcf.gz"
        plink --vcf "$OUT_DIR/filter/cohort.PASS.ids.vcf.gz" \
            --double-id --chr-set 20 --allow-extra-chr \
            --biallelic-only strict \
            --geno "$MAX_MISSING" --maf "$MIN_MAF" --keep-allele-order \
            --threads "$THREADS" --make-bed --write-snplist \
            --out "$OUT_DIR/plink/cohort.QC"
        bcftools view -i "ID=@${OUT_DIR}/plink/cohort.QC.snplist" \
            -Oz -o "$OUT_DIR/filter/cohort.QC.snps.vcf.gz" \
            "$OUT_DIR/filter/cohort.PASS.ids.vcf.gz"
        bcftools index -t "$OUT_DIR/filter/cohort.QC.snps.vcf.gz"

        # 8. Impute VCF
        bcftools sort -T "$OUT_DIR/tmp/beagle_sort" -Oz \
            -o "$OUT_DIR/${POP}.sorted.vcf.gz" "$OUT_DIR/filter/cohort.QC.snps.vcf.gz"
        bcftools index -t "$OUT_DIR/${POP}.sorted.vcf.gz"
        java "-Xmx${BEAGLE_MEM}" -jar "$BEAGLE_JAR" \
            gt="$OUT_DIR/${POP}.sorted.vcf.gz" \
            out="$OUT_DIR/${POP}_Imp" \
            nthreads="$THREADS" \
            > "$OUT_DIR/logs/${POP}.beagle.log" 2>&1
        bcftools index -t "$OUT_DIR/${POP}_Imp.vcf.gz"
        echo "Completed: $OUT_DIR/${POP}_Imp.vcf.gz"
    )
done
