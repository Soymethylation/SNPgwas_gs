PHENO_ROOT <- path.expand("~/cly/Pheno")
VCF_FILE <- path.expand("~/cly/Geno/VP/FQtoVCF/VP_Imp.vcf.gz")
GFF_FILE <- path.expand("~/cly/Lib/Genome/ZH13.v2.gff3")
OUT <- path.expand("~/cly/Geno/VP/VP_HSW_haplotype_out")
MIN_SAMPLE <- 10
ALPHA <- 0.05

phe <- read.table(file.path(PHENO_ROOT, "VP_HSW.txt"), header = TRUE,
                  colClasses = "character", check.names = FALSE)
phe <- data.frame(Line = phe[[1]], HSW = as.numeric(phe[[2]]))
genes <- unique(trimws(readLines(path.expand("~/cly/Geno/Candidate_Gene_34.txt"))))
genes <- genes[nzchar(genes)]

gff <- read.table(GFF_FILE, sep = "\t", header = FALSE, quote = "",
                  comment.char = "#", colClasses = "character")
gff <- gff[gff[, 3] == "gene", ]
gene_id <- sub("^ID=([^;]+).*", "\\1", gff[, 9])
gene_index <- match(genes, gene_id)
regions <- data.frame(GeneID = genes, Chrom = gff[gene_index, 1],
                       Start = as.integer(gff[gene_index, 4]),
                       End = as.integer(gff[gene_index, 5]))
region_chr <- sub("^(chr|gm)[_.-]?", "", regions$Chrom, ignore.case = TRUE)
region_chr <- sub("^0+(?=[0-9])", "", region_chr, perl = TRUE)

vcf_con <- if (grepl("\\.(gz|bgz)$", VCF_FILE)) gzfile(VCF_FILE, "rt") else file(VCF_FILE, "rt")
z <- readLines(vcf_con, n = 1, warn = FALSE)
while (length(z) && !startsWith(z, "#CHROM\t")) {
  z <- readLines(vcf_con, n = 1, warn = FALSE)
}
vcf_header <- strsplit(z, "\t", fixed = TRUE)[[1]]
vcf_samples <- vcf_header[-seq_len(9)]
samples <- phe$Line[phe$Line %in% vcf_samples & is.finite(phe$HSW)]
sample_columns <- c(seq_len(9), 9 + match(samples, vcf_samples))
gene_records <- setNames(rep(list(character()), length(genes)), genes)

repeat {
  z <- readLines(vcf_con, n = 10000, warn = FALSE)
  if (!length(z)) break
  z <- z[nzchar(z)]
  prefix <- regmatches(z, regexpr("^[^\t]*\t[^\t]*", z))
  fields <- do.call(rbind, strsplit(prefix, "\t", fixed = TRUE))
  chromosome <- sub("^(chr|gm)[_.-]?", "", fields[, 1], ignore.case = TRUE)
  chromosome <- sub("^0+(?=[0-9])", "", chromosome, perl = TRUE)
  position <- as.integer(fields[, 2])
  for (i in which(region_chr %in% unique(chromosome))) {
    keep <- chromosome == region_chr[i] & position >= regions$Start[i] &
      position <= regions$End[i]
    gene_records[[i]] <- c(gene_records[[i]], z[keep])
  }
}
close(vcf_con)

haplotype_results <- data.frame(
  GeneID = character(), N_haplotypes = integer(), HapID = character(),
  Seq = character(), Number = integer(), Mean = numeric(), ANOVA_P = numeric(),
  ANOVA_sig = character(), Duncan_group = character(), Duncan_sig = character(),
  Significant_vs = character()
)

for (g in seq_along(genes)) {
  if (!length(gene_records[[g]])) next
  x <- as.data.frame(do.call(rbind, strsplit(gene_records[[g]], "\t", fixed = TRUE)))
  x <- x[, sample_columns, drop = FALSE]
  names(x) <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", samples)
  x$POS <- as.integer(x$POS)
  x <- x[order(x$POS, x$REF, x$ALT), , drop = FALSE]
  allele_matrix <- matrix(NA_character_, nrow(x), length(samples))

  for (i in seq_len(nrow(x))) {
    gt_column <- match("GT", strsplit(x$FORMAT[i], ":", fixed = TRUE)[[1]])
    site_alleles <- c(x$REF[i], strsplit(x$ALT[i], ",", fixed = TRUE)[[1]])
    for (j in seq_along(samples)) {
      gt <- strsplit(x[i, 9 + j], ":", fixed = TRUE)[[1]][gt_column]
      alleles <- strsplit(gt, "[/|]")[[1]]
      if (length(alleles) == 2 && alleles[1] == alleles[2] && alleles[1] != ".") {
        index <- as.integer(alleles[1]) + 1
        allele_matrix[i, j] <- site_alleles[index]
      }
    }
  }
  complete <- colSums(is.na(allele_matrix)) == 0
  if (!any(complete)) next
  complete_alleles <- allele_matrix[, complete, drop = FALSE]
  signature <- character(ncol(complete_alleles))
  for (j in seq_len(ncol(complete_alleles))) {
    signature[j] <- paste(complete_alleles[, j], collapse = "|")
  }
  frequency <- table(signature)
  signatures <- names(frequency)[order(-as.integer(frequency), names(frequency))]
  d <- data.frame(Line = samples[complete],
                  HapID = paste0("Hap_", genes[g], "_", match(signature, signatures)),
                  Seq = signature, HSW = phe$HSW[match(samples[complete], phe$Line)])
  counts <- table(d$HapID)
  d <- d[d$HapID %in% names(counts[counts >= MIN_SAMPLE]), , drop = FALSE]
  haps <- unique(d$HapID)
  if (!length(haps)) next
  gene_table <- data.frame(
    GeneID = genes[g], N_haplotypes = length(haps), HapID = haps,
    Seq = NA_character_, Number = 0, Mean = NA_real_, ANOVA_P = NA_real_,
    ANOVA_sig = NA_character_, Duncan_group = NA_character_,
    Duncan_sig = NA_character_, Significant_vs = NA_character_
  )
  for (h in seq_along(haps)) {
    values <- d$HSW[d$HapID == haps[h]]
    gene_table$Seq[h] <- d$Seq[match(haps[h], d$HapID)]
    gene_table$Number[h] <- length(values)
    gene_table$Mean[h] <- mean(values)
  }

  if (length(haps) >= 2) {
    d$HapID <- factor(d$HapID)
    model <- aov(HSW ~ HapID, data = d)
    p <- summary(model)[[1]]["HapID", "Pr(>F)"]
    gene_table$ANOVA_P <- p
    if (is.finite(p)) gene_table$ANOVA_sig <- if (p < ALPHA) "Yes" else "No"
    if (is.finite(p) && deviance(model) > 0) {
      dun <- agricolae::duncan.test(model, "HapID", alpha = ALPHA, group = TRUE)
      gene_table$Duncan_group <- as.character(dun$groups$groups[match(haps, rownames(dun$groups))])
      pairs <- agricolae::duncan.test(model, "HapID", alpha = ALPHA, group = FALSE)$comparison
      pair_names <- do.call(rbind, strsplit(rownames(pairs), " - ", fixed = TRUE))
      significant <- pairs$pvalue <= ALPHA
      gene_table$Duncan_sig <- if (any(significant)) "Yes" else "No"
      for (h in seq_along(haps)) {
        partners <- c(pair_names[significant & pair_names[, 1] == haps[h], 2],
                      pair_names[significant & pair_names[, 2] == haps[h], 1])
        gene_table$Significant_vs[h] <- if (length(partners)) {
          paste(unique(partners), collapse = "; ")
        } else "None"
      }
    }
  }
  haplotype_results <- rbind(haplotype_results, gene_table)
}

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write.csv(haplotype_results, file.path(OUT, "VP_HSW_haplotype_results.csv"), row.names = FALSE)

