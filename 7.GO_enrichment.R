GENE_FILE <- path.expand("~/cly/Geno/All_Candidate_Gene.txt")
GO_FILE <- path.expand("~/cly/PublicData/Annotation/ZH13V2_GO.list")
OUT <- path.expand("~/cly/Geno/MP/GWAS/HSW/GO_enrichment_results.csv")

candidate <- unique(trimws(readLines(GENE_FILE)))
candidate <- candidate[nzchar(candidate)]
go <- read.delim(GO_FILE, header = TRUE, quote = "", colClasses = "character")
go <- go[!duplicated(go[, c("Gene", "GO")]), ]

background <- unique(go$Gene)
candidate <- intersect(candidate, background)
N_background <- length(background)
N_candidate <- length(candidate)
term_genes <- split(go$Gene, go$GO)
terms <- names(term_genes)
GO_results <- go[match(terms, go$GO), c("GO", "Level", "Description")]
GO_results$Count <- 0
GO_results$Background_count <- 0
GO_results$Genes <- ""

for (i in seq_along(terms)) {
  hits <- intersect(candidate, term_genes[[i]])
  GO_results$Count[i] <- length(hits)
  GO_results$Background_count[i] <- length(term_genes[[i]])
  GO_results$Genes[i] <- paste(hits, collapse = "; ")
}

GO_results$GeneRatio <- paste0(GO_results$Count, "/", N_candidate)
GO_results$BgRatio <- paste0(GO_results$Background_count, "/", N_background)
GO_results$Fold_enrichment <- (GO_results$Count / N_candidate) /
  (GO_results$Background_count / N_background)
GO_results$P_value <- phyper(GO_results$Count - 1,
                            GO_results$Background_count,
                            N_background - GO_results$Background_count,
                            N_candidate, lower.tail = FALSE)
GO_results$P_adj <- p.adjust(GO_results$P_value, method = "BH")
GO_results$Significant <- ifelse(GO_results$P_adj < 0.05, "Yes", "No")

GO_results <- GO_results[GO_results$Count > 0, c(
  "GO", "Level", "Description", "Count", "GeneRatio", "BgRatio",
  "Fold_enrichment", "P_value", "P_adj", "Significant", "Genes"
)]
GO_results <- GO_results[order(GO_results$P_adj, GO_results$P_value, GO_results$GO), ]
rownames(GO_results) <- NULL
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
write.csv(GO_results, OUT, row.names = FALSE)
