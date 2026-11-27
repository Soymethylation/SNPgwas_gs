#!/usr/bin/env Rscript
THREADS <- 8
Sys.setenv(OMP_NUM_THREADS=THREADS, OPENBLAS_NUM_THREADS=THREADS, MKL_NUM_THREADS=THREADS)
library(BWGS)
if (requireNamespace("RhpcBLASctl", quietly=TRUE)) {
  RhpcBLASctl::blas_set_num_threads(THREADS)
  RhpcBLASctl::omp_set_num_threads(THREADS)
}

SEED <- 20260624
ROOT <- path.expand("~/cly/Geno/MP/GS/HSW")
OUT <- file.path(ROOT, "External")
POPS <- c("VP", "PubHLJ", "PubHN")
PANELS <- c("All", "Sig", "Sta")
PREDICTORS <- c(LASSO="predict_Lasso", BA="predict_BA", BB="predict_BB",
                BC="predict_BC", BL="predict_BL", BRR="predict_BRR",
                EGBLUP="predict_EGBLUP", EN="predict_ElasticNet", RF="predict_RF",
                RKHS="predict_RKHS", RR="predict_RR")
pheno <- read.delim(file.path(ROOT, "input", "MP_BLUP.tsv"), colClasses=c(Line="character"))
y <- setNames(pheno$HSW_BLUP, pheno$Line)

read_genotype <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  repeat {
    line <- readLines(con, n=1L)
    if (!length(line)) stop("Missing VCF header")
    if (startsWith(line, "#CHROM")) break
  }
  samples <- strsplit(line, "\t", fixed=TRUE)[[1]][-(1:9)]
  vcf <- read.delim(con, header=FALSE, sep="\t", colClasses="character",
                    quote="", comment.char="", check.names=FALSE)
  gt <- gsub("|", "/", sub(":.*", "", as.matrix(vcf[, -(1:9), drop=FALSE])), fixed=TRUE)
  codes <- c("0/0"=-1, "0/1"=0, "1/0"=0, "1/1"=1)
  geno <- t(matrix(unname(codes[gt]), nrow=nrow(vcf)))
  dimnames(geno) <- list(samples, paste(vcf[[1]], vcf[[2]], vcf[[4]], vcf[[5]], sep=":"))
  if (anyNA(geno)) stop("Missing or unsupported GT in ", path)
  geno
}

predict_panel <- function(pop, panel, n_snp, map) {
  folder <- file.path(OUT, "BWGS", pop, panel)
  dir.create(folder, recursive=TRUE, showWarnings=FALSE)
  target <- map$VCF_ID
  if (n_snp > 0) {
    geno <- read_genotype(file.path(OUT, "input", pop, paste0(panel, ".vcf.gz")))
    train <- geno[names(y), , drop=FALSE]
    test <- geno[target, , drop=FALSE]
  }
  old <- getwd()
  on.exit(setwd(old))
  setwd(folder)
  rows <- lapply(names(PREDICTORS), function(model) {
    pred <- rep(NA_real_, length(target))
    if (n_snp > 0) {
      set.seed(SEED + match(model, names(PREDICTORS)))
      pred <- tryCatch({
        fit <- getFromNamespace(PREDICTORS[[model]], "BWGS")
        ans <- as.matrix(fit(phenoTrain=y, genoTrain=train, FixedTrain="NULL",
                             genoPred=test, FixedPred="NULL"))
        if (nrow(ans) != length(target)) stop("Unexpected prediction count")
        if (!is.null(rownames(ans)) && all(target %in% rownames(ans))) {
          ans <- ans[target, , drop=FALSE]
        } else if (!is.null(rownames(ans)) && !identical(rownames(ans), as.character(seq_along(target)))) {
          stop("Unexpected prediction IDs")
        }
        as.numeric(ans[, 1])
      }, error=function(e) {
        writeLines(conditionMessage(e), paste0(model, ".failed.log"))
        rep(NA_real_, length(target))
      })
    }
    data.frame(Backend="BWGS", Population=pop, Panel=panel,
               Model=model, Line=map$Line, N_SNP=n_snp, Predicted=pred)
  })
  do.call(rbind, rows)
}

counts <- read.csv(file.path(OUT, "shared_markers.csv"))
result <- list()
for (pop in POPS) {
  map <- read.csv(file.path(OUT, "input", pop, "sample_map.csv"), colClasses="character")
  for (panel in PANELS) {
    n_snp <- counts$N_SNP[counts$Population == pop & counts$Panel == panel]
    message(pop, " ", panel, " ", n_snp)
    result[[paste(pop, panel)]] <- predict_panel(pop, panel, n_snp, map)
  }
}
write.csv(do.call(rbind, result), file.path(OUT, "BWGS", "external_predictions.csv"), row.names=FALSE)
