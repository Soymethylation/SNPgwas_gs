#!/usr/bin/env Rscript
THREADS <- 8
Sys.setenv(OMP_NUM_THREADS=THREADS, OPENBLAS_NUM_THREADS=THREADS, MKL_NUM_THREADS=THREADS)
library(BWGS)

PREDICTORS <- c(LASSO="predict_Lasso", BA="predict_BA", BB="predict_BB",
                BC="predict_BC", BL="predict_BL", BRR="predict_BRR",
                EGBLUP="predict_EGBLUP", EN="predict_ElasticNet", RF="predict_RF",
                RKHS="predict_RKHS", RR="predict_RR")
PANELS <- c("All", "Sig", "Sta")
NFOLD <- 10
NREP <- 500
SEED <- 20260624
DNA_ROOT <- path.expand("~/cly/Geno")
root <- normalizePath(file.path(DNA_ROOT, "MP/GS/HSW"), mustWork=TRUE)

input <- file.path(root, "input")
pheno <- read.delim(file.path(input, "MP_BLUP.tsv"), colClasses=c(Line="character"), check.names=FALSE)
folds <- read.delim(file.path(input, "CV_Folds.tsv"), colClasses=c(Line="character"), check.names=FALSE)
ids <- pheno$Line
y <- setNames(pheno$HSW_BLUP, ids)
fold_ids <- split(folds$Line, paste(folds$Repeat, folds$Fold, sep="/"))

if (requireNamespace("RhpcBLASctl", quietly=TRUE)) {
  RhpcBLASctl::blas_set_num_threads(THREADS)
  RhpcBLASctl::omp_set_num_threads(THREADS)
}

read_genotype <- function(panel) {
  con <- gzfile(file.path(input, paste0(panel, ".vcf.gz")), "rt")
  on.exit(close(con))
  repeat {
    line <- readLines(con, n=1L)
    if (!length(line)) stop("Missing VCF header: ", panel)
    if (startsWith(line, "#CHROM")) break
  }
  samples <- strsplit(line, "\t", fixed=TRUE)[[1]][-(1:9)]
  vcf <- read.delim(con, header=FALSE, sep="\t", colClasses="character",
                    quote="", comment.char="", check.names=FALSE)
  gt <- sub(":.*", "", as.matrix(vcf[, -(1:9), drop=FALSE]))
  gt <- gsub("|", "/", gt, fixed=TRUE)
  codes <- c("0/0"=-1, "0/1"=0, "1/0"=0, "1/1"=1)
  geno <- t(matrix(unname(codes[gt]), nrow=nrow(vcf)))
  dimnames(geno) <- list(samples, vcf[[3L]])
  geno <- geno[ids, , drop=FALSE]
  if (anyNA(geno)) stop("Invalid GT: ", panel)
  geno
}

read_predictions <- function(path) {
  d <- read.delim(path, colClasses=c(Line="character", Model="character"), check.names=FALSE)
  split(d, d$Model)
}

fit_model <- function(model, geno, train, test) {
  tr <- geno[train, , drop=FALSE]
  te <- geno[test, , drop=FALSE]
  fit <- getFromNamespace(PREDICTORS[[model]], "BWGS")
  ans <- as.matrix(fit(phenoTrain=y[train], genoTrain=tr, FixedTrain="NULL",
                       genoPred=te, FixedPred="NULL"))
  if (nrow(ans) != length(test)) stop("Unexpected prediction count")
  rn <- rownames(ans)
  if (!is.null(rn) && all(test %in% rn)) {
    ans <- ans[test, , drop=FALSE]
  } else if (!is.null(rn) && !identical(rn, as.character(seq_len(length(test))))) {
    stop("Unexpected BWGS prediction row names")
  }
  pred <- as.numeric(ans[, 1])
  if (any(!is.finite(pred))) stop("Nonfinite prediction")
  data.frame(Line=test, Model=model, Observed=unname(y[test]), Predicted=pred,
             stringsAsFactors=FALSE)
}

run_fold <- function(panel, geno, rep, fold) {
  test <- fold_ids[[paste(rep, fold, sep="/")]]
  train <- ids[!ids %in% test]
  directory <- file.path(root, "BWGS", panel, sprintf("R%03d", rep))
  dir.create(directory, recursive=TRUE, showWarnings=FALSE)
  path <- file.path(directory, sprintf("F%02d.tsv", fold))
  done <- list()
  work <- tempfile("bwgs_fold_")
  dir.create(work)
  old <- getwd()
  on.exit({setwd(old); unlink(work, recursive=TRUE)}, add=TRUE)
  setwd(work)
  errors <- character()
  for (model in names(PREDICTORS)) {
    set.seed(SEED + 1000*rep + 20*fold + match(model, names(PREDICTORS)))
    result <- tryCatch({
      sink(file.path(work, paste0(model, ".log")))
      tryCatch(fit_model(model, geno, train, test), finally=sink())
    }, error=function(e) e)
    if (inherits(result, "error")) {
      errors <- c(errors, paste(model, conditionMessage(result), sep="\t"))
    } else {
      done[[model]] <- result
    }
  }
  d <- if (length(done)) do.call(rbind, done) else
    data.frame(Line=character(), Model=character(), Observed=numeric(), Predicted=numeric())
  write.table(d, path, sep="\t", row.names=FALSE, quote=FALSE, na="NA")
  if (length(errors)) {
    writeLines(errors, sub("\\.tsv$", ".failed.log", path))
    message(panel, " R", rep, " F", fold, ": ", paste(errors, collapse="; "))
  }
  length(done) == length(PREDICTORS)
}

METRICS <- c("PCC", "R2", "RMSE", "MAE", "R2_predictive")
evaluate <- function(y, p) {
  r <- if (length(y)>=3 && diff(range(y))>0 && diff(range(p))>0) cor(y, p) else NA_real_
  sst <- sum((y-mean(y))^2)
  e <- p-y
  c(PCC=r, R2=r^2, RMSE=sqrt(mean(e^2)), MAE=mean(abs(e)),
    R2_predictive=if (sst>0) 1-sum(e^2)/sst else NA_real_)
}

collect <- function() {
  out <- file.path(root, "BWGS")
  models <- names(PREDICTORS)
  n <- length(ids)
  set.seed(SEED)
  boot_ids <- matrix(sample.int(n, n*10000, replace=TRUE), nrow=n)
  paths <- file.path(out, c("predictions.tsv.gz", "metrics_by_fold.csv", "metrics_by_repeat.csv"))
  con <- list(gzfile(paste0(paths[1], ".tmp"), "wt"), file(paste0(paths[2], ".tmp"), "wt"),
              file(paste0(paths[3], ".tmp"), "wt"))
  headers <- list(c("Backend", "Panel", "Repeat", "Fold", "Line", "Model", "Observed", "Predicted"),
                  c("Backend", "Panel", "Repeat", "Fold", "Model", "N_sample", METRICS),
                  c("Backend", "Panel", "Model", "Repeat", "N_sample", METRICS))
  writeLines(paste(headers[[1]], collapse="\t"), con[[1]])
  for (i in 2:3) writeLines(paste(headers[[i]], collapse=","), con[[i]])
  summary <- list()
  for (panel in PANELS) {
    sums <- matrix(0, n, length(models), dimnames=list(ids, models))
    complete <- setNames(integer(length(models)), models)
    fold_count <- complete
    rep_metrics <- array(NA_real_, c(NREP, length(METRICS), length(models)),
                         dimnames=list(NULL, METRICS, models))
    for (rep in seq_len(NREP)) {
      pred <- matrix(NA_real_, n, length(models), dimnames=list(ids, models))
      for (fold in seq_len(NFOLD)) {
        path <- file.path(out, panel, sprintf("R%03d", rep), sprintf("F%02d.tsv", fold))
        for (z in read_predictions(path)) {
          m <- z$Model[1]
          fold_count[m] <- fold_count[m]+1L
          pred[z$Line, m] <- z$Predicted
          write.table(cbind(Backend="BWGS", Panel=panel, Repeat=rep, Fold=fold, z), con[[1]],
                      sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
          stats <- evaluate(z$Observed, z$Predicted)
          write.table(data.frame(Backend="BWGS", Panel=panel, Repeat=rep, Fold=fold, Model=m,
                                 N_sample=nrow(z), as.list(stats)), con[[2]], sep=",", row.names=FALSE, col.names=FALSE)
        }
      }
      for (m in models) {
        p <- pred[, m]
        if (anyNA(p)) next
        stats <- evaluate(y, p)
        sums[, m] <- sums[, m]+p
        complete[m] <- complete[m]+1L
        rep_metrics[rep, , m] <- stats
        write.table(data.frame(Backend="BWGS", Panel=panel, Model=m, Repeat=rep, N_sample=n,
                               as.list(stats)), con[[3]], sep=",", row.names=FALSE, col.names=FALSE)
      }
    }
    for (m in models) {
      nr <- complete[m]
      row <- data.frame(Backend="BWGS", Panel=panel, Model=m, N_sample=n,
                        N_SNP=marker_counts[[panel]], N_fold=NFOLD, N_repeat=NREP,
                        N_fold_complete=unname(fold_count[m]), N_repeat_complete=unname(nr), Complete=nr==NREP)
      global <- setNames(rep(NA_real_, length(METRICS)), METRICS)
      boot <- matrix(NA_real_, length(METRICS), 1L, dimnames=list(METRICS, NULL))
      if (nr>0) {
        p <- sums[, m]/nr
        global <- evaluate(y, p)
        boot <- vapply(seq_len(ncol(boot_ids)), function(b) {
          i <- boot_ids[, b]
          evaluate(y[i], p[i])
        }, global)
      }
      for (k in METRICS) {
        v <- rep_metrics[, k, m]
        v <- v[is.finite(v)]
        b <- boot[k, ]; b <- b[is.finite(b)]
        ci <- if (length(b)) quantile(b, c(.025, .975), names=FALSE) else rep(NA_real_, 2L)
        row[[paste0(k, "_Global")]] <- global[k]
        row[[paste0(k, "_CI95_Lower")]] <- ci[1]
        row[[paste0(k, "_CI95_Upper")]] <- ci[2]
        row[[paste0(k, "_Mean")]] <- if (length(v)) mean(v) else NA_real_
        row[[paste0(k, "_SD")]] <- sd(v)
        row[[paste0(k, "_Repeat_N")]] <- length(v)
      }
      summary[[length(summary)+1L]] <- row
    }
  }
  lapply(con, close)
  stopifnot(all(file.rename(paste0(paths, ".tmp"), paths)))
  write.csv(do.call(rbind, summary), file.path(out, "final_results.csv"), row.names=FALSE, na="NA")
}

all_ok <- TRUE
marker_counts <- setNames(integer(length(PANELS)), PANELS)
for (panel in PANELS) {
  geno <- read_genotype(panel)
  marker_counts[panel] <- ncol(geno)
  for (rep in seq_len(NREP)) {
    for (fold in seq_len(NFOLD)) {
      ok <- run_fold(panel, geno, rep, fold)
      all_ok <- all_ok && ok
    }
    message(panel, " R", rep, "/", NREP)
  }
  rm(geno)
  gc()
}
collect()
if (!all_ok) quit(status=1)
