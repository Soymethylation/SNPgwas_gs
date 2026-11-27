#!/usr/bin/env Rscript
ROOT <- path.expand("~/cly/Geno/MP/GS/HSW")
OUT <- file.path(ROOT, "External")
PHENO_ROOT <- path.expand("~/cly/Pheno")
POPS <- c("VP", "PubHLJ", "PubHN")
BACKENDS <- c("JX", "BWGS")

observed <- do.call(rbind, lapply(POPS, function(pop) {
  d <- read.table(file.path(PHENO_ROOT, paste0(pop, "_HSW.txt")), header=TRUE,
                  check.names=FALSE, colClasses="character", na.strings=c("NA", "NaN", ""))
  do.call(rbind, lapply(names(d)[-1L], function(trait) {
    data.frame(Population=pop, Line=d[[1L]], Phenotype=trait, Observed=as.numeric(d[[trait]]))
  }))
}))

predictions <- do.call(rbind, lapply(BACKENDS, function(b) {
  read.csv(file.path(OUT, b, "external_predictions.csv"), colClasses=c(Line="character"))
}))
dat <- merge(predictions, observed, by=c("Population", "Line"))
dat <- dat[, c("Backend", "Population", "Phenotype", "Panel", "Model", "Line", "N_SNP", "Observed", "Predicted")]
dat$Error <- dat$Predicted - dat$Observed
write.csv(dat, file.path(OUT, "external_predictions_observed.csv"), row.names=FALSE)

summarize <- function(d) {
  keep <- is.finite(d$Observed) & is.finite(d$Predicted)
  y <- d$Observed[keep]
  p <- d$Predicted[keep]
  n <- length(y)
  result <- d[1, c("Backend", "Population", "Phenotype", "Panel", "Model", "N_SNP")]
  result$N_target <- nrow(d)
  result$N_sample <- n
  result$PCC <- NA_real_
  result$PCC_P <- NA_real_
  if (n >= 3 && sd(y) > 0 && sd(p) > 0) {
    test <- cor.test(y, p, method="pearson")
    result$PCC <- unname(test$estimate)
    result$PCC_P <- test$p.value
  }
  e <- p-y
  result$RMSE <- if (n > 0) sqrt(mean(e^2)) else NA_real_
  result$MAE <- if (n > 0) mean(abs(e)) else NA_real_
  result$Bias <- if (n > 0) mean(e) else NA_real_
  result
}

groups <- split(dat, interaction(dat$Backend, dat$Population, dat$Phenotype, dat$Panel, dat$Model, drop=TRUE))
metrics <- do.call(rbind, lapply(groups, summarize))
bh <- function(p) {
  valid <- is.finite(p)
  p[valid] <- p.adjust(p[valid], method="BH")
  p
}
metrics$PCC_P_BH <- bh(metrics$PCC_P)
metrics$PCC_significant <- ifelse(is.na(metrics$PCC_P_BH), NA, metrics$PCC_P_BH < .05)
write.csv(metrics, file.path(OUT, "external_metrics.csv"), row.names=FALSE)
