library(dplyr)
library(tidyr)
library(readxl)

# 1. Argument
DNA_ROOT <- path.expand("~/cly/Geno")
MP <- file.path(DNA_ROOT, "MP")
PHENO_ROOT <- path.expand("~/cly/Pheno")
phenotype <- "HSW"
GWAS_OUT <- file.path(MP, "GWAS", phenotype)
PHENO_OUT <- file.path(PHENO_ROOT, "HSW_Block3_out")
fileYearMeans <- file.path(PHENO_OUT, "07_year_means.csv")
fileBLUP <- file.path(PHENO_OUT, "05_blup.csv")
fileHMP <- file.path(MP, "Genotype/HMP/MP.diploid.hmp.txt")

# Supply the non-redundant significant QTNs in QTNinfo, column SNP (exact HapMap rs#).
fileQTN <- path.expand("~/cly/Geno/QTNana.xlsx")
qtn_sheet <- "QTNinfo"
out_dir <- file.path(GWAS_OUT, "QTN_t_test_out")
years <- c("CC19", "CC21", "CC22", "CC23", "CC24")
trait_order <- c(years, "BLUP")
min_n <- 15
alpha <- 0.05
overwrite <- FALSE

required <- c(fileQTN, fileYearMeans, fileBLUP, fileHMP)
if (any(!file.exists(required)))
  stop("Missing input: ", paste(required[!file.exists(required)], collapse = ", "))
if (!overwrite && dir.exists(out_dir) && length(list.files(out_dir, all.files = FALSE)))
  stop("Output directory is not empty: ", out_dir, "; set overwrite = TRUE.")

# 2. Unique candidate SNPs
extension <- tolower(tools::file_ext(fileQTN))
qtn_info <- switch(extension,
  xlsx = as.data.frame(read_excel(fileQTN, sheet = qtn_sheet, col_types = "text")),
  xls = as.data.frame(read_excel(fileQTN, sheet = qtn_sheet, col_types = "text")),
  csv = read.csv(fileQTN, check.names = FALSE, colClasses = "character"),
  tsv = read.delim(fileQTN, check.names = FALSE, colClasses = "character"),
  txt = read.delim(fileQTN, check.names = FALSE, colClasses = "character"),
  stop("The QTN file must be xlsx, xls, csv, tsv or tab-delimited txt.")
)
if (!"SNP" %in% names(qtn_info)) stop("The candidate table needs a SNP column.")
qtn_info$SNP <- trimws(qtn_info$SNP)
if (!nrow(qtn_info) || anyNA(qtn_info$SNP) || any(!nzchar(qtn_info$SNP)))
  stop("The candidate table is empty or contains missing SNP IDs.")
qtn <- qtn_info %>% count(SNP, name = "N_GWAS_records") %>% arrange(SNP)

year_means <- read.csv(fileYearMeans, check.names = FALSE, colClasses = "character") %>%
  filter(Trait == phenotype, Year %in% years) %>%
  transmute(Line, Trait = Year, Value = as.numeric(Mean))
blup <- read.csv(fileBLUP, check.names = FALSE, colClasses = "character") %>%
  filter(Trait == phenotype) %>%
  transmute(Line, Trait = "BLUP", Value = as.numeric(BLUP))
phe <- bind_rows(year_means, blup)
if (!all(trait_order %in% phe$Trait))
  stop("Missing phenotype columns/environments: ",
       paste(setdiff(trait_order, phe$Trait), collapse = ", "))
if (anyNA(phe$Line) || any(!nzchar(phe$Line)) || anyDuplicated(phe[c("Line", "Trait")]))
  stop("Phenotype Line IDs must be nonmissing and unique within each year/BLUP.")
phe <- phe %>% pivot_wider(names_from = Trait, values_from = Value)

# 3. Load diploid HapMap
hmp <- read.delim(fileHMP, check.names = FALSE, colClasses = "character",
                  na.strings = c("NA", ""), quote = "", comment.char = "")
if (ncol(hmp) <= 11 || !all(c("rs#", "chrom", "pos") %in% names(hmp)))
  stop("Expected the 11-metadata-column diploid HapMap used by 5.GWAS.")
missing_snps <- setdiff(qtn$SNP, hmp[["rs#"]])
if (length(missing_snps))
  stop("Candidate SNPs absent from HapMap: ", paste(missing_snps, collapse = ", "))
hmp <- hmp[hmp[["rs#"]] %in% qtn$SNP, , drop = FALSE]
if (anyDuplicated(hmp[["rs#"]])) stop("Duplicate candidate SNP IDs in HapMap.")
hmp <- hmp[match(qtn$SNP, hmp[["rs#"]]), , drop = FALSE]
sample_names <- names(hmp)[-(1:11)]
if (anyDuplicated(sample_names)) stop("Duplicate sample IDs in HapMap.")
samples <- intersect(phe$Line, sample_names)
if (!length(samples)) stop("No shared sample IDs between phenotype and HapMap.")
phe <- phe[match(samples, phe$Line), , drop = FALSE]
gt <- as.matrix(hmp[, samples, drop = FALSE])
gt[] <- toupper(gsub("[/|]", "", trimws(gt)))
gt[is.na(gt) | !grepl("^[ACGT]{2}$", gt)] <- NA_character_
gt[] <- paste0(pmin(substr(gt, 1, 1), substr(gt, 2, 2)),
               pmax(substr(gt, 1, 1), substr(gt, 2, 2)))
gt[gt == "NANA"] <- NA_character_
qtn <- qtn %>% mutate(Chr = hmp$chrom, Pos = as.numeric(hmp$pos))
rm(hmp)

# 4. Two-sided Welch tests for all genotype pairs
mean_ci <- function(x) {
  if (length(x) < 2) return(c(NA_real_, NA_real_))
  mean(x) + c(-1, 1) * qt(0.975, length(x) - 1L) * sd(x) / sqrt(length(x))
}
records <- list()
for (i in seq_len(nrow(qtn))) {
  g <- gt[i, ]
  genotypes <- sort(unique(g[!is.na(g)]))
  pairs <- if (length(genotypes) >= 2) combn(genotypes, 2, simplify = FALSE) else
    list(c(NA_character_, NA_character_))
  for (pr in pairs) for (tc in trait_order) {
    y <- phe[[tc]]
    x1 <- y[!is.na(g) & g == pr[1] & is.finite(y)]
    x2 <- y[!is.na(g) & g == pr[2] & is.finite(y)]
    if (anyNA(pr)) { x1 <- numeric(); x2 <- numeric() }
    ci1 <- mean_ci(x1); ci2 <- mean_ci(x2)
    rec <- tibble(
      SNP = qtn$SNP[i], Chr = qtn$Chr[i], Pos = qtn$Pos[i], Trait = tc,
      Comparison = if (anyNA(pr)) NA_character_ else paste(pr, collapse = " vs "),
      Genotype1 = pr[1], Genotype2 = pr[2], N_G1 = length(x1), N_G2 = length(x2),
      Mean_G1 = if (length(x1)) mean(x1) else NA_real_,
      Mean_G2 = if (length(x2)) mean(x2) else NA_real_,
      SD_G1 = if (length(x1) > 1) sd(x1) else NA_real_,
      SD_G2 = if (length(x2) > 1) sd(x2) else NA_real_,
      CI95_G1_Low = ci1[1], CI95_G1_High = ci1[2],
      CI95_G2_Low = ci2[1], CI95_G2_High = ci2[2],
      Mean_Diff = Mean_G1 - Mean_G2, SE_Diff = NA_real_,
      t_statistic = NA_real_, df = NA_real_,
      CI95_Diff_Low = NA_real_, CI95_Diff_High = NA_real_, p_value = NA_real_,
      Test_Status = "SKIP", Test_Message = "Group size below min_n"
    )
    if (anyNA(pr)) {
      rec$Test_Message <- "Fewer than two genotype groups"
    } else if (length(x1) >= min_n && length(x2) >= min_n) {
      test <- tryCatch(t.test(x1, x2, alternative = "two.sided", var.equal = FALSE,
                              conf.level = 0.95), error = function(e) e)
      if (inherits(test, "error")) {
        rec$Test_Status <- "FAIL"
        rec$Test_Message <- conditionMessage(test)
      } else if (!is.finite(test$p.value)) {
        rec$Test_Status <- "FAIL"
        rec$Test_Message <- "Undefined Welch P value"
      } else {
        rec$SE_Diff <- sqrt(var(x1) / length(x1) + var(x2) / length(x2))
        rec$t_statistic <- unname(test$statistic)
        rec$df <- unname(test$parameter)
        rec$CI95_Diff_Low <- test$conf.int[1]
        rec$CI95_Diff_High <- test$conf.int[2]
        rec$p_value <- test$p.value
        rec$Test_Status <- "OK"
        rec$Test_Message <- ""
      }
    }
    records[[length(records) + 1L]] <- rec
  }
}
out <- bind_rows(records)

# 5. One BH family: all valid SNP x genotype-pair x year/BLUP tests
valid <- out$Test_Status == "OK" & is.finite(out$p_value)
out$p_adj_BH <- NA_real_
out$p_adj_BH[valid] <- p.adjust(out$p_value[valid], method = "BH")
out <- out %>% mutate(
  Significant_raw = !is.na(p_value) & p_value < alpha,
  Significant_BH = !is.na(p_adj_BH) & p_adj_BH < alpha,
  Significance = case_when(is.na(p_adj_BH) ~ "NA", p_adj_BH < 0.001 ~ "***",
                          p_adj_BH < 0.01 ~ "**", p_adj_BH < alpha ~ "*", TRUE ~ "NS"),
  Trait = factor(Trait, levels = trait_order)
) %>% arrange(SNP, Trait, Genotype1, Genotype2) %>% mutate(Trait = as.character(Trait))

# 6. Five years + BLUP
min_valid <- function(x) if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
by_trait <- out %>% group_by(SNP, Trait) %>% summarise(
  N_tests = sum(Test_Status == "OK"), Any_sig_raw = any(Significant_raw),
  Any_sig_BH = any(Significant_BH), Min_p_adj_BH = min_valid(p_adj_BH), .groups = "drop"
)
same_pair <- out %>% filter(!is.na(Comparison)) %>% group_by(SNP, Comparison) %>%
  summarise(All_six_sig = n_distinct(Trait[Significant_BH]) == length(trait_order),
            .groups = "drop") %>%
  group_by(SNP) %>% summarise(Same_pair_all_sig_BH = any(All_six_sig), .groups = "drop")
qtn_summary <- by_trait %>% group_by(SNP) %>% summarise(
  N_traits_tested = sum(N_tests > 0), N_traits_sig_raw = sum(Any_sig_raw),
  N_traits_sig_BH = sum(Any_sig_BH),
  All_sig_raw = N_traits_sig_raw == length(trait_order),
  All_sig_BH = N_traits_sig_BH == length(trait_order), .groups = "drop"
) %>% left_join(same_pair, by = "SNP") %>%
  mutate(Same_pair_all_sig_BH = coalesce(Same_pair_all_sig_BH, FALSE))
p_wide <- by_trait %>% select(SNP, Trait, Min_p_adj_BH) %>%
  mutate(Trait = factor(Trait, levels = trait_order)) %>%
  pivot_wider(names_from = Trait, values_from = Min_p_adj_BH, names_prefix = "Min_BH_") %>%
  select(SNP, all_of(paste0("Min_BH_", trait_order)))
qtn_summary <- qtn %>% left_join(qtn_summary, by = "SNP") %>% left_join(p_wide, by = "SNP")
reliable <- qtn_summary %>% filter(All_sig_BH)
sig_results <- out %>% filter(SNP %in% reliable$SNP, Significant_BH)
summary_tab <- out %>% group_by(Trait) %>% summarise(
  N_attempted = n(), N_valid_tests = sum(Test_Status == "OK"),
  N_skipped_or_failed = sum(Test_Status != "OK"),
  N_sig_raw = sum(Significant_raw), N_sig_BH = sum(Significant_BH),
  N_SNP_sig_BH = n_distinct(SNP[Significant_BH]), .groups = "drop"
) %>% arrange(match(Trait, trait_order))

# 7. Results
run_info <- tibble(
  Item = c("Phenotype", "QTN_file", "Annual_means_file", "BLUP_file", "HapMap_file",
           "Years_BLUP", "Minimum_group_N", "Alpha", "Test", "BH_family",
           "Reliable_rule", "CI", "N_input_records", "N_unique_SNPs", "N_shared_samples",
           "N_valid_tests_BH", "N_all_sig_raw", "N_all_sig_BH", "R_version",
           "dplyr_version", "tidyr_version", "readxl_version"),
  Value = as.character(c(
    phenotype, fileQTN, fileYearMeans, fileBLUP, fileHMP, paste(trait_order, collapse = ","),
    min_n, alpha, "Two-sided unpaired Welch t-test; all genotype pairs",
    "All valid SNP x genotype-pair x year/BLUP tests pooled once",
    "At least one pair with BH P < alpha in each of five years and BLUP",
    "Pointwise 95%; difference = Mean_G1 - Mean_G2", nrow(qtn_info), nrow(qtn),
    length(samples), sum(valid), sum(qtn_summary$All_sig_raw), nrow(reliable), R.version.string,
    as.character(packageVersion("dplyr")), as.character(packageVersion("tidyr")),
    as.character(packageVersion("readxl"))
  ))
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tables <- list(t_test_results = out, Summary = summary_tab, QTN_summary = qtn_summary,
               Reliable_QTNs = reliable, Sig_results = sig_results,
               Input_QTN = qtn_info, Run_info = run_info)
for (nm in names(tables))
  write.csv(tables[[nm]], file.path(out_dir, paste0(nm, ".csv")), row.names = FALSE, na = "")
message("Unique SNPs: ", nrow(qtn), "; valid Welch tests: ", sum(valid),
        "; all six significant (global BH): ", nrow(reliable))
message("Results: ", out_dir)
