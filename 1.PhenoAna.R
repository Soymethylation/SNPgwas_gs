library(dplyr)
library(tidyr)
library(lme4)
library(writexl)

# 1.Argument
PHENO_ROOT <- path.expand("~/cly/Pheno")
input_file <- file.path(PHENO_ROOT, "HSW_Block3.csv")
out_dir <- file.path(PHENO_ROOT, "HSW_Block3_out")
tab_dir <- file.path(out_dir, "tables")
bootstrap_prefix <- "bootstrap_hsw_block3"
bootstrap_reps <- 500
bootstrap_seed <- 20260521
bootstrap_trait <- "HSW"
alpha <- 0.05

# 2. Load data
data <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE,
                 colClasses = c(Line = "character", Year = "character", Rep = "character"),
                 na.strings = c("NA", "", "."))
data[c("Line", "Year", "Rep")] <- lapply(data[c("Line", "Year", "Rep")], factor)
traits <- setdiff(names(data), c("Line", "Year", "Rep"))
e <- nlevels(data$Year)
r <- nlevels(data$Rep)
n_gen <- nlevels(data$Line)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

save_table <- function(x, name) {
  write.csv(x, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
}
response_formula <- function(trait, rhs) {
  as.formula(paste(trait, "~", rhs))
}
fit_model <- function(trait, rhs) {
  lmer(response_formula(trait, rhs), data = data, REML = TRUE,
       control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000)))
}
variance_components <- function(model) {
  vc <- as.data.frame(VarCorr(model))
  v <- setNames(vc$vcov, vc$grp)
  out <- v[c("Line", "Year", "Line:Year", "Year:Rep", "Residual")]
  names(out) <- c("V_G", "V_E", "V_GE", "V_Rep", "V_e")
  out
}
heritability <- function(v) {
  unname(v["V_G"] / (v["V_G"] + v["V_GE"] / e + v["V_e"] / (e * r)))
}
p_str <- function(p) {
  ifelse(p < 1e-4, formatC(p, format = "e", digits = 2),
         formatC(p, format = "f", digits = 4))
}
desc_one <- function(v, trait, group) {
  tibble(Trait = trait, Group = group, N = length(v),
         Mean = mean(v), SD = sd(v), SE = sd(v) / sqrt(length(v)),
         Min = min(v), Q1 = unname(quantile(v, 0.25)), Median = median(v),
         Q3 = unname(quantile(v, 0.75)), Max = max(v), CV_pct = 100 * sd(v) / mean(v))
}
cor_one <- function(x, y) {
  ok <- complete.cases(x, y) & is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0)
    return(c(r = NA_real_, p = NA_real_, n = length(x),
             CI_low = NA_real_, CI_high = NA_real_))
  test <- cor.test(x, y, method = "pearson")
  ci <- if (length(test$conf.int) == 2) test$conf.int else c(NA_real_, NA_real_)
  c(r = unname(test$estimate), p = test$p.value, n = length(x),
    CI_low = unname(ci[1]), CI_high = unname(ci[2]))
}
# 3. Descriptive statistics
desc_all <- bind_rows(lapply(traits, function(tr) desc_one(data[[tr]], tr, "Overall")))
desc_year <- bind_rows(lapply(traits, function(tr) {
  bind_rows(lapply(sort(unique(data$Year)), function(yy)
    desc_one(data[[tr]][data$Year == yy], tr, yy)))
}))
desc_tab <- bind_rows(desc_all, desc_year) %>%
  mutate(across(c(Mean, SD, SE, Min, Q1, Median, Q3, Max, CV_pct), ~ round(.x, 3))) %>%
  arrange(Trait, Group)
save_table(desc_tab, "01_descriptive")

# 4. Pearson correlations between years
cor_years <- list()
yrs <- sort(unique(as.character(data$Year)))
for (tr in traits) {
  wy <- data %>% filter(!is.na(.data[[tr]])) %>%
    group_by(Line, Year) %>% summarise(v = mean(.data[[tr]]), .groups = "drop") %>%
    pivot_wider(names_from = Year, values_from = v)
  if (length(yrs) < 2) next
  for (i in 1:(length(yrs) - 1)) for (j in (i + 1):length(yrs)) {
    s <- cor_one(wy[[yrs[i]]], wy[[yrs[j]]])
    cor_years[[length(cor_years) + 1]] <- tibble(
      Trait = tr, Year1 = yrs[i], Year2 = yrs[j], Method = "pearson",
      r = round(as.numeric(s["r"]), 4), P = as.numeric(s["p"]),
      P_txt = p_str(as.numeric(s["p"])), N = as.integer(s["n"]),
      Sig = ifelse(is.na(P), "", ifelse(P < 0.001, "***",
                 ifelse(P < 0.01, "**", ifelse(P < alpha, "*", "ns")))))
  }
}
cor_years_tab <- if (length(cor_years)) bind_rows(cor_years) else
  tibble(Note = "Only one environment; no between-year correlations")
save_table(cor_years_tab, "03_cor_years")

# 5. Blocked ANOVA with year treated as fixed
anova_tab <- bind_rows(lapply(traits, function(tr) {
  form <- response_formula(tr, "Year + Year:Rep + Line + Line:Year")
  a <- as.data.frame(anova(lm(form, data = data)))[, c("Df", "Sum Sq", "Mean Sq")]
  a$Source <- rownames(a); rownames(a) <- NULL
  a$Source <- sub("^Year:Line$", "Line:Year", a$Source)
  a$Source <- sub("^Rep:Year$", "Year:Rep", a$Source)
  a$Trait <- tr
  a$Pct_SS <- 100 * a$`Sum Sq` / sum(a$`Sum Sq`)
  denom <- c(Year="Year:Rep", `Year:Rep`="Residuals",
             Line="Line:Year", `Line:Year`="Residuals")
  a$Denominator <- unname(denom[a$Source])
  a$F_design <- NA_real_; a$P_design <- NA_real_
  a$ANOVA_note <- "Separate blocked Type I ANOVA; Year fixed; use F_design and P_design"
  for (k in seq_len(nrow(a))) {
    den <- a$Denominator[k]
    if (is.na(den)) next
    rr <- a[a$Source == den, , drop=FALSE]
    a$F_design[k] <- a$`Mean Sq`[k] / rr$`Mean Sq`[1]
    a$P_design[k] <- pf(a$F_design[k], a$Df[k], rr$Df[1], lower.tail = FALSE)
  }
  a
}))
save_table(anova_tab, "04_anova")


# 6. BLUPs, variance components and REML likelihood ratio tests
random_terms <- c(E = "(1|Year)", G = "(1|Line)",
                  GE = "(1|Line:Year)", Rep = "(1|Year:Rep)")
blup_list <- list()
vc_list <- list()
lrt_list <- list()
random_models <- list()

for (tr in traits) {
  m_random <- fit_model(tr, paste("1 +", paste(random_terms, collapse = " + ")))
  random_models[[tr]] <- m_random

  overall_mean <- unname(fixef(m_random)["(Intercept)"])
  line_effects <- ranef(m_random)$Line
  blup_list[[tr]] <- tibble(
    Trait = tr, Line = rownames(line_effects),
    BLUP = unname(overall_mean + line_effects[, 1])
  ) %>% left_join(
    data %>% group_by(Line) %>% summarise(Mean_overall = mean(.data[[tr]], na.rm = TRUE), .groups = "drop"),
    by = "Line"
  )

  v <- variance_components(m_random)
  vc_list[[tr]] <- tibble(
    Trait = tr, N_gen = n_gen, N_year = e, N_obs = nrow(data), r = r,
    V_G = v["V_G"], V_E = v["V_E"], V_GE = v["V_GE"],
    V_Rep = v["V_Rep"], V_e = v["V_e"], V_Total = sum(v),
    H2 = heritability(v),
    Pct_VG = 100 * v["V_G"] / sum(v), Pct_VE = 100 * v["V_E"] / sum(v),
    Pct_VGE = 100 * v["V_GE"] / sum(v), Pct_VRep = 100 * v["V_Rep"] / sum(v),
    Pct_Ve = 100 * v["V_e"] / sum(v),
    Model = "Year_random_block",
    Formula = paste(deparse(formula(m_random)), collapse = "")
  )

  lrt_list[[tr]] <- bind_rows(lapply(c("G", "E", "GE"), function(effect) {
    reduced_terms <- random_terms[names(random_terms) != effect]
    m_reduced <- fit_model(tr, paste("1 +", paste(reduced_terms, collapse = " + ")))
    ll_full <- logLik(m_random)
    ll_reduced <- logLik(m_reduced)
    lr <- max(0, 2 * (as.numeric(ll_full) - as.numeric(ll_reduced)))
    df <- attr(ll_full, "df") - attr(ll_reduced, "df")
    p <- pchisq(lr, df = df, lower.tail = FALSE)
    tibble(Trait = tr, Effect = c(G = "G", E = "E", GE = "GxE")[[effect]],
           LR = lr, Df = df, P_chisq = p, P_boundary_mix = ifelse(lr == 0, 1, 0.5 * p),
           Test = "REML LRT; P_boundary_mix uses 0.5 chi-square(0) + 0.5 chi-square(1)")
  }))
}
blup_all <- bind_rows(blup_list)
vc_all <- bind_rows(vc_list)
lrt_all <- bind_rows(lrt_list)
save_table(blup_all, "05_blup")
save_table(lrt_all, "10_reml_lrt")

# Annual means for GWAS
year_means_all <- data %>%
  group_by(Line, Year) %>%
  summarise(across(all_of(traits), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(cols = all_of(traits), names_to = "Trait", values_to = "Mean") %>%
  select(Trait, Line, Year, Mean)
save_table(year_means_all, "07_year_means")

# Pearson correlations between BLUPs and annual accession means
blup_year_data <- year_means_all %>%
  left_join(blup_all %>% select(Trait, Line, BLUP), by = c("Trait", "Line"))
blup_year_cor <- bind_rows(lapply(traits, function(tr) {
  bind_rows(lapply(yrs, function(yy) {
    dd <- blup_year_data %>% filter(Trait == tr, Year == yy)
    s <- cor_one(dd$Mean, dd$BLUP)
    tibble(Trait = tr, Year = as.character(yy), Method = "pearson",
           r = unname(s["r"]), P = unname(s["p"]), N = as.integer(s["n"]),
           CI_low = unname(s["CI_low"]), CI_high = unname(s["CI_high"]),
           P_txt = p_str(P),
           Sig = case_when(is.na(P) ~ "", P < 0.001 ~ "***", P < 0.01 ~ "**",
                           P < alpha ~ "*", TRUE ~ "ns"))
  }))
}))
save_table(blup_year_cor, "08_cor_blup_years")

# 7. Parametric bootstrap of the same REML model
m_bootstrap <- random_models[[bootstrap_trait]]
bootstrap_stat <- function(model) {
  v <- variance_components(model)
  c(v, H2 = heritability(v))
}
bootstrap_random <- bootMer(
  m_bootstrap, bootstrap_stat, nsim = bootstrap_reps, seed = bootstrap_seed,
  use.u = FALSE, type = "parametric"
)
bootstrap_summary <- function(boot, statistic) {
  x <- boot$t[, statistic]
  x <- x[is.finite(x)]
  point <- unname(boot$t0[statistic])
  ci <- if (length(x)) quantile(x, c(0.025, 0.975)) else c(NA_real_, NA_real_)
  se <- sd(x)
  tibble(Trait = bootstrap_trait, Model = "Year_random_block", Metric = statistic, Point = point,
         Boot_mean = mean(x), Boot_SE = se,
         Bias = mean(x) - point,
         CI_low = unname(ci[1]), CI_high = unname(ci[2]), CI_width = unname(diff(ci)),
         CI_method = "Parametric bootstrap percentile (95%)",
         B_requested = bootstrap_reps, B_ok = length(x), Seed = bootstrap_seed)
}
bs_h2ci_summary <- bind_rows(lapply(names(bootstrap_random$t0), function(statistic)
  bootstrap_summary(bootstrap_random, statistic)))
v_bootstrap <- variance_components(m_bootstrap)
bs_h2ci_design <- tibble(
  Trait = bootstrap_trait, File = basename(input_file), N_gen = n_gen, N_obs = nrow(data),
  Model = "Year_random_block", Formula = paste(deparse(formula(m_bootstrap)), collapse = ""),
  E = e, r_design = r, H2 = heritability(v_bootstrap),
  V_G = v_bootstrap["V_G"], V_E = v_bootstrap["V_E"], V_GE = v_bootstrap["V_GE"],
  V_Rep = v_bootstrap["V_Rep"], V_e = v_bootstrap["V_e"],
  H2_formula = "V_G / (V_G + V_GE/E + V_e/(E*r_design))",
  B = bootstrap_reps, Seed = bootstrap_seed
)
bs_replicates <- bind_cols(
  tibble(Trait = bootstrap_trait, Boot = seq_len(bootstrap_reps)),
  as_tibble(bootstrap_random$t)
)
h2_ci <- bs_h2ci_summary %>% filter(Metric == "H2") %>%
  transmute(Trait, H2_CI_low = CI_low, H2_CI_high = CI_high, H2_B_ok = B_ok)
vc_all <- left_join(vc_all, h2_ci, by = "Trait")
save_table(vc_all, "06_varcomp_h2")
write.csv(bs_h2ci_summary, file.path(tab_dir, paste0(bootstrap_prefix, "_summary.csv")),
          row.names = FALSE, na = "")
write.csv(bs_h2ci_design, file.path(tab_dir, paste0(bootstrap_prefix, "_design.csv")),
          row.names = FALSE, na = "")
write.csv(bs_replicates, file.path(tab_dir, paste0(bootstrap_prefix, "_replicates.csv")),
          row.names = FALSE, na = "")
write_xlsx(list(Summary = bs_h2ci_summary, Design = bs_h2ci_design,
                Replicates = bs_replicates), file.path(tab_dir, paste0(bootstrap_prefix, ".xlsx")))

write_xlsx(
  list(Descriptive = desc_tab, Cor_years = cor_years_tab,
       ANOVA = anova_tab, BLUP = blup_all, Cor_BLUP_years = blup_year_cor,
       VarComp_H2 = vc_all, REML_LRT = lrt_all,
       H2CI_Summary = bs_h2ci_summary, H2CI_Design = bs_h2ci_design,
       H2CI_Replicates = bs_replicates),
  file.path(out_dir, "PhenoAna_results.xlsx")
)
