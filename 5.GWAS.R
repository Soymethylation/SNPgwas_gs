library(mrMLM)
library(GAPIT)
library(IIIVmrMLM)

# 1.Path
DNA_ROOT <- path.expand("~/cly/Geno")
MP <- file.path(DNA_ROOT, "MP")
fileHMP <- file.path(MP, "Genotype/HMP/MP.diploid.hmp.txt")
plinkGeno <- file.path(MP, "Genotype/PLINK/MP")
fileQ <- file.path(MP, "PopStr/GWAS/MP.Q.full.tsv")
PHENO_ROOT <- path.expand("~/cly/Pheno")
PHENO_OUT <- file.path(PHENO_ROOT, "HSW_Block3_out")
fileYearMeans <- file.path(PHENO_OUT, "07_year_means.csv")
fileBLUP <- file.path(PHENO_OUT, "05_blup.csv")
phenotype <- "HSW"
OUT <- file.path(MP, "GWAS", phenotype)

# 2.Argument
years <- c("CC19", "CC21", "CC22", "CC23", "CC24")
env_traits <- 1
run_multi_env <- TRUE
seed <- 20260610
mr_methods <- c("mrMLM", "FASTmrEMMA")
gapit_models <- c("FarmCPU", "BLINK")

for (d in c("input", "mrMLM", "BLUPmrMLM", "GAPIT",
            "IIIVmrMLM/Multi_env")) {
    dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
}
OUT <- normalizePath(OUT, winslash = "/")
INPUT <- file.path(OUT, "input")

# 3.HapMap and numeric genotype
hmp <- read.delim(fileHMP, header = TRUE, check.names = FALSE,
                  colClasses = "character", na.strings = NULL,
                  quote = "", comment.char = "")
fileGen_HMP <- file.path(INPUT, "MP.diploid.hmp.csv")
write.csv(hmp, fileGen_HMP, row.names = FALSE, quote = FALSE, na = "NA")

gt <- as.matrix(hmp[, -(1:11), drop = FALSE])
num <- matrix(0L, nrow(gt), ncol(gt), dimnames = dimnames(gt))
code1 <- character(nrow(gt))
for (i in seq_len(nrow(gt))) {
    homo <- gt[i, ] %in% c("AA", "CC", "GG", "TT")
    base <- if (any(homo)) substr(gt[i, which(homo)[1]], 1, 1) else
        substr(hmp[i, 2], 1, 1)
    code1[i] <- base
    num[i, homo] <- ifelse(gt[i, homo] == paste0(base, base), 1L, -1L)
}
gen_num <- data.frame(hmp[, c(1, 3, 4)], code1, num, check.names = FALSE)
colnames(gen_num)[1:4] <- c("rs#", "chrom", "pos", "genotype for code 1")
fileGen_NUM <- file.path(INPUT, "MP.numeric.csv")
write.csv(gen_num, fileGen_NUM, row.names = FALSE, quote = FALSE, na = "NA")
rm(gt, num, gen_num)

# 4.Annual means and across-year BLUP
year_means <- read.csv(fileYearMeans, check.names = FALSE,
                        colClasses = c(Line = "character", Year = "character"),
                        na.strings = c("NA", ""))
blup <- read.csv(fileBLUP, check.names = FALSE,
                 colClasses = c(Line = "character"), na.strings = c("NA", ""))
year_means <- year_means[year_means$Trait == phenotype, , drop = FALSE]
blup <- blup[blup$Trait == phenotype, , drop = FALSE]
if (!nrow(blup) || !nrow(year_means))
    stop("No phenotype records for ", phenotype, " in ", PHENO_OUT)
if (!all(years %in% year_means$Year))
    stop("Missing annual means for: ", paste(setdiff(years, year_means$Year), collapse = ", "))
phe <- data.frame(blup$Line, check.names = FALSE)
colnames(phe)[1] <- "<Phenotype>"
for (yy in years) {
    y <- year_means[year_means$Year == yy, , drop = FALSE]
    phe[[yy]] <- y$Mean[match(phe[[1]], y$Line)]
}
phe_env <- phe
colnames(phe_env)[-1] <- paste0(phenotype, seq_along(years))
phe[["BLUP"]] <- blup$BLUP[match(phe[[1]], blup$Line)]
traits <- seq_len(ncol(phe) - 1)
n_env <- length(years)
filePhe <- file.path(INPUT, "HSW_YearBLUP.csv")
filePhe_env <- file.path(INPUT, "HSW_3VEnv.csv")
write.csv(phe, filePhe, row.names = FALSE, quote = FALSE, na = "NA")
write.csv(phe_env, filePhe_env, row.names = FALSE, quote = FALSE, na = "NA")

# 5.Q matrix
Q <- read.delim(fileQ, check.names = FALSE, stringsAsFactors = FALSE,
                colClasses = c(FID = "character", IID = "character"))
Q <- Q[, -1, drop = FALSE]
colnames(Q)[1] <- "<ID>"
q_header <- c("<PopStr>", rep("", ncol(Q) - 1))
filePS_Q <- file.path(INPUT, paste0("MP_AdmixtureQ", ncol(Q) - 1, ".csv"))
write.table(rbind(q_header, colnames(Q), as.matrix(Q)), filePS_Q,
            sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
Q_GAPIT <- Q
colnames(Q_GAPIT)[1] <- "Taxa"
write.table(Q_GAPIT, file.path(INPUT, "MP_Qmatrix_GAPIT.txt"), sep = "\t",
            quote = FALSE, row.names = FALSE)
# Use K-1 Q columns with the model intercept
Q_CV <- if (ncol(Q_GAPIT) > 2) Q_GAPIT[, -ncol(Q_GAPIT), drop = FALSE] else NULL
if (is.null(Q_CV)) filePS_Q <- NULL
HSWdata <- phe
colnames(HSWdata)[1] <- "Taxa"
write.table(HSWdata, file.path(INPUT, "HSW_YearBLUP_GAPIT.txt"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "NA")

# 6.mrMLM
set.seed(seed)
mrMLM::mrMLM(
    fileGen = fileGen_HMP,
    Genformat = "Hmp",
    filePhe = filePhe,
    filePS = filePS_Q,
    PopStrType = "Q",
    method = mr_methods,
    CriLOD= 3,
    Likelihood = "REML",
    trait = traits,
    fileKin = NULL,
    Bootstrap = TRUE,
    DrawPlot = TRUE,
    Plotformat = "jpeg",
    dir = paste0(OUT, "/mrMLM/")
)

# 7.BLUPmrMLM
set.seed(seed)
mrMLM::BLUPmrMLM(
    fileGen = fileGen_NUM,
    filePhe = filePhe,
    fileKin = NULL,
    trait = traits,
    trait_NA = anyNA(phe[, traits + 1, drop = FALSE]),
    midresult.output = TRUE,
    dir = paste0(OUT, "/BLUPmrMLM/MPhsw")
)

# 8.IIIVmrMLM: Multi_env
if (run_multi_env) {
    set.seed(seed)
    IIIVmrMLM::IIIVmrMLM(
        fileGen = plinkGeno,
        filePhe = filePhe_env,
        fileKin = NULL,
        filePS = filePS_Q,
        PopStrType = "Q",
        method = "Multi_env",
        trait = env_traits,
        n.en = n_env,
        DrawPlot = TRUE,
        dir = paste0(OUT, "/IIIVmrMLM/Multi_env/HSWenv")
    )
}

# 9.GAPIT
Geno <- rbind(colnames(hmp), as.matrix(hmp))
Geno <- as.data.frame(Geno, stringsAsFactors = FALSE, check.names = FALSE)
for (i in traits) {
    trait_name <- colnames(HSWdata)[i + 1]
    gapit_out <- file.path(OUT, "GAPIT", trait_name)
    dir.create(gapit_out, recursive = TRUE, showWarnings = FALSE)
    setwd(gapit_out)
    set.seed(seed)
    myGAPIT <- GAPIT::GAPIT(
        Y = HSWdata[, c(1, i + 1), drop = FALSE],
        G = Geno,
        model = gapit_models,
        CV = Q_CV,
        PCA.total = 0,
        Inter.Plot = FALSE,
        Multiple_analysis = TRUE,
        file.output = TRUE
    )
}
message("Results: ", OUT)
