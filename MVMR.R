library(data.table)
library(TwoSampleMR)
library(ieugwasr)
library(genetics.binaRies)
library(MVMR)

# GWAS files with columns:
# SNP, beta, se, effect_allele, other_allele, eaf, pval
protein <- fread("protein_GWAS.csv")
LSI <- fread("LSI_GWAS.csv")
disease <- fread("disease_GWAS.csv")

protein_name <- "PCSK9"
disease_name <- "AAA"

protein[, Phenotype := protein_name]
LSI[, Phenotype := "LSI"]
disease[, Phenotype := disease_name]

protein <- format_data(as.data.frame(protein), type = "exposure")
LSI <- format_data(as.data.frame(LSI), type = "exposure")
disease <- format_data(as.data.frame(disease), type = "outcome")

# Use fixed exposure IDs
protein$id.exposure <- protein_name
LSI$id.exposure <- "LSI"

# Select significant instruments for either exposure
instruments <- rbindlist(list(
  as.data.table(protein)[
    pval.exposure < 5e-8,
    .(rsid = SNP, pval = pval.exposure)
  ],
  as.data.table(LSI)[
    pval.exposure < 5e-8,
    .(rsid = SNP, pval = pval.exposure)
  ]
))

instruments <- instruments[, .(pval = min(pval)), by = rsid]

# Clump the combined instruments
clumped <- ld_clump(
  dat = as.data.frame(instruments),
  clump_kb = 10000,
  clump_r2 = 0.01,
  clump_p = 1,
  bfile = "1kg.v3/EUR",
  plink_bin = genetics.binaRies::get_plink_binary()
)

# Extract associations with both exposures at the selected SNPs
exposure_data <- rbind(
  protein[protein$SNP %in% clumped$rsid, ],
  LSI[LSI$SNP %in% clumped$rsid, ]
)

outcome_data <- disease[disease$SNP %in% clumped$rsid, ]

# Harmonize protein, LSI and disease associations
dat <- mv_harmonise_data(
  exposure_data,
  outcome_data,
  harmonise_strictness = 2
)

# MVMR estimates conditional on the other exposure
results <- mv_multiple(dat)$result
results$nsnp <- nrow(dat$exposure_beta)

# Conditional instrument strength, assuming zero covariance
input <- format_mvmr(
  BXGs = dat$exposure_beta,
  BYG = dat$outcome_beta,
  seBXGs = dat$exposure_se,
  seBYG = dat$outcome_se,
  RSID = rownames(dat$exposure_beta)
)

F_cond <- strength_mvmr(input, gencov = 0)

strength <- data.table(
  id.exposure = colnames(dat$exposure_beta),
  Fcond_cov0 = as.numeric(F_cond[1, ])
)

results <- merge(
  as.data.table(results),
  strength,
  by = "id.exposure"
)

# Save estimates for both protein and LSI
fwrite(results, "MVMR_results.csv")
