library(TwoSampleMR)
library(data.table)
library(genetics.binaRies)

# GWAS columns:
# SNP, beta, se, effect_allele, other_allele, eaf, pval, Phenotype
# Protein exposure files should contain cis-region associations only.

exposure_dat <- fread("exposure_GWAS.csv")
outcome_dat <- fread("outcome_GWAS.csv")

# Select instruments
exposure_dat <- exposure_dat[pval < 5e-8]
exposure_dat[, F_stat := beta^2 / se^2]
exposure_dat <- exposure_dat[F_stat > 10]

exposure_dat <- format_data(
  as.data.frame(exposure_dat),
  type = "exposure"
)

# LD clumping
exposure_dat <- clump_data(
  exposure_dat,
  clump_r2 = 0.01,
  clump_kb = 10000,
  bfile = "1kg.v3/EUR",
  plink_bin = genetics.binaRies::get_plink_binary()
)

# Extract outcome associations
outcome_dat <- outcome_dat[SNP %in% exposure_dat$SNP]

outcome_dat <- format_data(
  as.data.frame(outcome_dat),
  type = "outcome"
)

# Harmonize
dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
dat <- dat[dat$mr_keep %in% TRUE, ]

fwrite(dat, "harmonized_mr.csv")

# Primary MR
results <- as.data.table(
  mr(dat, method_list = c("mr_ivw", "mr_wald_ratio"))
)

# Input should include the full testing family
results[, FDR := p.adjust(pval, method = "BH")]

fwrite(results, "MR_results.csv")

# Sensitivity analyses: multiple-SNP associations only
sensitivity_dat <- as.data.table(dat)
sensitivity_dat[, nsnp := .N, by = .(id.exposure, id.outcome)]
sensitivity_dat <- as.data.frame(sensitivity_dat[nsnp > 1])

if (nrow(sensitivity_dat) > 0) {

  sensitivity_results <- mr(
    sensitivity_dat,
    method_list = c(
      "mr_weighted_median",
      "mr_weighted_mode",
      "mr_egger_regression"
    )
  )

  heterogeneity <- as.data.table(
    mr_heterogeneity(
      sensitivity_dat,
      method_list = c("mr_ivw", "mr_egger_regression")
    )
  )

  heterogeneity[, I2 := pmax(0, (Q - Q_df) / Q) * 100]

  egger_intercept <- mr_pleiotropy_test(sensitivity_dat)

  leave_one_out <- mr_leaveoneout(sensitivity_dat)

  fwrite(sensitivity_results, "MR_sensitivity_results.csv")
  fwrite(heterogeneity, "MR_heterogeneity.csv")
  fwrite(egger_intercept, "MR_Egger_intercept.csv")
  fwrite(leave_one_out, "MR_leave_one_out.csv")
}