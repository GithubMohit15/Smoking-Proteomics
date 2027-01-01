library(coloc)
library(data.table)

# Regional protein and disease summary statistics in TwoSampleMR format
coloc_data <- fread("coloc_data.csv")

# Update for the disease being analyzed
disease <- "AAA"
cases <- 39221
controls <- 1086107
case_fraction <- cases / (cases + controls)

protein_list <- unique(coloc_data$exposure)
results <- list()

for (OID in protein_list) {

  dat <- coloc_data[exposure == OID]

  # Remove missing or invalid estimates
  dat <- dat[
    !is.na(SNP) &
    is.finite(beta.exposure) &
    is.finite(beta.outcome) &
    is.finite(se.exposure) & se.exposure > 0 &
    is.finite(se.outcome) & se.outcome > 0 &
    is.finite(eaf.exposure) &
    eaf.exposure > 0 & eaf.exposure < 1
  ]

  if (anyDuplicated(dat$SNP))
    stop(paste("Duplicate SNPs for", OID))

  if (nrow(dat) == 0)
    stop(paste("No eligible SNPs for", OID))

  N_protein <- unique(
    dat$samplesize.exposure[
      is.finite(dat$samplesize.exposure) &
      dat$samplesize.exposure > 0
    ]
  )

  if (length(N_protein) != 1)
    stop(paste("Check protein sample size for", OID))

  N_disease <- median(
    dat$samplesize.outcome[
      is.finite(dat$samplesize.outcome) &
      dat$samplesize.outcome > 0
    ]
  )

  if (!is.finite(N_disease))
    stop(paste("Check disease sample size for", OID))

  # Convert effect allele frequency to minor allele frequency
  dat[, MAF := pmin(eaf.exposure, 1 - eaf.exposure)]

  protein_data <- list(
    beta = dat$beta.exposure,
    varbeta = dat$se.exposure^2,
    snp = dat$SNP,
    MAF = dat$MAF,
    N = N_protein,
    type = "quant"
  )

  disease_data <- list(
    beta = dat$beta.outcome,
    varbeta = dat$se.outcome^2,
    snp = dat$SNP,
    N = N_disease,
    s = case_fraction,
    type = "cc"
  )

  res <- coloc.abf(
    dataset1 = protein_data,
    dataset2 = disease_data)

  results[[OID]] <- data.table(
    OlinkID = OID,
    Outcome = disease,
    nsnps = unname(res$summary["nsnps"]),
    PPH0 = unname(res$summary["PP.H0.abf"]),
    PPH1 = unname(res$summary["PP.H1.abf"]),
    PPH2 = unname(res$summary["PP.H2.abf"]),
    PPH3 = unname(res$summary["PP.H3.abf"]),
    PPH4 = unname(res$summary["PP.H4.abf"])
  )
}

results <- rbindlist(results)

fwrite(results, paste0(disease, "_coloc_results.csv"))