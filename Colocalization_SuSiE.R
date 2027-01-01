library(coloc)
library(data.table)
library(ieugwasr)
library(genetics.binaRies)

# Harmonized regional protein and disease GWAS data
coloc_data <- fread("AAA_coloc_data.csv")

AAA_cases <- 39221
AAA_controls <- 1086107
AAA_s <- AAA_cases / (AAA_cases + AAA_controls)

protein_list <- unique(coloc_data$exposure)
plink <- genetics.binaRies::get_plink_binary()

results <- list()
errors <- list()

for (protein in protein_list) {

  tryCatch({

    dat <- coloc_data[exposure == protein]
    dat <- unique(dat, by = "SNP")

    dat <- dat[
      is.finite(beta.exposure) & is.finite(beta.outcome) &
      is.finite(se.exposure) & se.exposure > 0 &
      is.finite(se.outcome) & se.outcome > 0 &
      is.finite(eaf.exposure) &
      eaf.exposure > 0 & eaf.exposure < 1
    ]

    # Calculate signed LD using the local reference panel
    LD <- ieugwasr::ld_matrix(
      variants = dat$SNP,
      with_alleles = TRUE,
      bfile = "1kg.v3/EUR",
      plink_bin = plink
    )

    # Extract the alleles used for the LD matrix
    alleles <- tstrsplit(colnames(LD), "_", fixed = TRUE)

    ld_info <- data.table(
      SNP = alleles[[1]],
      LD_A1 = alleles[[2]],
      LD_A2 = alleles[[3]]
    )

    rownames(LD) <- colnames(LD) <- ld_info$SNP

    dat <- merge(dat, ld_info, by = "SNP")

    # Align both GWAS beta estimates to the LD reference allele
    dat[, sign_exposure := fcase(
      effect_allele.exposure == LD_A1 &
        other_allele.exposure == LD_A2, 1,
      effect_allele.exposure == LD_A2 &
        other_allele.exposure == LD_A1, -1,
      default = NA_real_
    )]

    dat[, sign_outcome := fcase(
      effect_allele.outcome == LD_A1 &
        other_allele.outcome == LD_A2, 1,
      effect_allele.outcome == LD_A2 &
        other_allele.outcome == LD_A1, -1,
      default = NA_real_
    )]

    dat <- dat[!is.na(sign_exposure) & !is.na(sign_outcome)]

    dat[, beta.exposure := beta.exposure * sign_exposure]
    dat[, beta.outcome := beta.outcome * sign_outcome]

    LD <- LD[dat$SNP, dat$SNP, drop = FALSE]

    N_exp <- unique(dat$samplesize.exposure)
    if (length(N_exp) != 1 || !is.finite(N_exp)) {
      stop("A single valid protein GWAS sample size is required")
    }

    N_out <- median(dat$samplesize.outcome, na.rm = TRUE)

    dataset1 <- list(
      beta = dat$beta.exposure,
      varbeta = dat$se.exposure^2,
      snp = dat$SNP,
      N = N_exp,
      type = "quant",
      MAF = pmin(dat$eaf.exposure, 1 - dat$eaf.exposure),
      LD = LD
    )

    dataset2 <- list(
      beta = dat$beta.outcome,
      varbeta = dat$se.outcome^2,
      snp = dat$SNP,
      N = N_out,
      s = AAA_s,
      type = "cc",
      LD = LD
    )

    S1 <- runsusie(dataset1)
    S2 <- runsusie(dataset2)

    res <- coloc.susie(S1, S2)

    if (!is.null(res$summary) && nrow(res$summary) > 0) {
      results[[protein]] <- data.table(
        OlinkID = protein,
        res$summary
      )
    } else {
      errors[[protein]] <- data.table(
        OlinkID = protein,
        Error = "No signal-pair results returned"
      )
    }

  }, error = function(e) {
    errors[[protein]] <<- data.table(
      OlinkID = protein,
      Error = conditionMessage(e)
    )
  })
}

if (length(results) > 0) {
  fwrite(
    rbindlist(results, fill = TRUE),
    "AAA_coloc_susie_results.csv"
  )
}

if (length(errors) > 0) {
  fwrite(
    rbindlist(errors),
    "AAA_coloc_susie_errors.csv"
  )
}