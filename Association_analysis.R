library(data.table)
library(lmtest)
library(sandwich)

# Participant-level data with batch-adjusted NPX protein columns
data <- fread("association_input.csv")
proteins <- grep("^OID", names(data), value = TRUE)

# Subset participants before analysis:
# current/never or former/never for smoking status
# ever smokers for PY, current smokers for CPD, former smokers for YSQ

# Smoking status: 0 = never, 1 = current (or former)
exposure <- "current_smoker"

# For continuous traits, change exposure and log-transform
# Resolve zero values as in the original analysis before taking logs
# exposure <- "CPD"
# data[, (exposure) := log(get(exposure))]

data[, sex := factor(sex)]

results <- list()

for (protein in proteins) {

  model <- lm(
    as.formula(paste0(
      "`", protein, "` ~ ", exposure,
      " + age + I(age^2) + sex + sex:age + alcohol_consumption + eGFR"
    )),
    data = data,
    na.action = na.omit
  )

  estimates <- coeftest(
    model,
    vcov. = vcovHC(model, type = "HC3")
  )

  results[[protein]] <- data.table(
    OlinkID = protein,
    Phenotype = exposure,
    N = nobs(model),
    beta = estimates[exposure, 1],
    se = estimates[exposure, 2],
    pval = estimates[exposure, 4]
  )
}

results <- rbindlist(results)

results[, bonferroni_p := p.adjust(pval, method = "bonferroni")]

fwrite(results, "association_results.csv")