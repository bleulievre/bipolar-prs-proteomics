# UKB-like synthetic demonstration dataset: local checks only.
# The data contain NO real UK Biobank participant records.
# NOTE: positive/negative synthetic PRS-protein signals were deliberately planted.

# Use the local synthetic file so sensitivity status is available.
synthetic <- read.csv("synthetic_UKB_sensitivity_v3_49239x765.csv")

# 1. Confirm shape and unique synthetic identifiers.
stopifnot(nrow(synthetic) == 49239L, ncol(synthetic) == 765L)
stopifnot(anyDuplicated(synthetic$n_eid) == 0L)

# 2. Protein NA screening, matching original positional column selection.
proteins <- synthetic[, 34:761]
missing_pct <- colMeans(is.na(proteins)) * 100
cat("Proteins retained (<=10% NA):", sum(missing_pct <= 10), "\n")
cat("Proteins excluded (>10% NA):", sum(missing_pct > 10), "\n")

# 3. Confirm standardized simulated PRS has mean 0, SD 1.
cat("Synthetic PRS mean:", mean(synthetic$prs_bp_std), "\n")
cat("Synthetic PRS SD:", sd(synthetic$prs_bp_std), "\n")

# 4. A single illustrative Spearman correlation (not a biological finding).
keep <- complete.cases(synthetic[, c("prs_bp_std", "camlg")])
print(cor.test(synthetic$prs_bp_std[keep], synthetic$camlg[keep],
               method = "spearman", exact = FALSE))

# 5. Original-style basic adjusted model for one synthetic feature.
model <- lm(camlg ~ prs_bp_std + age_0_0 + sex_plink +
              PGC1 + PGC2 + PGC3 + PGC4 +
              PGC5 + PGC6 + PGC7 + PGC8 + chip,
            data = synthetic)
print(summary(model)$coefficients["prs_bp_std", ])

# 6. Sensitivity status is simulated, never from real UK Biobank records.
print(table(synthetic$anyMentalIllness, useNA = "ifany"))
cat("V3 basic structural and single-protein regression checks complete.\n")
