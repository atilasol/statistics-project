# METABRIC Part A: Poisson and negative binomial regression for mutation_count, questions (a) to (d).
# Run from the repo root: Rscript scripts/poisson_emil.R
# Everything printed is also saved to output/poisson/poisson_output.txt

library(MASS)   # glm.nb()
library(knitr)  # kable()

dir.create("output/poisson", recursive = TRUE, showWarnings = FALSE)
sink("output/poisson/poisson_output.txt", split = TRUE)

f2    <- function(x) formatC(x, format = "f", digits = 2)
f3    <- function(x) formatC(x, format = "f", digits = 3)
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", formatC(p, format = "f", digits = 3))


# Data
clinical <- read.csv("./data/metabric_clinical.csv", stringsAsFactors = TRUE)

clinical$age10      <- clinical$age / 10
clinical$size_cm    <- clinical$tumor_size / 10
clinical$log2_nodes <- log2(1 + clinical$lymph_nodes_positive)  # +1 because many patients have 0 nodes
clinical$grade      <- factor(clinical$grade)

pred <- c("age10", "size_cm", "grade", "log2_nodes",
          "er_status", "pr_status", "her2_status")
mutation_data <- na.omit(clinical[, c("mutation_count", pred)])

f_counts <- mutation_count ~ age10 + size_cm + grade + log2_nodes +
                             er_status + pr_status + her2_status

term_labels <- c(age10               = "Age (10 years)",
                 size_cm             = "Tumour size (cm)",
                 grade2              = "Grade 2 vs 1",
                 grade3              = "Grade 3 vs 1",
                 log2_nodes          = "log2(1 + nodes)",
                 er_statusPositive   = "ER positive",
                 pr_statusPositive   = "PR positive",
                 her2_statusPositive = "HER2 positive")

# Rate ratios with 95% Wald CIs and p-values, without the intercept
rr_table <- function(fit) {
  co <- summary(fit)$coefficients
  ci <- confint.default(fit, level = 0.95)
  keep <- rownames(co) != "(Intercept)"
  data.frame(Predictor    = term_labels[rownames(co)[keep]],
             `Rate ratio` = f3(exp(co[keep, "Estimate"])),
             `95% CI`     = paste(f3(exp(ci[keep, 1])), "to", f3(exp(ci[keep, 2]))),
             `p-value`    = fmt_p(co[keep, "Pr(>|z|)"]),
             check.names = FALSE, row.names = NULL)
}


# (a) Poisson regression
fit_pois <- glm(f_counts, family = poisson(link = "log"), data = mutation_data)

cat("\n(a) Poisson regression for mutation_count\n")
cat("Patients:", nobs(fit_pois), "\n")
print(kable(rr_table(fit_pois), align = "lrrr"))


# (b) Overdispersion
pearson_X2 <- sum(residuals(fit_pois, type = "pearson")^2)
df_resid   <- df.residual(fit_pois)
dispersion <- pearson_X2 / df_resid  # should be close to 1 if the Poisson model fits

table_b <- data.frame(
  Quantity = c("Pearson statistic X²", "Residual degrees of freedom n - k", "Ratio X² / (n - k)"),
  Value    = c(f2(pearson_X2), df_resid, f2(dispersion)))

cat("\n(b) Overdispersion check for the Poisson model\n")
print(kable(table_b, align = "lr"))


# (c) Negative binomial
fit_nb <- glm.nb(f_counts, data = mutation_data)

cat("\n(c) Negative binomial regression for mutation_count\n")
cat("Estimated dispersion parameter theta:", f3(fit_nb$theta),
    paste0("(SE ", f3(fit_nb$SE.theta), ")"), "\n")
print(kable(rr_table(fit_nb), align = "lrrr"))


# (d) AIC
ll_pois  <- logLik(fit_pois)
ll_nb    <- logLik(fit_nb)
p_pois   <- attr(ll_pois, "df")  # 9 coefficients
p_nb     <- attr(ll_nb,   "df")  # 9 coefficients + theta
aic_pois <- 2 * p_pois - 2 * as.numeric(ll_pois)
aic_nb   <- 2 * p_nb   - 2 * as.numeric(ll_nb)

table_d <- data.frame(
  Model            = c("Poisson", "Negative binomial"),
  `Parameters p`   = c(p_pois, p_nb),
  `Log-likelihood` = f2(c(as.numeric(ll_pois), as.numeric(ll_nb))),
  AIC              = f2(c(aic_pois, aic_nb)),
  check.names = FALSE)

cat("\n(d) AIC comparison\n")
print(kable(table_d, align = "lrrr"))

sink()
