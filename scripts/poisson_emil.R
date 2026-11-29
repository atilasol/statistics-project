# =============================================================================
#  METABRIC final project, Part A: Poisson regression (questions (a) to (d))
#  Response: mutation_count, the number of non-synonymous mutations found in
#  the panel of 173 sequenced genes.
#
#  Sections
#    0. Setup
#    1. Data: the mutation dataset
#    2. Helpers and the model formula
#    3. Poisson (a)  Poisson regression
#    4. Poisson (b)  Overdispersion
#    5. Poisson (c)  Negative binomial regression
#    6. Poisson (d)  AIC comparison
#    7. Poisson (a), supporting check: cellularity
#
#  How to run: from the repo root (the folder that contains data/ and scripts/),
#  run: Rscript scripts/poisson_emil.R
#
#  Output: every table is printed in the console and saved as a Word file,
#  and the figure of Poisson (c) is saved as a PNG. All files go to
#  output/poisson/ and are named after their question:
#    poisson_a_coefficients.docx        Poisson (a)
#    poisson_a_cellularity_check.docx   Poisson (a), supporting check
#    poisson_b_overdispersion.docx      Poisson (b)
#    poisson_c_poisson_vs_nb.docx       Poisson (c), table
#    poisson_c_rate_ratios.png          Poisson (c), figure
#    poisson_d_aic.docx                 Poisson (d)
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------

# install.packages(c("knitr", "ggplot2", "flextable"))   # run once if missing (MASS comes with R)
library(MASS)       # glm.nb(): negative binomial regression
library(knitr)      # kable(): clean console tables
library(ggplot2)    # the figure of Poisson (c)
library(flextable)  # save_as_docx(): the tables as Word files

data_file <- "./data/metabric_clinical.csv"
dir.create("output/poisson", recursive = TRUE, showWarnings = FALSE)
out_files <- c(a      = "output/poisson/poisson_a_coefficients.docx",
               a_cell = "output/poisson/poisson_a_cellularity_check.docx",
               b      = "output/poisson/poisson_b_overdispersion.docx",
               c      = "output/poisson/poisson_c_poisson_vs_nb.docx",
               c_fig  = "output/poisson/poisson_c_rate_ratios.png",
               d      = "output/poisson/poisson_d_aic.docx")
alpha <- 0.05   # significance level used throughout

# Formatting helpers for the tables
f2    <- function(x) formatC(x, format = "f", digits = 2)
f3    <- function(x) formatC(x, format = "f", digits = 3)  # 3 decimals: the rate ratios here are close to 1
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", formatC(p, format = "f", digits = 3))
header <- function(title) cat("\n\n==========", title, "==========\n")

# Save a table as a Word file: clean booktabs style, caption on top,
# first column left-aligned, the other columns right-aligned,
# column widths fitted to the content. `header` optionally replaces the column
# names in the Word file (e.g. with two-line labels, "\n" = line break).
# If the table is wider than the text width of an A4 or Letter page
# (6.2 inches), the first column wraps so the table fits.
save_table <- function(tab, file, caption, header = NULL, max_width = 6.2) {
  ft <- flextable(tab)
  if (!is.null(header)) ft <- set_header_labels(ft, values = setNames(as.list(header), names(tab)))
  ft <- theme_booktabs(ft)
  ft <- align(ft, j = 1, align = "left", part = "all")
  ft <- align(ft, j = seq(2, ncol(tab)), align = "right", part = "all")
  ft <- fontsize(ft, size = 9, part = "all")
  ft <- padding(ft, padding.top = 2, padding.bottom = 2, part = "all")
  ft <- set_caption(ft, caption = caption)
  ft <- autofit(ft, add_w = 0.05, add_h = 0)
  excess <- flextable_dim(ft)$widths - max_width
  if (excess > 0) ft <- width(ft, j = 1, width = dim(ft)$widths[1] - excess)
  save_as_docx(ft, path = file)
  cat("Saved:", file, "\n")
}


# ---- 1. Data: the mutation dataset ------------------------------------------

clinical <- read.csv(data_file, stringsAsFactors = TRUE)  # "NA" entries are read as missing

# Coding of the seven predictors
clinical$age10      <- clinical$age / 10                         # age in decades
clinical$size_cm    <- clinical$tumor_size / 10                  # tumour size: mm -> cm
clinical$log2_nodes <- log2(1 + clinical$lymph_nodes_positive)   # skewed count; +1 handles the zeros
clinical$grade      <- factor(clinical$grade)                    # factor with levels 1, 2, 3

# Reference levels: grade 1, and Negative for the three receptors.
# read.csv orders factor levels alphabetically, so "Negative" is already the first level.
stopifnot(levels(clinical$grade)[1]       == "1",
          levels(clinical$er_status)[1]   == "Negative",
          levels(clinical$pr_status)[1]   == "Negative",
          levels(clinical$her2_status)[1] == "Negative")

pred <- c("age10", "size_cm", "grade", "log2_nodes",
          "er_status", "pr_status", "her2_status")

# Complete cases on the response and the seven predictors. The Poisson and NB
# models are both fitted on these patients, so their AICs are comparable in (d).
mutation_data <- na.omit(clinical[, c("mutation_count", pred)])
stopifnot(nrow(mutation_data) == 1815)


# ---- 2. Helpers and the model formula ---------------------------------------

# Wald inference, as in the course:
#   - standard errors from the inverse Fisher information (Wasserman Thm 9.27);
#   - 95% CI = estimate +/- 1.96 se (Thm 9.19), computed by confint.default();
#   - rate ratio = exp(estimate), the MLE of the rate ratio by equivariance (Thm 9.14);
#     its CI = exp of the CI endpoints (exp is increasing, so the coverage stays 95%);
#   - p-value of the Wald test (Def. 10.3), as printed by summary().
# The intercept is dropped: it is the log expected count for a patient aged 0
# with a 0 cm tumour, which lies outside the data and has no useful meaning.
wald_table <- function(fit) {
  co <- summary(fit)$coefficients
  ci <- confint.default(fit, level = 1 - alpha)
  keep <- rownames(co) != "(Intercept)"
  data.frame(term     = rownames(co)[keep],
             estimate = co[keep, "Estimate"],
             se       = co[keep, "Std. Error"],
             rr       = exp(co[keep, "Estimate"]),
             lower    = exp(ci[keep, 1]),
             upper    = exp(ci[keep, 2]),
             p        = co[keep, "Pr(>|z|)"],
             row.names = NULL)
}

# Readable names for the model terms, in model order
term_labels <- c(age10               = "Age (per 10 years)",
                 size_cm             = "Tumour size (per cm)",
                 grade2              = "Grade 2 vs 1",
                 grade3              = "Grade 3 vs 1",
                 log2_nodes          = "Positive nodes (per doubling of 1 + nodes)",
                 er_statusPositive   = "ER positive vs negative",
                 pr_statusPositive   = "PR positive vs negative",
                 her2_statusPositive = "HER2 positive vs negative")

# One formula for every count model, so (a), (c) and (d) use the same predictors.
# Excluded on purpose: tmb (a deterministic function of the response), treatments
# (given after the tissue was sampled), relapse and survival variables (observed
# later), and the other exclusions of the variable choice.
f_counts <- mutation_count ~ age10 + size_cm + grade + log2_nodes +
                             er_status + pr_status + her2_status


# ---- 3. Poisson (a): Poisson regression -------------------------------------
# Model: mutation_count_i | x_i ~ Poisson(lambda_i), log(lambda_i) = x_i' beta.
# No offset: every tumour was sequenced on the same 173-gene panel.
# Rate ratio = factor by which the expected number of mutations is multiplied
# per unit of the predictor, holding the other predictors fixed.

fit_pois <- glm(f_counts, family = poisson(link = "log"), data = mutation_data)
stopifnot(fit_pois$converged)
tab_pois <- wald_table(fit_pois)

table_a <- data.frame(
  Predictor    = term_labels[tab_pois$term],
  Coefficient  = f3(tab_pois$estimate),
  SE           = f3(tab_pois$se),
  `Rate ratio` = f3(tab_pois$rr),
  `95% CI`     = paste(f3(tab_pois$lower), "to", f3(tab_pois$upper)),
  `p-value`    = fmt_p(tab_pois$p),
  check.names  = FALSE, row.names = NULL)

header("Poisson (a): Poisson regression for mutation_count")
cat("Patients:", nobs(fit_pois), "\n")
print(kable(table_a, align = "lrrrrr"))
save_table(table_a, out_files[["a"]],
           paste0("Poisson (a): Poisson regression for mutation_count (n = ", nobs(fit_pois),
                  "). Rate ratios with 95% Wald confidence intervals."))


# ---- 4. Poisson (b): Overdispersion -----------------------------------------
# Pearson statistic X^2 = sum (Y_i - lambda_hat_i)^2 / lambda_hat_i.
# Each term has expectation about 1 under the Poisson model, so X^2 / (n - k)
# should be close to 1; a value well above 1 means overdispersion.
# (This ratio is also the dispersion estimate R uses for quasipoisson models.)

pearson_X2 <- sum(residuals(fit_pois, type = "pearson")^2)
df_resid   <- df.residual(fit_pois)   # n - k = 1815 - 9
dispersion <- pearson_X2 / df_resid

table_b <- data.frame(
  Quantity = c("Pearson statistic X²", "Residual degrees of freedom n - k", "Ratio X² / (n - k)"),
  Value    = c(f2(pearson_X2), df_resid, f2(dispersion)))

header("Poisson (b): overdispersion check for the Poisson model")
print(kable(table_b, align = "lr"))
save_table(table_b, out_files[["b"]],
           "Poisson (b): overdispersion check for the Poisson model of (a).")


# ---- 5. Poisson (c): Negative binomial regression ---------------------------
# Model: mutation_count_i | x_i ~ NegBin(mu_i, theta), log(mu_i) = x_i' beta,
# V(Y_i) = mu_i + mu_i^2 / theta. glm.nb() estimates beta and theta jointly by
# maximum likelihood. R's "theta" is this theta (some texts use alpha = 1/theta).
# The standard errors of beta are computed at theta_hat; this is valid because
# beta and theta are asymptotically uncorrelated in this model.

fit_nb <- glm.nb(f_counts, data = mutation_data)
stopifnot(fit_nb$converged, is.null(fit_nb$th.warn), nobs(fit_nb) == nobs(fit_pois))
tab_nb <- wald_table(fit_nb)

# Side-by-side comparison of the coefficients and their confidence intervals.
# Rate ratios are exp(coefficients), so comparing them compares the coefficients.
# A predictor is significant at the 5% level exactly when its 95% CI excludes 1
# (Wald test and CI agree, Wasserman Thm 10.10), so the CIs alone show which
# conclusions change: "Conclusion changes" = the CI excludes 1 under one model
# but not under the other.
excludes_1 <- function(tab) tab$lower > 1 | tab$upper < 1

table_c <- data.frame(
  Predictor                  = term_labels[tab_pois$term],
  `Poisson: RR (95% CI)`     = paste0(f3(tab_pois$rr), " (", f3(tab_pois$lower), " to ", f3(tab_pois$upper), ")"),
  `Neg. binomial: RR (95% CI)` = paste0(f3(tab_nb$rr), " (", f3(tab_nb$lower), " to ", f3(tab_nb$upper), ")"),
  `Conclusion changes`       = ifelse(excludes_1(tab_pois) != excludes_1(tab_nb), "Yes", "No"),
  check.names = FALSE, row.names = NULL)

header("Poisson (c): negative binomial regression for mutation_count")
cat("Estimated dispersion parameter theta:", f3(fit_nb$theta),
    paste0("(SE ", f3(fit_nb$SE.theta), ")"), "\n")
print(kable(table_c, align = "lrrr"))
save_table(table_c, out_files[["c"]],
           paste0("Poisson (c): rate ratios (RR) with 95% Wald confidence intervals, Poisson vs negative binomial (n = ",
                  nobs(fit_nb), "). Estimated dispersion parameter theta = ", f3(fit_nb$theta),
                  " (SE ", f3(fit_nb$SE.theta), "). Conclusion changes: the CI excludes 1 under one model but not the other."),
           header = c("Predictor", "Poisson\nRR (95% CI)", "Negative binomial\nRR (95% CI)", "Conclusion\nchanges"))

# Figure: rate ratios with 95% CIs under both models, one row per predictor.
plot_data <- rbind(cbind(tab_pois, model = "Poisson"),
                   cbind(tab_nb,   model = "Negative binomial"))
plot_data$model     <- factor(plot_data$model, levels = c("Poisson", "Negative binomial"))
plot_data$predictor <- factor(term_labels[plot_data$term], levels = rev(term_labels))  # first term on top
plot_data$dodge     <- factor(plot_data$model, levels = rev(levels(plot_data$model)))  # Poisson above NB, as in the legend

fig_c <- ggplot(plot_data, aes(x = predictor, y = rr, ymin = lower, ymax = upper,
                               colour = model, shape = model, group = dodge)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_pointrange(position = position_dodge(width = 0.5), size = 0.35, linewidth = 0.6) +
  scale_y_log10() +
  scale_colour_manual(values = c("Poisson" = "#2a78d6", "Negative binomial" = "#eb6834")) +
  coord_flip() +
  labs(x = NULL, y = "Rate ratio with 95% CI (log scale)", colour = NULL, shape = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position    = "top",
        panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank())

ggsave(out_files[["c_fig"]], fig_c, width = 7, height = 4, dpi = 300, bg = "white")
if (interactive()) print(fig_c)   # show in RStudio; avoids a stray Rplots.pdf when run with Rscript
cat("Saved:", out_files[["c_fig"]], "\n")


# ---- 6. Poisson (d): AIC comparison -----------------------------------------
# AIC = 2p - 2 * loglik(beta_hat), as defined in the brief; lower is better.
# p = 9 coefficients for the Poisson model, 9 + theta = 10 for the NB model.
# Both log-likelihoods are complete (they include the log(y!) terms) and are
# computed on the same 1815 patients, so the two AICs are comparable.

ll_pois  <- logLik(fit_pois)
ll_nb    <- logLik(fit_nb)
p_pois   <- attr(ll_pois, "df")
p_nb     <- attr(ll_nb,   "df")
aic_pois <- 2 * p_pois - 2 * as.numeric(ll_pois)
aic_nb   <- 2 * p_nb   - 2 * as.numeric(ll_nb)

# Check: 9 and 10 parameters, and the brief's formula equals R's AIC()
stopifnot(p_pois == 9, p_nb == 10,
          isTRUE(all.equal(aic_pois, AIC(fit_pois))),
          isTRUE(all.equal(aic_nb,   AIC(fit_nb))))

table_d <- data.frame(
  Model            = c("Poisson", "Negative binomial"),
  `Parameters p`   = c(p_pois, p_nb),
  `Log-likelihood` = f2(c(as.numeric(ll_pois), as.numeric(ll_nb))),
  AIC              = f2(c(aic_pois, aic_nb)),
  check.names = FALSE)

header("Poisson (d): AIC comparison")
print(kable(table_d, align = "lrrr"))
save_table(table_d, out_files[["d"]],
           paste0("Poisson (d): AIC = 2p - 2 log-likelihood for the models of (a) and (c), both fitted on the same ",
                  nobs(fit_pois), " patients. Lower is better."))


# ---- 7. Poisson (a), supporting check: cellularity --------------------------
# Supports the "appropriate set of predictors" in (a). Cellularity (share of
# tumour cells in the sample) is excluded because it describes the sample, not
# the tumour. This check shows that leaving it out does not change the clinical
# rate ratios: the NB model of (c) is refitted with and without cellularity on
# the patients who have it recorded.

cell_data <- na.omit(clinical[, c("mutation_count", pred, "cellularity")])
cell_data$cellularity <- relevel(cell_data$cellularity, ref = "High")

nb_without <- glm.nb(f_counts, data = cell_data)
nb_with    <- glm.nb(update(f_counts, . ~ . + cellularity), data = cell_data)
stopifnot(nb_without$converged, nb_with$converged)

rr_change <- abs(exp(coef(nb_with)[tab_pois$term]) - exp(coef(nb_without)[tab_pois$term]))

table_check <- data.frame(
  Quantity = c("Patients with cellularity recorded",
               "Largest change in a clinical rate ratio",
               "Rate ratio, low vs high cellularity",
               "Rate ratio, moderate vs high cellularity"),
  Value    = c(nrow(cell_data),
               paste0(f3(max(rr_change)), " (", term_labels[names(which.max(rr_change))], ")"),
               f3(exp(coef(nb_with)["cellularityLow"])),
               f3(exp(coef(nb_with)["cellularityModerate"]))))

header("Poisson (a), supporting check: adding cellularity to the NB model")
print(kable(table_check, align = "lr"))
save_table(table_check, out_files[["a_cell"]],
           "Poisson (a), supporting check: effect of adding cellularity to the negative binomial model of (c).")
