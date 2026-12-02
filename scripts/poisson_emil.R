# METABRIC Part A: Poisson and negative binomial regression for mutation_count, questions (a) to (d).
# Run from the repo root: Rscript scripts/poisson_emil.R

library(MASS)     # glm.nb()
library(knitr)    # kable()
library(ggplot2)

dir.create("output/poisson", recursive = TRUE, showWarnings = FALSE)
fig_file <- "output/poisson/poisson_c_rate_ratios.png"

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

term_labels <- c(age10               = "Age (per 10 years)",
                 size_cm             = "Tumour size (per cm)",
                 grade2              = "Grade 2 vs 1",
                 grade3              = "Grade 3 vs 1",
                 log2_nodes          = "Positive nodes (per doubling of 1 + nodes)",
                 er_statusPositive   = "ER positive vs negative",
                 pr_statusPositive   = "PR positive vs negative",
                 her2_statusPositive = "HER2 positive vs negative")

# Coefficients, rate ratios and 95% Wald CIs, without the intercept
wald_table <- function(fit) {
  co <- summary(fit)$coefficients
  ci <- confint.default(fit, level = 0.95)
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


# (a) Poisson regression
fit_pois <- glm(f_counts, family = poisson(link = "log"), data = mutation_data)
tab_pois <- wald_table(fit_pois)

table_a <- data.frame(
  Predictor    = term_labels[tab_pois$term],
  Coefficient  = f3(tab_pois$estimate),
  SE           = f3(tab_pois$se),
  `Rate ratio` = f3(tab_pois$rr),
  `95% CI`     = paste(f3(tab_pois$lower), "to", f3(tab_pois$upper)),
  `p-value`    = fmt_p(tab_pois$p),
  check.names  = FALSE, row.names = NULL)

cat("\n(a) Poisson regression for mutation_count\n")
cat("Patients:", nobs(fit_pois), "\n")
print(kable(table_a, align = "lrrrrr"))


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
tab_nb <- wald_table(fit_nb)

# "Yes" when the CI excludes 1 under one model but not under the other
excludes_1 <- function(tab) tab$lower > 1 | tab$upper < 1

table_c <- data.frame(
  Predictor                    = term_labels[tab_pois$term],
  `Poisson: RR (95% CI)`       = paste0(f3(tab_pois$rr), " (", f3(tab_pois$lower), " to ", f3(tab_pois$upper), ")"),
  `Neg. binomial: RR (95% CI)` = paste0(f3(tab_nb$rr), " (", f3(tab_nb$lower), " to ", f3(tab_nb$upper), ")"),
  `Conclusion changes`         = ifelse(excludes_1(tab_pois) != excludes_1(tab_nb), "Yes", "No"),
  check.names = FALSE, row.names = NULL)

cat("\n(c) Negative binomial regression for mutation_count\n")
cat("Estimated dispersion parameter theta:", f3(fit_nb$theta),
    paste0("(SE ", f3(fit_nb$SE.theta), ")"), "\n")
print(kable(table_c, align = "lrrr"))

plot_data <- rbind(cbind(tab_pois, model = "Poisson"),
                   cbind(tab_nb,   model = "Negative binomial"))
plot_data$model     <- factor(plot_data$model, levels = c("Poisson", "Negative binomial"))
plot_data$predictor <- factor(term_labels[plot_data$term], levels = rev(term_labels))
plot_data$dodge     <- factor(plot_data$model, levels = rev(levels(plot_data$model)))  # Poisson above NB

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

ggsave(fig_file, fig_c, width = 7, height = 4, dpi = 300, bg = "white")
if (interactive()) print(fig_c)  # show the plot in RStudio
cat("Saved:", fig_file, "\n")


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
