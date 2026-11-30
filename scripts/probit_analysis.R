# Probit section: data preparation, custom optimization, validation and output.
# Run this file from any directory with:
#   & 'C:\Program Files\R\R-4.5.1\bin\Rscript.exe' scripts/probit_analysis.R

command_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command_args, value = TRUE)
if (length(file_arg) != 1L) stop("Run this analysis with Rscript.")

script_path <- normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

source(file.path(project_root, "scripts", "probit_functions.R"))

clinical <- read.csv(
  file.path(project_root, "data", "metabric_clinical.csv"),
  stringsAsFactors = TRUE
)

clinical$age10 <- clinical$age / 10
clinical$size_cm <- clinical$tumor_size / 10
clinical$log2_nodes <- log2(1 + clinical$lymph_nodes_positive)
clinical$grade <- relevel(factor(clinical$grade), ref = "1")
clinical$er_status <- relevel(factor(clinical$er_status), ref = "Negative")
clinical$pr_status <- relevel(factor(clinical$pr_status), ref = "Negative")
clinical$her2_status <- relevel(factor(clinical$her2_status), ref = "Negative")

analysis_variables <- c(
  "relapse", "chemotherapy", "age10", "size_cm", "grade",
  "log2_nodes", "er_status", "pr_status", "her2_status"
)
relapse_data <- clinical[complete.cases(clinical[, analysis_variables]), analysis_variables]

if (nrow(relapse_data) != 1814L) {
  stop("Expected 1814 complete observations; found ", nrow(relapse_data), ".")
}

probit_formula <- relapse ~ age10 + size_cm + grade + log2_nodes +
  er_status + pr_status + her2_status

X <- model.matrix(probit_formula, data = relapse_data)
y <- relapse_data$relapse

beta_start <- rep(0, ncol(X))
names(beta_start) <- colnames(X)
beta_start["(Intercept)"] <- qnorm(mean(y))

newton_fit <- fit_probit(X, y, method = "newton", beta_start = beta_start)
fisher_fit <- fit_probit(X, y, method = "fisher", beta_start = beta_start)

glm_probit <- glm(probit_formula, family = binomial(link = "probit"), data = relapse_data)
glm_logit <- glm(probit_formula, family = binomial(link = "logit"), data = relapse_data)

if (!newton_fit$converged || !fisher_fit$converged) {
  stop("At least one custom optimizer did not converge.")
}

max_newton_glm_difference <- max(abs(newton_fit$coefficients - coef(glm_probit)))
max_fisher_glm_difference <- max(abs(fisher_fit$coefficients - coef(glm_probit)))

if (max_newton_glm_difference > 1e-6 || max_fisher_glm_difference > 1e-6) {
  stop("Custom estimates do not agree with glm() to the required tolerance.")
}

results_dir <- file.path(project_root, "results", "probit")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

coefficient_comparison <- data.frame(
  term = colnames(X),
  newton = unname(newton_fit$coefficients),
  fisher_scoring = unname(fisher_fit$coefficients),
  glm_probit = unname(coef(glm_probit)),
  glm_probit_se = unname(summary(glm_probit)$coefficients[, "Std. Error"]),
  glm_probit_ci_low = unname(coef(glm_probit) -
    qnorm(0.975) * summary(glm_probit)$coefficients[, "Std. Error"]),
  glm_probit_ci_high = unname(coef(glm_probit) +
    qnorm(0.975) * summary(glm_probit)$coefficients[, "Std. Error"]),
  glm_probit_p_value = unname(summary(glm_probit)$coefficients[, "Pr(>|z|)"]),
  glm_logit = unname(coef(glm_logit)),
  glm_logit_se = unname(summary(glm_logit)$coefficients[, "Std. Error"]),
  logit_to_probit_ratio = unname(coef(glm_logit) / coef(glm_probit)),
  row.names = NULL,
  check.names = FALSE
)

write.csv(
  coefficient_comparison,
  file.path(results_dir, "coefficient_comparison.csv"),
  row.names = FALSE
)

trajectory_to_long <- function(fit) {
  values <- as.data.frame(fit$trajectory, check.names = FALSE)
  data.frame(
    method = fit$method,
    iteration = rep(0:(nrow(values) - 1L), times = ncol(values)),
    term = rep(names(values), each = nrow(values)),
    estimate = unlist(values, use.names = FALSE),
    row.names = NULL
  )
}

trajectory_long <- rbind(
  trajectory_to_long(newton_fit),
  trajectory_to_long(fisher_fit)
)
write.csv(
  trajectory_long,
  file.path(results_dir, "coefficient_trajectories.csv"),
  row.names = FALSE
)

convergence_summary <- data.frame(
  method = c("Newton", "Fisher scoring", "glm probit"),
  converged = c(newton_fit$converged, fisher_fit$converged, glm_probit$converged),
  iterations = c(newton_fit$iterations, fisher_fit$iterations, glm_probit$iter),
  log_likelihood = c(
    newton_fit$logLik,
    fisher_fit$logLik,
    as.numeric(logLik(glm_probit))
  ),
  max_abs_difference_from_glm = c(
    max_newton_glm_difference,
    max_fisher_glm_difference,
    0
  )
)
write.csv(
  convergence_summary,
  file.path(results_dir, "convergence_summary.csv"),
  row.names = FALSE
)

probit_probabilities <- fitted(glm_probit)
logit_probabilities <- fitted(glm_logit)
link_comparison <- data.frame(
  correlation = cor(probit_probabilities, logit_probabilities),
  mean_absolute_probability_difference = mean(abs(
    probit_probabilities - logit_probabilities
  )),
  maximum_absolute_probability_difference = max(abs(
    probit_probabilities - logit_probabilities
  ))
)
write.csv(
  link_comparison,
  file.path(results_dir, "link_comparison.csv"),
  row.names = FALSE
)

png(
  file.path(results_dir, "coefficient_trajectories.png"),
  width = 1800,
  height = 1500,
  res = 180
)
old_par <- par(mfrow = c(3, 3), mar = c(2.2, 3.5, 2.2, 1), oma = c(3, 0, 2, 0))
for (term in colnames(X)) {
  newton_values <- newton_fit$trajectory[, term]
  fisher_values <- fisher_fit$trajectory[, term]
  y_range <- range(c(newton_values, fisher_values))
  plot(
    0:(length(newton_values) - 1L), newton_values,
    type = "o", pch = 16, col = "#0072B2", ylim = y_range,
    xlab = "", ylab = "Estimate", main = term
  )
  lines(
    0:(length(fisher_values) - 1L), fisher_values,
    type = "o", pch = 17, col = "#D55E00"
  )
  abline(h = coef(glm_probit)[term], lty = 3, col = "grey35")
}
mtext("Probit coefficient trajectories", outer = TRUE, cex = 1.2)
mtext("Iteration", side = 1, outer = TRUE, line = 1)
legend(
  "bottomright",
  legend = c("Newton", "Fisher scoring", "glm optimum"),
  col = c("#0072B2", "#D55E00", "grey35"),
  pch = c(16, 17, NA), lty = c(1, 1, 3), bty = "n", xpd = NA
)
par(old_par)
dev.off()

cat("Relapse dataset:", nrow(relapse_data), "patients\n")
cat("Newton iterations:", newton_fit$iterations, "\n")
cat("Fisher scoring iterations:", fisher_fit$iterations, "\n")
cat("Maximum |Newton - glm|:", format(max_newton_glm_difference, scientific = TRUE), "\n")
cat("Maximum |Fisher - glm|:", format(max_fisher_glm_difference, scientific = TRUE), "\n")
cat("Results written to:", results_dir, "\n")
