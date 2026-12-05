# METABRIC Part A: multiple testing, questions (a) to (c).
# Run from the repo root: Rscript scripts/multiple_testing_emil.R
# Everything printed is also saved to output/multiple_testing/multiple_testing_output.txt

library(knitr)  # kable()

dir.create("output/multiple_testing", recursive = TRUE, showWarnings = FALSE)
sink("output/multiple_testing/multiple_testing_output.txt", split = TRUE)

alpha <- 0.05


# Data
clinical <- read.csv("./data/metabric_clinical.csv")
genes    <- read.csv("./data/metabric_genes.csv")

d <- merge(genes, clinical[, c("patient_id", "lymph_nodes_positive")], by = "patient_id")
d <- d[!is.na(d$lymph_nodes_positive), ]  # nodal status missing for 76 patients
node_pos <- d$lymph_nodes_positive > 0

gene_names <- setdiff(names(genes), "patient_id")
m <- length(gene_names)  # number of tests

cat("Patients:", nrow(d), "| node-positive:", sum(node_pos), "| node-negative:", sum(!node_pos), "| genes:", m, "\n")


# (a) Wald test for equal mean expression, one test per gene
wald_test <- function(x, y) {
  diff <- mean(x) - mean(y)
  se   <- sqrt(var(x) / length(x) + var(y) / length(y))
  w    <- diff / se
  c(diff = diff, W = w, p = 2 * pnorm(-abs(w)))
}

res <- t(sapply(gene_names, function(g) wald_test(d[node_pos, g], d[!node_pos, g])))
res <- data.frame(gene = gene_names, res, row.names = NULL)
res <- res[order(res$p), ]  # sorted by p-value

n_unadjusted <- sum(res$p < alpha)
n_expected   <- m * alpha  # each true null is rejected with probability alpha

cat("\n(a) Significant at 5% without adjustment:", n_unadjusted, "of", m, "\n")
cat("    Expected if all null hypotheses were true:", n_expected, "\n")


# (b) Bonferroni: reject if p < alpha / m
bonf_threshold <- alpha / m
res$bonferroni <- res$p < bonf_threshold


# (c) Benjamini-Hochberg: largest i with p_(i) < i * alpha / m, then reject every p <= p_(i)
bh_line <- (1:m) * alpha / m
k <- max(c(0, which(res$p < bh_line)))
bh_threshold <- if (k > 0) res$p[k] else 0
res$bh <- res$p <= bh_threshold

summary_table <- data.frame(
  Method              = c("No adjustment", "Bonferroni", "Benjamini-Hochberg"),
  `Reject if`         = c("p < 0.05",
                          paste("p <", formatC(bonf_threshold, format = "f", digits = 6)),
                          paste("p <=", formatC(bh_threshold, format = "f", digits = 6))),
  `Significant genes` = c(n_unadjusted, sum(res$bonferroni), sum(res$bh)),
  check.names = FALSE)

cat("\n(b) and (c) Significant genes by method\n")
print(kable(summary_table, align = "llr"))

bh_genes <- res[res$bh, ]
gene_table <- data.frame(
  Gene                          = bh_genes$gene,
  `Mean difference (pos - neg)` = formatC(bh_genes$diff, format = "f", digits = 3),
  W                             = formatC(bh_genes$W, format = "f", digits = 2),
  `p-value`                     = formatC(bh_genes$p, format = "e", digits = 1),
  Bonferroni                    = ifelse(bh_genes$bonferroni, "Yes", "No"),
  check.names = FALSE)

cat("\n(c) Genes significant under Benjamini-Hochberg (sorted by p-value)\n")
print(kable(gene_table, align = "lrrrc"))

# (c) Benjamini-Hochberg plot: sorted p-values against rank, with the three thresholds
png("output/multiple_testing/bh_plot.png", width = 1800, height = 1100, res = 300)
par(mar = c(4, 4, 1, 1))
shown <- 1:60  # zoom on the smallest p-values, where the cut-offs are
plot(shown, res$p[shown], log = "y", pch = ifelse(res$bh[shown], 19, 1), cex = 0.7,
     xlab = "Rank i", ylab = "Ordered p-value (log scale)")
lines(shown, bh_line[shown], col = "red")
abline(h = alpha, lty = 3)
abline(h = bonf_threshold, lty = 2)
legend("bottomright", bty = "n", cex = 0.7,
       legend = c("BH line i*alpha/m", "Bonferroni alpha/m", "Unadjusted alpha", "Rejected by BH"),
       col = c("red", "black", "black", "black"), lty = c(1, 2, 3, NA), pch = c(NA, NA, NA, 19))
invisible(dev.off())

sink()
