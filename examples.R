################################################################################
###### MY EXAMPLE: AUTOCALIBRATED BUT NOT WRT THE BINS
# Tail auto-calibration without tail calibration conditional on parameter bins
# Paper-style Figure 7 diagnostics for the two-task counterexample.
#
# Model:
#   theta ~ Uniform(0, 1)
#   X | theta ~ Exp(rate = theta)
#   D | theta ~ Uniform(0, 1/theta), independent of X given theta
#   Y = max(X, D)
#   Forecast F = Exp(rate = theta)
#
# Installation (once):
# install.packages(c("remotes", "ggplot2", "patchwork"))
# remotes::install_github("sallen12/TailCalibration")

library(TailCalibration)
library(ggplot2)
library(patchwork)
setwd("~/Documents/Github/Tail-Calibration-of-Probabilistic-Forecasts")
set.seed(2026)
N <- 1e7

# 1. Simulate forecasts and outcomes.
theta <- runif(N, 0, 1)
x <- rexp(N, rate = theta)
d <- runif(N, 0, 1) / theta
y <- pmax(x, d)

# 2. Fixed intervals partitioning R, with equal probability under U(0,1).
group <- as.character(cut(
  theta,
  breaks = c(-Inf, 1/3, 2/3, Inf),
  labels = c("B1", "B2", "B3"),
  right = TRUE
))
stopifnot(length(group) == length(y), !anyNA(group), is.vector(group))
print(table(group))

dir.create("plots", showWarnings = FALSE, recursive = TRUE)

# 3. Panel 1: the COMBINED ratio Rhat_t(u) versus u, for five pooled
#    outcome thresholds, exactly as with tc_prob() and plot_ptc()
#    in the paper's Example 18.
rd_q <- c(0.9, 0.95, 0.99, 0.999)
rd_vec <- c(0, as.numeric(quantile(y, rd_q)))
rd_names <- as.character(c(0, rd_q))

com <- tc_prob(
  y, pexp,
  t = rd_vec,
  ratio = "com",
  sup = FALSE,
  qu = TRUE,
  rate = theta
)

p_combined <- plot_ptc(
  com,
  names = rd_names,
  xlims = c(0, 1),
  ylims = c(0, 1.35),
  title = ""
)

ggsave(
  "plots/01_combined_ratio.png",
  plot = p_combined,
  width = 3.7, height = 3.5, dpi = 320
)

# 4. Panels 2-4: paper's MIScalibration diagnostic:
#        sup_{u in [0,1]} | Rhat_{t,Bj}(u) - u |.
#    tc_prob(..., sup=TRUE) computes the maximum over the chosen u grid.
#
#    IMPORTANT: use a DIFFERENT set of thresholds t_j for each bin,
#    selected as that bin's outcome quantiles. The original paper's
#    horizontal-axis convention is retained (qu=TRUE).
#    Using pooled extreme thresholds gives essentially zero exceedances
#    in B3, making it appear erratic even though it is calibrated.
#
#   For each bin the 0.99 threshold retains about 1% of its
#   ~3.33 million observations (~33,333 exceedances).
#    The first-bin 0.99 threshold is much larger in absolute t than
#    the third-bin 0.99 threshold; that is intentional.

prob_grid <- c(seq(0, 0.98, by = 0.02), 0.99)
u_grid <- seq(0, 1, by = 0.01)

sup_results <- vector("list", 3)
sup_plots <- vector("list", 3)
names(sup_results) <- names(sup_plots) <- c("B1", "B2", "B3")

for (j in 1:3) {
  g <- paste0("B", j)
  idx <- group == g
  t_j <- as.numeric(quantile(y[idx], probs = prob_grid, names = FALSE))
  
  # Same package diagnostic used in the original paper; subset is a
  # logical vector with length N, so the rate vector remains aligned.
  sup_results[[g]] <- tc_prob(
    y, pexp,
    t = t_j,
    ratio = "com",
    u = u_grid,
    sup = TRUE,
    qu = TRUE,
    subset = idx,
    rate = theta
  )
  
  sup_plots[[g]] <- plot_tc_sup(
    sup_results[[g]],
    xlims = c(0, 1),
    ylims = c(-0.02, 0.6),
    ylab = if (j == 1) "Miscalibration" else NULL,
    title = bquote(B[.(j)])
  )
  
  ggsave(
    sprintf("plots/0%d_sup_distance.png", j + 1),
    plot = sup_plots[[g]],
    width = 3.7, height = 3.5, dpi = 320
  )
}

# 5. All four panels in one image, arranged as in Figure 7.
p_all <- wrap_plots(
  p_combined,
  sup_plots[["B1"]],
  sup_plots[["B2"]],
  sup_plots[["B3"]],
  ncol = 4
)

ggsave(
  "plots/00_paper_style_four_panel.png",
  plot = p_all,
  width = 14.8, height = 3.6, dpi = 320
)
ggsave(
  "plots/00_paper_style_four_panel.pdf",
  plot = p_all,
  width = 14.8, height = 3.6
)

# Display in RStudio.
print(p_all)

# 6. Explain apparent sampling fluctuations in B3.
#    Its calibration is EXACT in the population for every t >= 1.5,
#    but its extreme empirical occurrence ratios still fluctuate.
b3 <- group == "B3"
check_t <- c(3, 5, 7, 9)
checks <- data.frame(
  t = check_t,
  expected_exceedances = sapply(check_t, function(tt) {
    sum(exp(-theta[b3] * tt))
  }),
  observed_exceedances = sapply(check_t, function(tt) {
    sum(y[b3] > tt)
  })
)
checks$observed_over_expected <- with(checks,
                                      observed_exceedances / expected_exceedances)
checks$approx_relative_se <- 1 / sqrt(checks$expected_exceedances)
cat("\nB3 simulation diagnostics (t >= 1.5: exact population calibration):\n")
print(checks, row.names = FALSE)

# Theoretical limiting B1 occurrence ratio (not the supremum distance):
cat("\nB1 occurrence ratio limit:", 1.5 - exp(-1), "\n")
cat("Saved plots to the 'plots' directory.\n")

################################################################################
###### MY EXAMPLE: NOT AUTOCALIBRATED BUT YES WRT THE BINS
# Example: tail B-calibration without tail auto-calibration
# Requires: TailCalibration, ggplot2; patchwork optional for a four-panel figure.
# remotes::install_github('sallen12/TailCalibration')

# Tail B-calibrated but NOT tail auto-calibrated
# Paper-style combined ratio and supremum-distance diagnostics
# Install once if necessary:
# install.packages(c("remotes", "ggplot2", "patchwork"))
# remotes::install_github("sallen12/TailCalibration")

library(TailCalibration)
library(ggplot2)
set.seed(2026)
N <- 1e7
setwd("~/Desktop/ETH/Semester Paper - Tail Calibration")

# 1. Simulate continuously varying forecast parameters and outcomes.
theta <- runif(N, min = 0, max = 1)
a <- 0.2 + 0.6 * theta  # Forecast long-delay probability

# Coarse bins are a partition of the whole real line.
group <- as.character(cut(
  theta,
  breaks = c(-Inf, 1/3, 2/3, Inf),
  labels = c("B1", "B2", "B3"),
  right = TRUE
))
stopifnot(length(group) == N, !anyNA(group), is.vector(group))

# Actual long-delay probability depends only on the bin.
b <- unname(c(B1 = 0.3, B2 = 0.5, B3 = 0.7)[group])

# Quick completion: Uniform(0,1). Long delay: 1 + Exp(rate=1).
long_delay <- runif(N) < b
y <- ifelse(long_delay, 1 + rexp(N, rate = 1), runif(N))

# 2. Forecast distribution:
# F_theta(x) = 0                                   if x < 0
#            = (1-a) * x                          if 0 <= x < 1
#            = 1 - a * exp(-(x-1))                 if x >= 1
# Handles the scalar-threshold and observation-vector calls made by tc_prob().
p_forecast <- function(x, pslow) {
  n <- max(length(x), length(pslow))
  x <- rep_len(x, n)
  pslow <- rep_len(pslow, n)
  out <- numeric(n)
  mid <- x >= 0 & x < 1
  upper <- x >= 1
  out[mid] <- (1 - pslow[mid]) * x[mid]
  out[upper] <- 1 - pslow[upper] * exp(-(x[upper] - 1))
  out
}

cat("Counts per bin:\n")
print(table(group))
cat("Average forecast long-delay probabilities by bin:\n")
print(tapply(a, group, mean))  # Close to 0.3, 0.5, 0.7
cat("True long-delay probabilities by bin:\n")
print(tapply(b, group, mean))  # Exactly 0.3, 0.5, 0.7

# 3. Combined-ratio curves: EXACT labels/threshold definition from Example 18.
# 0 is the threshold t=0; others are empirical quantiles of the full y sample.
rd_q <- c(0.9, 0.95, 0.99, 0.999)
rd_vec <- c(0, as.numeric(quantile(y, probs = rd_q)))
rd_names <- as.character(c(0, rd_q))

u_grid <- seq(0, 1, by = 0.01)
com <- tc_prob(
  y, p_forecast,
  t = rd_vec,
  ratio = "com",
  u = u_grid,
  sup = FALSE,
  qu = TRUE,
  pslow = a
)

p_combined <- plot_ptc(
  com,
  names = rd_names,
  xlims = c(0, 1),
  ylims = c(0, 1.3),
  title = ""
)

# 4. Supremum distances of the combined ratio in the three COARSE bins.
# A moderate number of quantiles limits computation; the 99% endpoint
# avoids very noisy extreme-bin comparisons with only a few exceedances.
q_t <- seq(0, 0.99, length.out = 45)
t_vec <- as.numeric(quantile(y, probs = q_t, names = FALSE))

sup_coarse <- tc_cprob(
  y, p_forecast,
  t = t_vec,
  group = group,
  ratio = "com",
  u = u_grid,
  sup = TRUE,
  qu = TRUE,
  pslow = a
)

p_B1 <- plot_tc_sup(
  sup_coarse[["B1"]],
  xlims = c(0, 1), ylims = c(-0.02, 0.35),
  title = expression(B[1])
)
p_B2 <- plot_tc_sup(
  sup_coarse[["B2"]],
  xlims = c(0, 1), ylims = c(-0.02, 0.35),
  title = expression(B[2])
)
p_B3 <- plot_tc_sup(
  sup_coarse[["B3"]],
  xlims = c(0, 1), ylims = c(-0.02, 0.35),
  title = expression(B[3])
)

# 5. Optional: six finer bins. The first of them has a persistent
# combined-ratio error: its limiting population curve is R_t(u) = 1.2*u.
fine_group <- as.character(cut(
  theta,
  breaks = c(-Inf, 1/6, 1/3, 1/2, 2/3, 5/6, Inf),
  labels = c("B1_low", "B1_high", "B2_low", "B2_high",
             "B3_low", "B3_high"),
  right = TRUE
))

sup_fine <- tc_cprob(
  y, p_forecast,
  t = t_vec,
  group = fine_group,
  ratio = "com",
  u = u_grid,
  sup = TRUE,
  qu = TRUE,
  pslow = a
)

p_fine <- plot_tc_sup(
  sup_fine[["B1_low"]],
  xlims = c(0, 1), ylims = c(-0.02, 0.35),
  title = "First bin, lower half"
)

# 6. Save individual panels.
dir.create("plots", showWarnings = FALSE, recursive = TRUE)
ggsave("plots/01_combined_ratio.png", p_combined,
       width = 4, height = 4, dpi = 320)
ggsave("plots/02_sup_B1.png", p_B1,
       width = 4, height = 4, dpi = 320)
ggsave("plots/03_sup_B2.png", p_B2,
       width = 4, height = 4, dpi = 320)
ggsave("plots/04_sup_B3.png", p_B3,
       width = 4, height = 4, dpi = 320)
ggsave("plots/05_sup_B1_lower_half.png", p_fine,
       width = 4, height = 4, dpi = 320)

# 7. Optional Figure-7-style four-panel figure.
if (requireNamespace("patchwork", quietly = TRUE)) {
  p_four <- patchwork::wrap_plots(
    p_combined, p_B1, p_B2, p_B3, ncol = 4
  )
  ggsave("plots/00_four_panel.png", p_four,
         width = 15, height = 3.8, dpi = 320)
  ggsave("plots/00_four_panel.pdf", p_four,
         width = 15, height = 3.8)
  print(p_four)
} else {
  print(p_combined)
  print(p_B1)
  print(p_B2)
  print(p_B3)
}

# Theoretical check: for all t >= 1, the three coarse-bin population
# combined ratios equal u, while on the first finer bin R_t(u) = 1.2*u.
cat("Expected supremum distance on B1_low for t >= 1: 0.20\n")
