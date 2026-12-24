# Regenerate the type I error figure from existing simulation results.
# No Monte Carlo simulations are performed.

library(ggplot2)

results_dir <- file.path(
  path.expand("~/Documents/Github/Tail-Calibration-of-Probabilistic-Forecasts"),
  "scmt_joint_results_six_alternatives_full"
)

# Change results_dir above if your full simulation used a different folder.
data_file <- file.path(results_dir, "type1_error_summary.csv")
if (!file.exists(data_file)) {
  stop("Cannot find the saved simulation summary: ", data_file)
}
x <- read.csv(data_file)

stopifnot(
  all(c("n", "method", "rate") %in% names(x)),
  nrow(x) > 0L,
  all(is.finite(x$n)),
  all(is.finite(x$rate)),
  all(x$rate >= 0 & x$rate <= 1),
  all(x$method %in% c(
    "SCMT_t4_Asymptotic", "SCMT_t4_MC",
    "Joint_Wald_Asymptotic", "Joint_Wald_MC"
  ))
)

x$test <- factor(
  ifelse(startsWith(x$method, "SCMT"),
         "STCMT (highest threshold)", "JCMT (four thresholds)"),
  levels = c("STCMT (highest threshold)", "JCMT (four thresholds)")
)

x$reference <- factor(
  ifelse(endsWith(x$method, "_MC"), "Conditional MC", "Asymptotic"),
  levels = c("Asymptotic", "Conditional MC")
)

alpha <- 0.05
y_upper <- max(0.06, ceiling(100 * max(x$rate, alpha)) / 100)

fig <- ggplot(
  x, aes(x = n, y = rate, colour = reference, shape = reference,
         linetype = reference, group = reference)
) +
  geom_hline(yintercept = alpha, linetype = "dashed",
             colour = "grey50", linewidth = 0.7) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  facet_wrap(~test, nrow = 1) +
  scale_colour_manual(values = c(
    "Asymptotic" = "#C96644", "Conditional MC" = "#087E86"
  )) +
  scale_shape_manual(values = c(
    "Asymptotic" = 16, "Conditional MC" = 16
  )) +
  scale_linetype_manual(values = c(
    "Asymptotic" = "solid", "Conditional MC" = "longdash"
  )) +
  scale_x_continuous(
    breaks = sort(unique(x$n)),
    labels = function(v) format(v, big.mark = ",", trim = TRUE),
    expand = expansion(mult = c(0.025, 0.025))
  ) +
  scale_y_continuous(
    breaks = seq(0, y_upper, by = 0.01),
    labels = function(v) sprintf("%.0f%%", 100 * v),
    limits = c(0, y_upper),
    expand = expansion(mult = c(0, 0.025))
  ) +
  labs(
    x = "Sample size (n)",
    y = "Empirical type I error rate",
    colour = NULL, shape = NULL, linetype = NULL
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.title = element_text(size = 16, colour = "black"),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.text = element_text(size = 13, colour = "black"),
    axis.ticks = element_line(colour = "black", linewidth = 0.5),
    strip.text = element_text(size = 14, face = "bold", colour = "black"),
    strip.background = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 14),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(1.0, "lines"),
    panel.border = element_rect(colour = "black", linewidth = 0.5),
    plot.margin = margin(6, 12, 6, 12),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.caption = element_blank(),
    legend.box.spacing = grid::unit(0, "pt"),
    legend.margin = margin(t = 0, b = 0)
  )

print(fig)

ggsave(file.path(results_dir, "type1_error_journal.pdf"), fig,
       width = 11.5, height = 3.6, units = "in", bg = "white")
ggsave(file.path(results_dir, "type1_error_journal.png"), fig,
       width = 11.5, height = 3.6, units = "in", dpi = 600, bg = "white")
