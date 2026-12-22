# ============================================================
# GENERALIZED SLiM MULTI-VALUE COMPARISON VISUALIZATION
#
# Usage:
# Rscript visualize_results.R EXPERIMENT_DIR PARAMETER LABEL
#
# Reads one consolidated CSV containing every parameter value.
# Produces one comparison plot per variable, with a separate
# mean and 95% CI for each treatment at each generation.
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(mgcv)

# ------------------------------------------------------------
# 1. ARGUMENTS AND INPUT
# ------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop('Usage: Rscript visualize_results.R DIRECTORY PARAMETER "LABEL"')
}

base_dir <- args[1]
parameter_name <- args[2]
visualization_label <- args[3]

csv_path <- file.path(base_dir, "consolidated_results.csv")
plot_dir <- file.path(base_dir, "visualizations")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(csv_path)) {
  stop(paste("Missing consolidated CSV:", csv_path))
}

all_results <- read.csv(csv_path, stringsAsFactors = FALSE)

required_columns <- c(
  "ParameterName", "ParameterValue", "Seed", "x",
  paste0("y", 1:12)
)

missing_columns <- setdiff(required_columns, names(all_results))
if (length(missing_columns) > 0) {
  stop(paste("Missing columns:", paste(missing_columns, collapse = ", ")))
}

# Convert numeric columns. ParameterValue remains character so labels
# such as 0.1, 10, or other valid SLiM constant expressions are preserved.
numeric_columns <- c("Seed", "x", paste0("y", 1:12))
for (column in numeric_columns) {
  all_results[[column]] <- suppressWarnings(
    as.numeric(as.character(all_results[[column]]))
  )
}

all_results <- all_results %>%
  rename(Generations = x)

# Replace the sentinel used for missing pedigree-F values.
all_results$y12[all_results$y12 == -0.000001] <- NA_real_

# Preserve the order in which parameter values appear in the consolidated CSV.
value_order <- unique(all_results$ParameterValue)

all_results <- all_results %>%
  mutate(
    ParameterValue = factor(ParameterValue, levels = value_order),
    Treatment = paste0(parameter_name, " = ", ParameterValue)
  ) %>%
  arrange(ParameterValue, Seed, Generations)

write.csv(
  all_results,
  file.path(base_dir, "combined_results_with_parameter.csv"),
  row.names = FALSE
)

cat("\nLoaded combined results.\n")
cat("Parameter:", parameter_name, "\n")
cat("Values:", paste(as.character(value_order), collapse = ", "), "\n")

# ------------------------------------------------------------
# 2. VARIABLE LABELS
# ------------------------------------------------------------

parameter_labels <- c(
  y1  = "Population Size",
  y2  = "Average Fitness",
  y3  = "Neutral Heterozygosity",
  y4  = "Neutral Mutation Sites",
  y5  = "Individual-based Neutral Heterozygosity",
  y6  = "Deleterious Mutation Sites",
  y7  = "Homozygous Deleterious Mutations",
  y8  = "Heterozygous Deleterious Mutations",
  y9  = "Mean m2 Allele Frequency",
  y10 = "Selection Coefficient-weighted Deleterious Load",
  y11 = "Population Inbreeding Coefficient",
  y12 = "Pedigree-based Inbreeding Coefficient"
)

# ------------------------------------------------------------
# 3. LONG FORMAT
# ------------------------------------------------------------

long_results <- all_results %>%
  pivot_longer(
    cols = all_of(names(parameter_labels)),
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  mutate(
    Parameter = factor(
      Variable,
      levels = names(parameter_labels),
      labels = unname(parameter_labels)
    )
  )

# ------------------------------------------------------------
# 4. MEANS AND 95% CONFIDENCE INTERVALS
# ------------------------------------------------------------

average_results <- long_results %>%
  group_by(ParameterValue, Treatment, Generations, Variable, Parameter) %>%
  summarise(
    N = sum(is.finite(Value)),
    Mean = if (N > 0) mean(Value[is.finite(Value)]) else NA_real_,
    SD = if (N > 1) sd(Value[is.finite(Value)]) else NA_real_,
    SE = if (N > 1) SD / sqrt(N) else NA_real_,
    CI = if (N > 1) qt(0.975, df = N - 1) * SE else NA_real_,
    Lower = Mean - CI,
    Upper = Mean + CI,
    .groups = "drop"
  )

write.csv(
  average_results,
  file.path(base_dir, "summary_results_by_generation.csv"),
  row.names = FALSE
)

cat("Means and 95% confidence intervals calculated by treatment and generation.\n")

# ------------------------------------------------------------
# 5. AUTOMATIC Y-AXIS LIMITS FOR ADJUSTED PLOTS
# ------------------------------------------------------------

# Limits are calculated from the 1st and 99th percentiles of the
# treatment-level mean trajectories. This reduces the influence of
# extreme mean values while retaining all observations in the data.
# coord_cartesian() is used later, so curves and summaries are not refit
# after observations are removed.

axis_limits <- average_results %>%
  group_by(Variable, Parameter) %>%
  summarise(
    Ymin = if (any(is.finite(Mean))) {
      as.numeric(quantile(Mean[is.finite(Mean)], probs = 0.01, na.rm = TRUE))
    } else {
      NA_real_
    },
    Ymax = if (any(is.finite(Mean))) {
      as.numeric(quantile(Mean[is.finite(Mean)], probs = 0.99, na.rm = TRUE))
    } else {
      NA_real_
    },
    .groups = "drop"
  ) %>%
  mutate(
    Range = Ymax - Ymin,
    Padding = ifelse(
      is.finite(Range) & Range > 0,
      Range * 0.10,
      pmax(abs(Ymin) * 0.10, 0.01)
    ),
    Ymin = Ymin - Padding,
    Ymax = Ymax + Padding
  ) %>%
  select(Variable, Parameter, Ymin, Ymax)

write.csv(
  axis_limits,
  file.path(base_dir, "automatic_y_axis_limits.csv"),
  row.names = FALSE
)

cat("Automatic y-axis limits calculated and saved.\n")

# ------------------------------------------------------------
# 6. PLOT FUNCTION
# ------------------------------------------------------------

make_parameter_plot <- function(variable, method, adjusted = FALSE) {

  plot_data <- average_results %>%
    filter(Variable == variable, is.finite(Mean)) %>%
    arrange(ParameterValue, Generations)

  parameter_title <- unname(parameter_labels[variable])

  p <- ggplot(
    plot_data,
    aes(
      x = Generations,
      y = Mean,
      color = Treatment,
      fill = Treatment,
      group = Treatment
    )
  ) +
    geom_ribbon(
      aes(ymin = Lower, ymax = Upper),
      alpha = 0.15,
      color = NA,
      na.rm = TRUE
    ) +
    geom_line(linewidth = 0.7, na.rm = TRUE) +
    geom_point(size = 1.0, na.rm = TRUE)

  # Fit a separate smooth curve to each treatment's generation means.
  # Require enough distinct generations to avoid errors on short runs.
  if (method == "GAM") {
    p <- p + geom_smooth(
      method = "gam",
      formula = y ~ s(x, bs = "cs", k = 5),
      se = FALSE,
      linewidth = 1.0,
      na.rm = TRUE
    )
  } else if (method == "LOESS") {
    p <- p + geom_smooth(
      method = "loess",
      formula = y ~ x,
      span = 0.75,
      se = FALSE,
      linewidth = 1.0,
      na.rm = TRUE
    )
  }

  # Apply percentile-based y-axis zoom only to the adjusted version.
  # The original, unadjusted graph remains available for comparison.
  if (adjusted) {
    limits <- axis_limits %>% filter(Variable == variable)

    if (nrow(limits) == 1 && is.finite(limits$Ymin) && is.finite(limits$Ymax)) {
      p <- p + coord_cartesian(ylim = c(limits$Ymin, limits$Ymax))
    }
  }

  p +
    labs(
      title = parameter_title,
      subtitle = paste(
        visualization_label,
        "| comparison across",
        parameter_name,
        "values"
      ),
      x = "Generation",
      y = parameter_title,
      color = parameter_name,
      fill = parameter_name
    ) +
    theme_bw(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    )
}

# ------------------------------------------------------------
# 7. GENERATE ORIGINAL AND ADJUSTED COMPARISON PLOTS
# ------------------------------------------------------------

fit_methods <- c("GAM", "LOESS")
plot_versions <- c("ORIGINAL", "ADJUSTED")

for (method in fit_methods) {

  for (version in plot_versions) {

    is_adjusted <- version == "ADJUSTED"
    plot_list <- list()

    for (variable in names(parameter_labels)) {

      p <- make_parameter_plot(
        variable,
        method,
        adjusted = is_adjusted
      )
      plot_list[[variable]] <- p

      ggsave(
        filename = file.path(
          plot_dir,
          paste0(
            variable, "_", method, "_", parameter_name,
            "_", version, "_COMPARISON.png"
          )
        ),
        plot = p,
        width = 10,
        height = 6,
        dpi = 300
      )

      cat("Generated:", variable, method, version, "\n")
    }

    combined_plot <- wrap_plots(
      plot_list,
      ncol = 3,
      nrow = 4
    ) +
      plot_annotation(
        title = paste(
          "Population and Genetic Parameters",
          visualization_label,
          "- comparison across",
          parameter_name,
          "values",
          method,
          "curve fitting",
          if (is_adjusted) "(adjusted y-axis)" else "(original y-axis)"
        ),
        theme = theme(
          plot.title = element_text(
            size = 17,
            face = "bold",
            hjust = 0.5
          )
        )
      ) &
      theme(legend.position = "bottom")

    ggsave(
      filename = file.path(
        plot_dir,
        paste0(
          "ALL_12_PARAMETERS_", method, "_", parameter_name,
          "_", version, "_COMPARISON.png"
        )
      ),
      plot = combined_plot,
      width = 18,
      height = 22,
      dpi = 300
    )

    cat("Saved combined", method, version, "figure.\n")
  }
}

# ------------------------------------------------------------
# 7. FINISHED
# ------------------------------------------------------------

cat("\n========================================\n")
cat("ALL ORIGINAL AND ADJUSTED COMPARISON ANALYSES COMPLETED!\n")
cat("========================================\n")
cat("Output directory:", plot_dir, "\n")
cat("Adjusted plots use 1st-99th percentile mean limits with 10% padding.\n")
