# Figures for Section 3 of the paper, for one (n, p) block of conditions.
#
# Every Section 3 figure plots Delta Q = Q(M_G) - Q(M): a grouped model minus its
# nongrouped counterpart, faceted by coefficient scenario (rows) and R2 (columns).
# The pairings come from `contrasts:` in the config, so adding a prior to the
# study only means adding one entry there.
#
#   Delta ELPD (asinh)        Figure 6  (p = 100) / Figure 10 (p = 500)
#   Delta RMSE all            Figure 7  (p = 100) / Figure 13 (p = 500)
#   Delta RMSE zero           Figure 8  (p = 100) / Figure 14 (p = 500)
#   Delta RMSE nonzero        Figure 9  (p = 100) / Figure 15 (p = 500)
#   ROC curves                Figure 12 (p = 100) / Figure 16 (p = 500)
#
# Styling comes from scripts/sim_group/plot_utils.R (qoi_plot, diff_qoi_plot,
# compute_roc_data, save_plot), so these match the interactive workflow in
# scripts/sim_group/plots_results_sims.R. Those helpers read a handful of
# globals, which are defined below before they are called.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(ggplot2)
  library(ggh4x)
  library(paletteer)
})

source("sim/R/helpers.R")
source("scripts/sim_group/plot_utils.R")

results_rds <- snakemake@input[["results"]]
dims <- snakemake@wildcards[["dims"]] # "{n}_p_{p}"
out_files <- snakemake@output

config <- read_sim_config()

parts <- strsplit(dims, "_p_", fixed = TRUE)[[1]]
n_value <- as.integer(parts[1])
p_value <- as.integer(parts[2])

# --- Globals that plot_utils.R's helpers expect -----------------------------

my_palette <- "LaCroixColoR::paired"
my_hline_color <- "#9a031e"

paper_theme <- theme_bw() +
  theme(
    plot.title = element_text(size = 16),
    strip.text.x = element_text(size = 17),
    strip.text.y = element_text(size = 17),
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 16),
    axis.text.y = element_text(size = 16)
  )

label_n <- c("200" = "n = 200", "500" = "n = 500", "900" = "n = 900")
label_p <- c("10" = "p = 10", "50" = "p = 50", "100" = "p = 100",
             "200" = "p = 200", "500" = "p = 500")
label_rho <- c("0.5" = "rho = 0.5", "0.9" = "rho = 0.9")
label_R2 <- c("0.25" = "R2 = 0.25", "0.8" = "R2 = 0.8")
label_gcf <- c("con" = "Con", "dist" = "Dist", "rcoef" = "Rcoef",
               "rcon" = "Rcon", "rdist" = "Rdist")

results_folder <- config$paths$figures
dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)

# plot_utils.R builds file names as <prefix>_delta_<qoi>-<experiment_name>.pdf;
# naming the experiment after the block is what keeps the two (n, p) figure sets
# apart. The rule declares the resulting paths, so they must agree.
experiment_name <- paste0("n_", dims)

# Rows (coefficient scenario) by columns (R2), as in the paper.
form <- as.formula("type ~ R2")

# --- Data -------------------------------------------------------------------

sim_results <- readRDS(results_rds)
performance <- sim_results$performance
model_summary <- sim_results$model_summary

performance <- performance %>%
  filter(.data$n == n_value, .data$p == p_value, !.data$failed)

if (nrow(performance) == 0) {
  stop("No successful fits for n = ", n_value, ", p = ", p_value, call. = FALSE)
}

contrast_labels <- vapply(config$contrasts, function(x) x$label, character(1))

# Facet/grouping columns carried through every plot.
cond_cols <- c("id", "n", "p", "Gs", "type", "R2")

# Quantities plotted. rmse_bpp* are the per-parameter RMSEs, i.e. the paper's
#   RMSE = 1/p sum_i sqrt( 1/S sum_s (b_i^(s) - b_i)^2 ),
# computed by prmse_per_parameter() rather than the posterior-mean RMSE.
quantities <- c("lpd_test", "rmse_bpp", "rmse_bpp0", "rmse_bppn0")

# Delta Q = Q(grouped) - Q(nongrouped), matched on (condition, replication).
delta_for <- function(ct) {
  keys <- c(cond_cols, "simnr")
  grouped <- performance %>%
    filter(.data$id_model == ct$grouped) %>%
    select(all_of(c(keys, quantities)))
  nongrouped <- performance %>%
    filter(.data$id_model == ct$nongrouped) %>%
    select(all_of(c(keys, quantities)))

  if (nrow(grouped) == 0 || nrow(nongrouped) == 0) {
    warning("Contrast '", ct$label, "' skipped: missing ",
            if (nrow(grouped) == 0) ct$grouped else ct$nongrouped,
            call. = FALSE)
    return(NULL)
  }

  inner_join(grouped, nongrouped, by = keys, suffix = c(".g", ".ng")) %>%
    mutate(across(all_of(paste0(quantities, ".g")),
                  ~ .x - get(sub("\\.g$", ".ng", cur_column())),
                  .names = "{.col}")) %>%
    select(all_of(c(keys, paste0(quantities, ".g")))) %>%
    rename_with(~ sub("\\.g$", "", .x), ends_with(".g")) %>%
    pivot_longer(all_of(quantities), names_to = "var", values_to = "value") %>%
    mutate(quantity = ct$label)
}

difplotdf <- map_dfr(config$contrasts, delta_for)

if (nrow(difplotdf) == 0) {
  stop("No contrast could be formed; check `contrasts:` against `models:`.",
       call. = FALSE)
}

# ELPD differences are reported on the asinh scale: linear near zero, log-like
# for large values, so the panels stay readable across settings.
difplotdf <- bind_rows(
  difplotdf,
  difplotdf %>%
    filter(.data$var == "lpd_test") %>%
    mutate(value = asinh(.data$value), var = "lpd_test_asinh")
)

difplotdf <- difplotdf %>%
  mutate(
    quantity = factor(.data$quantity, levels = contrast_labels),
    var = as.factor(.data$var),
    type = factor(.data$type, levels = names(label_gcf)),
    R2 = as.factor(.data$R2),
    p = as.factor(.data$p),
    n = as.factor(.data$n)
  )

# --- Delta figures ----------------------------------------------------------

# `bound` drops |value| >= bound before plotting, as in the interactive script:
# a handful of diverged fits would otherwise flatten every panel.
delta_figure <- function(qoi, ylabel, title, bound, out) {
  plt <- diff_qoi_plot(
    dat = difplotdf,
    xlabel = "Prior",
    ylabel = ylabel,
    qoi = qoi,
    title = title,
    delta_flag = TRUE,
    save_flag = FALSE,
    form = form,
    bound = bound
  )
  save_plot(plt, out, width = 17, height = 11)
  message("wrote ", out)
}

delta_figure("lpd_test_asinh", "ELPD", "", bound = 15,
             out = out_files[["elpd"]])
delta_figure("rmse_bpp", "RMSE", "All coefficients", bound = 3,
             out = out_files[["rmse_all"]])
delta_figure("rmse_bpp0", "RMSE", "Zero coefficients", bound = 3,
             out = out_files[["rmse_zero"]])
delta_figure("rmse_bppn0", "RMSE", "Nonzero coefficients", bound = 5,
             out = out_files[["rmse_nonzero"]])

# --- ROC curves -------------------------------------------------------------

# A coefficient is "selected" when its central credible interval excludes zero;
# sweeping the interval width traces out the ROC curve.
quantile_pairs <- list(
  c("q1", "q99"), c("q2.5", "q97.5"), c("q5", "q95"), c("q10", "q90"),
  c("q15", "q85"), c("q20", "q80"), c("q25", "q75"), c("q33", "q67"),
  c("q35", "q65"), c("q40", "q60"), c("q50", "q50")
)

# Map every model onto its contrast label and grouped/nongrouped version, so the
# ROC curves pair up the same way the delta figures do.
model_versions <- map_dfr(config$contrasts, function(ct) {
  tibble(
    id_model = c(ct$grouped, ct$nongrouped),
    prior = ct$label,
    version = c("grouped", "nongrouped")
  )
}) %>%
  distinct(.data$id_model, .data$version, .keep_all = TRUE)

cond_table <- map_dfr(config$simulations, function(spec) {
  as_tibble(sim_cond_from_spec(spec)) %>%
    select(all_of(c("id", "n", "p", "type", "R2"))) %>%
    rename(cond_id = "id")
})

roc_input <- model_summary %>%
  inner_join(cond_table, by = "cond_id") %>%
  filter(.data$n == n_value, .data$p == p_value) %>%
  filter(grepl("^beta\\[", .data$variable)) %>%
  inner_join(model_versions, by = "id_model")

missing_q <- setdiff(unique(unlist(quantile_pairs)), names(roc_input))
if (length(missing_q) > 0) {
  stop("Posterior summaries lack quantile column(s): ",
       paste(missing_q, collapse = ", "),
       ". Check `smqoi.probsoi` in the config.", call. = FALSE)
}

roc_data <- bind_rows(lapply(quantile_pairs, function(q) {
  compute_roc_data(roc_input, q[1], q[2]) %>%
    mutate(threshold = paste(q[1], "-", q[2]))
}))

roc_data <- roc_data %>%
  inner_join(model_versions, by = "id_model") %>%
  mutate(
    prior = factor(.data$prior, levels = contrast_labels),
    type = factor(.data$type, levels = names(label_gcf)),
    R2 = as.factor(.data$R2)
  )

proc <- roc_data %>%
  ggplot(aes(x = .data$FPR, y = .data$TPR,
             color = .data$prior, linetype = .data$version)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1) +
  geom_abline(linetype = "dashed", color = "gray") +
  scale_color_paletteer_d(my_palette) +
  scale_linetype_manual(values = c("grouped" = "dashed",
                                   "nongrouped" = "solid")) +
  ggh4x::facet_nested(
    R2 ~ type,
    labeller = labeller(R2 = label_R2, type = label_gcf),
    independent = "y",
    scales = "free"
  ) +
  labs(
    title = "ROC curves",
    x = "False Positive Rate (1 - specificity)",
    y = "True Positive Rate (sensitivity)",
    color = "Prior",
    linetype = "Version"
  ) +
  paper_theme +
  theme(
    legend.key.size = unit(1, "cm"),
    legend.text = element_text(size = 15),
    legend.title = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 1, size = 18)
  )

save_plot(proc, out_files[["roc"]], width = 20, height = 7)
message("wrote ", out_files[["roc"]])
