# Figures for one `contrast_sets:` entry, for one (n, p) block of conditions.
#
# Same four delta figures plus ROC curves as the Section 3 set, but between an
# arbitrary pair of models rather than a grouped/nongrouped counterpart pair:
#
#   Delta Q = Q(plus) - Q(minus), matched on (condition, replication).
#
# The models these sets compare (beta prime, GIGG) can sample badly, so a single
# diverged fit would otherwise flatten a whole panel. Two choices follow from
# that, and they are the difference from plot_results.R:
#
#   * every quantity is drawn on the asinh scale -- linear near zero, log-like
#     in the tails, so extreme values compress instead of dominating;
#   * nothing is dropped for being extreme. Fits that failed outright cannot be
#     plotted at all, so each panel reports how many contrasts it lost to them
#     and how many of the fits it does show had divergent transitions.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(ggh4x)
  library(paletteer)
})

source("sim/R/helpers.R")
source("scripts/sim_group/plot_utils.R")

results_rds <- snakemake@input[["results"]]
set_name <- snakemake@wildcards[["contrast_set"]]
dims <- snakemake@wildcards[["dims"]] # "{n}_p_{p}"
out_files <- snakemake@output

config <- read_sim_config()

parts <- strsplit(dims, "_p_", fixed = TRUE)[[1]]
n_value <- as.integer(parts[1])
p_value <- as.integer(parts[2])

set_spec <- config$contrast_sets[[set_name]]
if (is.null(set_spec)) {
  stop("No `contrast_sets:` entry named '", set_name, "'.", call. = FALSE)
}
set_contrasts <- set_spec$contrasts
if (length(set_contrasts) == 0) {
  stop("Contrast set '", set_name, "' has no `contrasts:`.", call. = FALSE)
}

# `plus:`/`minus:` say which way the difference runs. The Section 3 sets spell
# the same thing `grouped:`/`nongrouped:`; both are accepted here.
plus_of <- function(ct) ct$plus %||% ct$grouped
minus_of <- function(ct) ct$minus %||% ct$nongrouped

for (ct in set_contrasts) {
  for (model_id in c(plus_of(ct), minus_of(ct))) {
    if (is.null(model_id)) {
      stop("Contrast '", ct$label, "' in set '", set_name,
           "' needs both `plus:` and `minus:`.", call. = FALSE)
    }
    find_by_id(config$models, model_id) # errors if the model is not configured
  }
}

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

label_R2 <- c("0.25" = "R2 = 0.25", "0.8" = "R2 = 0.8")
label_gcf <- c("con" = "Con", "dist" = "Dist", "rcoef" = "Rcoef",
               "rcon" = "Rcon", "rdist" = "Rdist")

# --- Data -------------------------------------------------------------------

sim_results <- readRDS(results_rds)
block <- sim_results$performance %>%
  filter(.data$n == n_value, .data$p == p_value)

performance <- block %>% filter(!.data$failed)

if (nrow(performance) == 0) {
  stop("No successful fits for n = ", n_value, ", p = ", p_value, call. = FALSE)
}

contrast_labels <- vapply(set_contrasts, function(x) x$label, character(1))

cond_cols <- c("id", "n", "p", "Gs", "type", "R2")
quantities <- c("lpd_test", "rmse_bpp", "rmse_bpp0", "rmse_bppn0")

delta_for <- function(ct) {
  keys <- c(cond_cols, "simnr")
  plus <- performance %>%
    filter(.data$id_model == plus_of(ct)) %>%
    select(all_of(c(keys, quantities)))
  minus <- performance %>%
    filter(.data$id_model == minus_of(ct)) %>%
    select(all_of(c(keys, quantities)))

  if (nrow(plus) == 0 || nrow(minus) == 0) {
    warning("Contrast '", ct$label, "' skipped: no successful fits for ",
            if (nrow(plus) == 0) plus_of(ct) else minus_of(ct),
            call. = FALSE)
    return(NULL)
  }

  inner_join(plus, minus, by = keys, suffix = c(".p", ".m")) %>%
    mutate(across(all_of(paste0(quantities, ".p")),
                  ~ .x - get(sub("\\.p$", ".m", cur_column())),
                  .names = "{.col}")) %>%
    select(all_of(c(keys, paste0(quantities, ".p")))) %>%
    rename_with(~ sub("\\.p$", "", .x), ends_with(".p")) %>%
    pivot_longer(all_of(quantities), names_to = "var", values_to = "value") %>%
    mutate(quantity = ct$label)
}

difplotdf <- map_dfr(set_contrasts, delta_for)

if (nrow(difplotdf) == 0) {
  stop("No contrast in set '", set_name, "' could be formed; check its models ",
       "against `models:`.", call. = FALSE)
}

# asinh for every quantity, not just ELPD: this is the readability lever, and it
# has to be applied consistently or the panels cannot be compared.
difplotdf <- difplotdf %>%
  mutate(
    value = asinh(.data$value),
    quantity = factor(.data$quantity, levels = contrast_labels),
    type = factor(.data$type, levels = names(label_gcf)),
    R2 = as.factor(.data$R2)
  )

# --- Per-panel sampling notes -----------------------------------------------

# How many reps a contrast lost because one of its two fits failed, and how many
# of the fits behind the retained contrasts had divergent transitions. Both are
# counted per (type, R2) panel, i.e. over the conditions that share one panel.
reps_expected <- length(unique(block$simnr))

# One row per contrast that could actually be formed, i.e. both of its fits
# succeeded for that (condition, rep).
pair_status <- map_dfr(set_contrasts, function(ct) {
  performance %>%
    filter(.data$id_model %in% c(plus_of(ct), minus_of(ct))) %>%
    group_by(.data$type, .data$R2, .data$id, .data$simnr) %>%
    summarise(n_ok = n(),
              any_div = any(.data$ndivergent > 0, na.rm = TRUE),
              .groups = "drop") %>%
    filter(.data$n_ok == 2L)
})

# Expected count per panel is conditions x reps x contrasts.
conds_per_panel <- block %>%
  distinct(.data$type, .data$R2, .data$id) %>%
  count(.data$type, .data$R2, name = "n_conditions")

panel_notes <- pair_status %>%
  group_by(.data$type, .data$R2) %>%
  summarise(formed = n(), diverged = sum(.data$any_div), .groups = "drop") %>%
  right_join(conds_per_panel, by = c("type", "R2")) %>%
  mutate(
    formed = coalesce(.data$formed, 0L),
    diverged = coalesce(.data$diverged, 0L),
    expected = .data$n_conditions * reps_expected * length(set_contrasts),
    note = paste0("lost ", .data$expected - .data$formed, "/", .data$expected,
                  " · divergent ", .data$diverged),
    type = factor(.data$type, levels = names(label_gcf)),
    R2 = as.factor(.data$R2)
  )

# --- Delta figures ----------------------------------------------------------

delta_figure <- function(qoi, ylabel, title, out) {
  dat <- difplotdf %>% filter(.data$var == qoi)

  plt <- dat %>%
    ggplot(aes(x = .data$quantity, y = .data$value, fill = .data$quantity)) +
    # scale = "width" keeps every violin the same width, so a contrast with a
    # long tail cannot squash the one next to it.
    geom_violin(scale = "width", trim = FALSE, alpha = 0.85) +
    geom_boxplot(width = 0.12, outlier.size = 0.5, fill = "white",
                 alpha = 0.6) +
    stat_summary(fun = median, geom = "point", color = "black", size = 1) +
    geom_hline(yintercept = 0, linetype = 2, color = my_hline_color) +
    geom_text(
      data = panel_notes, inherit.aes = FALSE,
      aes(x = -Inf, y = Inf, label = .data$note),
      hjust = -0.05, vjust = 1.4, size = 3.6, color = "grey30"
    ) +
    scale_fill_paletteer_d(my_palette) +
    ggh4x::facet_nested(
      type ~ R2,
      labeller = labeller(R2 = label_R2, type = label_gcf),
      independent = "y",
      scales = "free"
    ) +
    labs(
      y = bquote("asinh " ~ Delta ~ .(ylabel)),
      # No x title: the contrast labels say what they are, and dropping it keeps
      # the rotated labels of adjacent panels from running into it.
      x = NULL,
      title = title,
      subtitle = paste0(
        set_spec$title %||% set_name,
        " -- asinh scale, no fits dropped; per panel: contrasts lost to ",
        "failed fits, and retained contrasts with divergent transitions"
      )
    ) +
    paper_theme +
    theme(
      legend.position = "none",
      plot.subtitle = element_text(size = 12, color = "grey30"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 14)
    )

  save_plot(plt, out, width = 17, height = 11)
  message("wrote ", out)
}

delta_figure("lpd_test", "ELPD", "", out = out_files[["elpd"]])
delta_figure("rmse_bpp", "RMSE", "All coefficients",
             out = out_files[["rmse_all"]])
delta_figure("rmse_bpp0", "RMSE", "Zero coefficients",
             out = out_files[["rmse_zero"]])
delta_figure("rmse_bppn0", "RMSE", "Nonzero coefficients",
             out = out_files[["rmse_nonzero"]])

# --- ROC curves -------------------------------------------------------------

# One curve per model in the set rather than the paired grouped/nongrouped
# linetypes of the Section 3 figure: a model can appear in several contrasts
# here (GIGG is in both), so pairing would draw it twice.
quantile_pairs <- list(
  c("q1", "q99"), c("q2.5", "q97.5"), c("q5", "q95"), c("q10", "q90"),
  c("q15", "q85"), c("q20", "q80"), c("q25", "q75"), c("q33", "q67"),
  c("q35", "q65"), c("q40", "q60"), c("q50", "q50")
)

set_models <- unique(unlist(lapply(set_contrasts,
                                   function(ct) c(plus_of(ct), minus_of(ct)))))

model_labels <- tibble(
  id_model = set_models,
  model = vapply(set_models,
                 function(m) find_by_id(config$models, m)$label %||% m,
                 character(1))
)

cond_table <- map_dfr(config$simulations, function(spec) {
  as_tibble(sim_cond_from_spec(spec)) %>%
    select(all_of(c("id", "n", "p", "type", "R2"))) %>%
    rename(cond_id = "id")
})

roc_input <- sim_results$model_summary %>%
  inner_join(cond_table, by = "cond_id") %>%
  filter(.data$n == n_value, .data$p == p_value) %>%
  filter(grepl("^beta\\[", .data$variable)) %>%
  inner_join(model_labels, by = "id_model")

missing_q <- setdiff(unique(unlist(quantile_pairs)), names(roc_input))
if (length(missing_q) > 0) {
  stop("Posterior summaries lack quantile column(s): ",
       paste(missing_q, collapse = ", "),
       ". Check `smqoi.probsoi` in the config.", call. = FALSE)
}

roc_data <- bind_rows(lapply(quantile_pairs, function(q) {
  compute_roc_data(roc_input, q[1], q[2]) %>%
    mutate(threshold = paste(q[1], "-", q[2]))
})) %>%
  inner_join(model_labels, by = "id_model") %>%
  mutate(
    model = factor(.data$model, levels = model_labels$model),
    type = factor(.data$type, levels = names(label_gcf)),
    R2 = as.factor(.data$R2)
  )

proc <- roc_data %>%
  ggplot(aes(x = .data$FPR, y = .data$TPR, color = .data$model)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1) +
  geom_abline(linetype = "dashed", color = "gray") +
  scale_color_paletteer_d(my_palette) +
  ggh4x::facet_nested(
    R2 ~ type,
    labeller = labeller(R2 = label_R2, type = label_gcf),
    independent = "y",
    scales = "free"
  ) +
  labs(
    title = "ROC curves",
    subtitle = set_spec$title %||% set_name,
    x = "False Positive Rate (1 - specificity)",
    y = "True Positive Rate (sensitivity)",
    color = "Model"
  ) +
  paper_theme +
  theme(
    legend.key.size = unit(1, "cm"),
    legend.text = element_text(size = 15),
    legend.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 12, color = "grey30"),
    axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 1, size = 18)
  )

save_plot(proc, out_files[["roc"]], width = 20, height = 7)
message("wrote ", out_files[["roc"]])
