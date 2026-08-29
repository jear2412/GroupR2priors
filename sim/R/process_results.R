# Aggregate every per-model batch file into one tidy performance table.
#
# This is the pipeline-native summary; the legacy tree written by
# collect_legacy.R is what feeds the existing plotting scripts.

library(dplyr)
library(tibble)

source("sim/R/helpers.R")

result_files <- unlist(snakemake@input[["results"]])
out_csv <- snakemake@output[["csv"]]
out_rds <- snakemake@output[["rds"]]

config <- read_sim_config()

cond_row <- function(cond_id) {
  spec <- find_by_id(config$simulations, cond_id)
  sim_cond_from_spec(spec)
}

# results/cond_{cond_id}/{model_id}/batch_{batch}.rds
parse_path <- function(path) {
  parts <- strsplit(path, "/", fixed = TRUE)[[1]]
  k <- length(parts)
  list(
    cond_id = as.integer(sub("^cond_", "", parts[k - 2])),
    model_id = parts[k - 1],
    batch = as.integer(sub("\\.rds$", "", sub("^batch_", "", parts[k])))
  )
}

# model_performance is a flat list of scalars (prmse_per_parameter() already
# averages). Anything longer is collapsed to its mean so the table stays tidy.
performance_scalars <- function(perf) {
  lapply(perf, function(x) {
    if (length(x) == 1L) x else mean(unlist(x), na.rm = TRUE)
  })
}

performance_rows <- list()
summary_rows <- list()

for (path in result_files) {
  meta <- parse_path(path)
  batch <- readRDS(path)
  model_spec <- find_by_id(config$models, meta$model_id)
  cond <- cond_row(meta$cond_id)

  for (rep_chr in names(batch)) {
    res <- batch[[rep_chr]]
    rep_id <- as.integer(rep_chr)

    if (is.null(res)) {
      performance_rows[[length(performance_rows) + 1L]] <- tibble(
        cond, id_model = meta$model_id, label = model_spec$label,
        mcmc_name = model_spec$mcmc_name, simnr = rep_id, failed = TRUE
      )
      next
    }

    performance_rows[[length(performance_rows) + 1L]] <- tibble(
      cond,
      id_model = meta$model_id, label = model_spec$label,
      mcmc_name = model_spec$mcmc_name, simnr = rep_id, failed = FALSE,
      !!!performance_scalars(res$model_performance)
    )

    # Keep only the coefficient rows. model_summary also holds one row per
    # observation for mu_tilde/log_lik/mu_tilde_test/log_lik_test, which nothing
    # downstream uses and which would make this table enormous (n + 2*ntest extra
    # rows per fit).
    summary_rows[[length(summary_rows) + 1L]] <-
      as_tibble(res$model_summary) %>%
      filter(grepl("^b_Intercept$|^beta\\[|^sigma$", .data$variable)) %>%
      add_column(
        cond_id = meta$cond_id, id_model = meta$model_id,
        mcmc_name = model_spec$mcmc_name, simnr = rep_id,
        .before = 1
      )
  }
}

performance <- bind_rows(performance_rows)
model_summary <- if (length(summary_rows) > 0) bind_rows(summary_rows) else tibble()

ensure_dir(out_csv)
write.csv(performance, out_csv, row.names = FALSE)
saveRDS(
  list(performance = performance, model_summary = model_summary),
  out_rds
)

n_failed <- sum(performance$failed)
message(
  "Aggregated ", nrow(performance), " fits (",
  n_failed, " failed) from ", length(result_files), " batch files."
)
