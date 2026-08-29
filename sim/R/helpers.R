# Shared helpers for the Snakemake pipeline.
#
# Every pipeline script sources this file and reads the YAML config itself,
# rather than using snakemake@config: Snakemake flattens nested list-of-specs
# structures (config$models would lose its nesting), so we re-read the raw YAML.
# $SIM_CONFIG must therefore agree with --configfile; sim/smoketest.sh sets both.

`%||%` <- function(x, y) if (is.null(x)) y else x

read_sim_config <- function() {
  yaml::read_yaml(Sys.getenv("SIM_CONFIG", "sim/config.yaml"))
}

find_by_id <- function(items, item_id) {
  matches <- Filter(function(x) as.character(x$id) == as.character(item_id), items)
  if (length(matches) == 0) {
    stop("Unknown id: ", item_id, call. = FALSE)
  }
  matches[[1]]
}

# --- Conversions between the YAML specs and the shapes the engine expects ----

# A `simulations:` entry -> the one-row data.frame that make_dgp()/boss0_dgp()
# and get_sim_fit_params_data() index with sim_cond$<field>.
sim_cond_from_spec <- function(spec) {
  spec$id <- as.integer(spec$id)
  as.data.frame(spec, stringsAsFactors = FALSE)
}

# Hyperparameters that depend on the simulation condition.
#
# Section 3.2.2 of the paper sets the R2 prior from the group-level concentration:
# a1 = G * aG and a2 = 0.5, so (mu_R2, nu_R2) = (a1/(a1+a2), a1+a2) change with
# the number of groups G. The engine's get_*_fit_params() take R2_mean/R2_prec as
# fixed numbers, so we resolve them here, per condition, before handing the spec
# over. A model spec opts in with a `derived:` block:
#
#   derived: {aG: 0.5, cg: 0.5, a2: 0.5}
#
# giving api = aG for the nongrouped R2D2 and (api_groups, api_coefs) = (aG, cg)
# for its grouped counterpart. Models with fully fixed hyperparameters (R2-c,
# R2-d, R2-u) just use `extra_params:` and are left untouched.
#
# The beta prime takes a `derived:` block too, for a different reason: GIGG can
# tie its group shapes to the sample size (flag_ag/flag_bg give a_g = 1/n), and
# a beta prime matched to such a GIGG needs the same 1/n shapes.
# get_gigg_fit_params() does that substitution inside the engine;
# get_betaprime_fit_params() takes a and b as fixed numbers, so it happens here:
#
#   derived: {a_from_n: true, b: 0.5}   ->  a = 1/n, b = 0.5
#
# GIGG takes one as well, for a third reason. The GIGGs calibrated to the R2-*
# priors have shapes that only hold for the design they were calibrated at: the
# R2 the GIGG hierarchy implies depends on G and p_g, and so does the target
# Beta(G * aG, a2). So they are listed per number of groups and picked by the
# condition's Gs:
#
#   derived: {by_G: {10: {ag: 0.363, bg: 10}, 50: {ag: 0.488, bg: 3.826}}}
#
# This keeps one model id per calibration target (gigg01 is "the GIGG matched to
# R2-0.1" in both blocks), which is what `contrast_sets:` needs -- a contrast
# list is shared by every (n, p) block, so the pairing cannot be varied there.
resolve_extra_params <- function(spec, sim_cond = NULL) {
  extra <- spec$extra_params %||% list()
  derived <- spec$derived
  if (is.null(derived)) {
    return(extra)
  }
  if (is.null(sim_cond)) {
    stop("Model '", spec$id, "' has a `derived:` block, which needs a simulation ",
         "condition to resolve.", call. = FALSE)
  }

  if (identical(spec$mcmc_name, "betaprime")) {
    n <- as.numeric(sim_cond$n)
    shape <- function(from_n, fixed, nm) {
      if (isTRUE(from_n)) {
        return(1 / n)
      }
      if (is.null(fixed)) {
        stop("Model '", spec$id, "' needs either `", nm, "_from_n: true` or a ",
             "fixed `", nm, ":` in its `derived:` block.", call. = FALSE)
      }
      as.numeric(fixed)
    }
    extra$a <- shape(derived$a_from_n, derived$a, "a")
    extra$b <- shape(derived$b_from_n, derived$b, "b")
    return(extra)
  }

  if (identical(spec$mcmc_name, "gigg")) {
    by_G <- derived$by_G
    if (is.null(by_G)) {
      stop("GIGG model '", spec$id, "' has a `derived:` block but no `by_G:` ",
           "map of calibrated shapes.", call. = FALSE)
    }
    G_key <- as.character(as.numeric(sim_cond$Gs))
    pair <- by_G[[G_key]]
    if (is.null(pair)) {
      stop("GIGG model '", spec$id, "' has no calibrated shapes for G = ", G_key,
           ". Its `by_G:` block covers G = ", paste(names(by_G), collapse = ", "),
           "; calibrate the missing design with ",
           "scripts/sim_group/calibrate_gigg_r2.R --G=", G_key, ".", call. = FALSE)
    }
    if (is.null(pair$ag) || is.null(pair$bg)) {
      stop("GIGG model '", spec$id, "' needs both `ag:` and `bg:` under ",
           "`by_G: {", G_key, ": ...}`.", call. = FALSE)
    }
    # The engine reads flag_ag/flag_bg unconditionally (get_gigg_fit_params()),
    # so they have to be present even though a calibrated GIGG never uses the
    # 1/n defaults they select.
    extra$flag_ag <- FALSE
    extra$flag_bg <- FALSE
    extra$ag <- as.numeric(pair$ag)
    extra$bg <- as.numeric(pair$bg)
    return(extra)
  }

  G <- as.numeric(sim_cond$Gs)
  aG <- as.numeric(derived$aG)
  a2 <- as.numeric(derived$a2 %||% 0.5)
  cg <- as.numeric(derived$cg %||% 0.5)
  a1 <- G * aG

  extra$R2_mean <- a1 / (a1 + a2)
  extra$R2_prec <- a1 + a2
  extra$gen_R2_alpha_function <- extra$gen_R2_alpha_function %||% "R2_alpha_api"

  if (identical(spec$mcmc_name, "r2d2_grouped")) {
    extra$api_groups <- aG
    extra$api_coefs <- cg
  } else {
    extra$api <- aG
  }

  extra
}

# A `models:` entry -> the element shape produced by create_fit_params() in
# scripts/sim_group/fit_params_data_lists.R, i.e. what get_sim_fit_params_data()
# consumes.
model_spec_to_fit_params <- function(spec, sim_cond = NULL) {
  list(
    id = spec$id,
    mcmc_name = spec$mcmc_name,
    fit = spec$fit,
    extra_params = resolve_extra_params(spec, sim_cond)
  )
}

# The whole `models:` list -> the `fit_params` list the engine expects.
model_grid <- function(model_specs, sim_cond = NULL) {
  lapply(model_specs, model_spec_to_fit_params, sim_cond = sim_cond)
}

# --- Paths (mirrors the patterns in the Snakefile) ---------------------------

# One file per condition, holding all of its reps (named by rep).
dataset_path <- function(config, cond_id) {
  paste0(config$paths$datasets, "cond_", cond_id, ".rds")
}

batch_path <- function(config, cond_id, model_id, batch_id) {
  paste0(
    config$paths$results, "cond_", cond_id, "/", model_id,
    "/batch_", batch_id, ".rds"
  )
}

batch_of_rep <- function(config, rep_id) {
  batch_size <- max(1L, as.integer(config$batch_size %||% 1L))
  (as.integer(rep_id) - 1L) %/% batch_size + 1L
}

# --- Seeds -------------------------------------------------------------------
# Reproducible cell by cell: a single (condition, model, rep) can be re-run in
# isolation. The original driver chained sample() draws off one global seed, so
# results were only reproducible by replaying the entire grid.

data_seed <- function(config, cond_id, rep_id) {
  as.integer(config$seed) + 1000L * as.integer(cond_id) + as.integer(rep_id)
}

sampler_seed <- function(config, cond_id, rep_id) {
  as.integer(config$seed) + 100000L * as.integer(cond_id) + 1000L * as.integer(rep_id)
}

ensure_dir <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
}
