# ---------------------------------------------------------------------------
# Calibrating the GIGG hyperparameters (a_g, b_g) to the GRR2 R2 prior
# ---------------------------------------------------------------------------
#
# The Group-R2 (GRR2 / grouped R2D2) prior puts an explicit Beta prior on the
# coefficient of determination,
#
#     R2 ~ Beta(a1, a2),
#
# whereas the Group Inverse-Gamma Gamma (GIGG) prior specifies the shrinkage
# hierarchy directly and only *implies* a distribution on R2. This script finds
# the (a_g, b_g) pair whose implied R2 distribution is closest -- in 1D
# Wasserstein (earth mover's) distance -- to the GRR2 target.
#
# GIGG hierarchy simulated here (matching stan/models/gigg.stan):
#
#     tau            ~ C+(0, 1)                       global scale
#     gamma_g^2      ~ Gamma(a_g, 1)        g = 1..G   group scale
#     lambda_gj^2    ~ Inv-Gamma(b_g, 1)   j = 1..p_g  local scale
#     beta_gj        ~ N(0, tau^2 gamma_g^2 lambda_gj^2)
#
# so the total signal variance and implied R2 are
#
#     V        = tau^2 * sum_g gamma_g^2 * sum_j lambda_gj^2
#     R2_GIGG  = V / (V + 1)                      (i.e. sigma^2 = 1, X'X/n = I)
#
# V is the *scale mixture's* total variance, i.e. beta is marginalised out rather
# than drawn. scripts/sim_group/plot_R2_gigg.R instead draws beta and uses
# sum(beta^2); the two agree in distributional shape but the version here has no
# beta-level Monte Carlo noise, which matters for a stable optimisation target.
#
# Defaults for the target come from the Section 3 simulations (sim/config.yaml):
# the `derived:` rule is a1 = G * aG with a2 = 0.5, evaluated at the three
# settings aG in {0.1, 0.5, 1} of the R2-0.1 / R2-0.5 / R2-1.0 models, with
# G = 10 groups (conditions 1-10 in the study).
#
# What to expect from the fit
# ---------------------------
# With tau ~ C+(0, 1) and pc = 100 coefficients, the GIGG's total prior variance
# V is enormous under almost any (a_g, b_g) in the feasible box, so its implied
# R2 piles up at 1 and the family simply cannot reproduce the interior mass of a
# Beta(1, 0.5). Expect a boundary solution at a_g = 0.5 for the aG >= 0.5
# targets: the constraint, not the optimiser, is binding there. `on_bound` in
# the returned fit flags this. Read the calibrated values as "the closest GIGG
# available under the sparsity constraint", not as an exact match.
#
# Run with the project's conda R, from the repository root (takes ~5 minutes at
# the default G = 10; raise --n_cores to parallelise the grid stage):
#
#     sim/env/bin/Rscript scripts/sim_group/calibrate_gigg_r2.R
#
# The design is a flag, so the p = 500 block (G = 50) is a second run:
#
#     sim/env/bin/Rscript scripts/sim_group/calibrate_gigg_r2.R --G=50 --n_cores=8
#
# Options: --G, --p_g, --n_search, --n_eval, --n_cores, --seed, --method,
# --aG=0.1,0.5,1, --out_dir, --no-checks. Outputs are named by design, so runs
# for different G do not overwrite each other.
#
# On the cluster, submit scripts/sim_group/run_calibrate_gigg_r2.sh instead.
#
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
})

# ---------------------------------------------------------------------------
# 0. Defaults
# ---------------------------------------------------------------------------

# Study design the calibration is run for (Section 3, p = 100 block).
#
# Two sample sizes on purpose. Every objective evaluation pushes n x (G + G*p_g)
# uniforms through `qgamma()`, which costs ~2 microseconds each and dominates the
# runtime, so the *search* runs on a smaller sample (n_search) and the reported
# fit is then *validated* on a large, independently seeded sample (n_eval).
GIGG_DEFAULTS <- list(
  G        = 10,      # number of groups
  p_g      = 10,      # covariates per group (G * p_g = p = 100)
  n_search = 4000L,   # prior draws used inside the optimisation
  n_eval   = 20000L,  # prior draws used for the reported distance and the plots
  n_cores  = 1L,      # >1 parallelises the grid stage (parallel::mclapply)
  seed     = 2024L
)

# GRR2 target: a1 = G * aG, a2 = 0.5 (resolve_extra_params() in sim/R/helpers.R).
GRR2_TARGET_DEFAULTS <- list(
  aG_grid = c(0.1, 0.5, 1.0),  # the three Section 3 settings
  a2      = 0.5
)

# Optimisation bounds. a_g <= 0.5 keeps the marginal prior's pole at zero (the
# Gamma(a_g, 1) group scale is only unbounded at the origin for a_g < 1, and the
# 0.5 cap is the sparse regime used in the paper); b_g <= 10 is a numerical
# guard -- larger b_g makes Inv-Gamma(b_g, 1) concentrate near 1/b_g and adds
# nothing. The lower bounds are strictly positive: both shapes must stay > 0.
GIGG_BOUNDS <- list(
  lower = c(a_g = 1e-3, b_g = 1e-3),
  upper = c(a_g = 0.5,  b_g = 10)
)

#' GRR2 Beta hyperparameters implied by the automatic rule a1 = G * aG.
#'
#' @param aG group-level Dirichlet concentration (0.1, 0.5 or 1 in the study).
#' @param G number of groups.
#' @param a2 second Beta shape (0.5 in the study).
#' @return named numeric vector c(a1 = , a2 = ).
grr2_beta_params <- function(aG, G = GIGG_DEFAULTS$G, a2 = GRR2_TARGET_DEFAULTS$a2) {
  stopifnot(aG > 0, G >= 1, a2 > 0)
  c(a1 = G * aG, a2 = a2)
}

# ---------------------------------------------------------------------------
# 1. Target distribution: R2 ~ Beta(a1, a2)
# ---------------------------------------------------------------------------

#' Draw N samples from the GRR2 target R2 prior.
#'
#' Draws can be made deterministic by supplying `u`: uniforms are pushed through
#' the Beta quantile function, which is what lets the objective below use common
#' random numbers (see `make_gigg_uniforms()`).
#'
#' @param n_draws number of samples.
#' @param a1,a2 Beta shapes; default to the aG = 0.5 setting of the study.
#' @param u optional vector of n_draws uniforms for inverse-CDF sampling.
#' @return numeric vector of R2 draws in (0, 1).
draw_target_R2 <- function(n_draws = GIGG_DEFAULTS$n_eval,
                           a1 = grr2_beta_params(0.5)["a1"],
                           a2 = grr2_beta_params(0.5)["a2"],
                           u = NULL) {
  stopifnot(a1 > 0, a2 > 0)
  if (is.null(u)) {
    return(rbeta(n_draws, shape1 = a1, shape2 = a2))
  }
  stopifnot(length(u) == n_draws)
  qbeta(u, shape1 = a1, shape2 = a2)
}

# ---------------------------------------------------------------------------
# 2. GIGG simulation
# ---------------------------------------------------------------------------

#' Pre-draw the uniforms backing a whole GIGG prior sample of size n_draws.
#'
#' The optimiser evaluates the objective at many (a_g, b_g); redrawing the
#' randomness each time would make the objective a noisy step function that
#' finite-difference gradients cannot follow. Freezing the uniforms (common
#' random numbers) and pushing them through the quantile functions instead makes
#' the simulated R2 a smooth, monotone, *deterministic* function of (a_g, b_g).
#'
#' @param n_draws number of prior draws.
#' @param G number of groups; p_g covariates per group.
#' @param seed RNG seed.
#' @return list with `tau` (n_draws), `gam` (n_draws x G), `lam`
#'   (n_draws x G*p_g) uniforms plus the design constants and a
#'   (G*p_g) x G 0/1 block matrix used to sum local scales within groups.
make_gigg_uniforms <- function(n_draws = GIGG_DEFAULTS$n_eval,
                               G = GIGG_DEFAULTS$G,
                               p_g = GIGG_DEFAULTS$p_g,
                               seed = GIGG_DEFAULTS$seed) {
  stopifnot(n_draws >= 1, G >= 1, p_g >= 1)
  set.seed(seed)
  pc <- G * p_g

  # Group index of every covariate, e.g. 1,1,...,1,2,2,...  (as in gigg.stan's pg).
  group_of <- rep(seq_len(G), each = p_g)
  # Indicator matrix: lam2 %*% blocks gives the within-group sums of lambda^2.
  blocks <- matrix(0, nrow = pc, ncol = G)
  blocks[cbind(seq_len(pc), group_of)] <- 1

  list(
    tau     = runif(n_draws),
    gam     = matrix(runif(n_draws * G), nrow = n_draws, ncol = G),
    lam     = matrix(runif(n_draws * pc), nrow = n_draws, ncol = pc),
    blocks  = blocks,
    n_draws = n_draws,
    G       = G,
    p_g     = p_g
  )
}

#' Simulate the R2 implied by the GIGG prior at a candidate (a_g, b_g).
#'
#' Fully vectorised: all n_draws are generated with a handful of quantile-function
#' calls on matrices, no `replicate()` loop.
#'
#' @param a_g group-scale Gamma shape (shared across groups).
#' @param b_g local-scale Inv-Gamma shape (shared across covariates).
#' @param unif output of `make_gigg_uniforms()`; if NULL, fresh uniforms are
#'   drawn from the other arguments (ordinary Monte Carlo).
#' @param n_draws,G,p_g,seed used only when `unif` is NULL.
#' @return numeric vector of implied R2 draws in [0, 1].
simulate_gigg_R2 <- function(a_g, b_g,
                             unif = NULL,
                             n_draws = GIGG_DEFAULTS$n_eval,
                             G = GIGG_DEFAULTS$G,
                             p_g = GIGG_DEFAULTS$p_g,
                             seed = NULL) {
  stopifnot(length(a_g) == 1, length(b_g) == 1, a_g > 0, b_g > 0)
  if (is.null(unif)) {
    unif <- make_gigg_uniforms(n_draws, G, p_g,
                               seed = if (is.null(seed)) sample.int(.Machine$integer.max, 1) else seed)
  }

  # tau ~ C+(0, 1): the half-Cauchy quantile function is tan(pi * u / 2).
  tau2 <- tan(pi * unif$tau / 2)^2

  # gamma_g^2 ~ Gamma(a_g, rate = 1), one column per group.
  gam2 <- qgamma(unif$gam, shape = a_g, rate = 1)

  # lambda_gj^2 ~ Inv-Gamma(b_g, 1), i.e. the reciprocal of a Gamma(b_g, 1) draw.
  # For very small b_g the Gamma quantile can underflow to 0, which would give
  # Inf; that is a genuine (finite-precision) R2 = 1 draw and is handled below.
  lam2 <- 1 / qgamma(unif$lam, shape = b_g, rate = 1)

  # Within-group sums of the local scales, then the total prior variance
  #   V = tau^2 * sum_g gamma_g^2 * sum_j lambda_gj^2.
  lam2_grouped <- lam2 %*% unif$blocks          # n_draws x G
  V <- tau2 * rowSums(gam2 * lam2_grouped)

  # R2 = V / (V + 1), written as 1 / (1 + 1/V) so that V = Inf maps to 1 rather
  # than to NaN, and V = 0 maps to 0.
  R2 <- 1 / (1 + 1 / V)
  R2[!is.finite(R2)] <- 1
  R2
}

# ---------------------------------------------------------------------------
# 3. Objective: 1D Wasserstein (earth mover's) distance
# ---------------------------------------------------------------------------

#' 1D Wasserstein-p distance between two empirical samples.
#'
#' In one dimension the optimal transport plan is the monotone rearrangement, so
#' W_p reduces to the L_p distance between the sorted samples (equal sizes) or
#' between their quantile functions on a common grid (unequal sizes). No
#' external package needed -- `transport` is not in sim/env.
#'
#' @param x,y numeric samples.
#' @param p order of the distance (1 = earth mover's distance).
#' @return scalar distance.
wasserstein1d <- function(x, y, p = 1) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  stopifnot(length(x) > 0, length(y) > 0, p >= 1)

  if (length(x) == length(y)) {
    d <- abs(sort(x) - sort(y))
  } else {
    # Compare quantile functions on the midpoints of a common grid.
    m <- max(length(x), length(y))
    probs <- (seq_len(m) - 0.5) / m
    d <- abs(quantile(x, probs, names = FALSE, type = 1) -
             quantile(y, probs, names = FALSE, type = 1))
  }
  if (p == 1) mean(d) else mean(d^p)^(1 / p)
}

#' Objective surface: W1 between the GIGG-implied and the target R2 samples.
#'
#' @param par numeric c(a_g, b_g). Non-positive entries return a large finite
#'   value so that unconstrained optimisers (Nelder-Mead) stay in the feasible
#'   region instead of erroring.
#' @param target_R2 fixed sample from the GRR2 target.
#' @param unif frozen uniforms (common random numbers).
#' @param p order of the Wasserstein distance.
#' @return scalar objective value.
gigg_objective <- function(par, target_R2, unif, p = 1) {
  a_g <- par[1]
  b_g <- par[2]
  if (!is.finite(a_g) || !is.finite(b_g) || a_g <= 0 || b_g <= 0) {
    return(.Machine$double.xmax^0.5)  # large but finite: keeps optim() alive
  }
  wasserstein1d(simulate_gigg_R2(a_g, b_g, unif = unif), target_R2, p = p)
}

# ---------------------------------------------------------------------------
# 4./5. Optimisation under box constraints
# ---------------------------------------------------------------------------

#' Calibrate (a_g, b_g) to a GRR2 Beta(a1, a2) target.
#'
#' Two stages, both under the same frozen uniforms:
#'   1. a coarse grid over the feasible box, which is cheap, embarrassingly
#'      parallel, and immune to the local minima that a single start can fall
#'      into (the objective is flat over large parts of the box, because once
#'      b_g is small enough the implied R2 is pinned at 1 whatever a_g does);
#'   2. a local refine from the best grid point. "Nelder-Mead" is the
#'      derivative-free default and runs on a logit-transformed parameterisation
#'      so the box is respected without a penalty term; "L-BFGS-B" honours the
#'      bounds directly but spends 2 extra evaluations per finite-difference
#'      gradient.
#'
#' The distance reported at the end is *not* the search objective: it is
#' recomputed on `n_eval` draws under a different seed, so it is an honest
#' out-of-sample measure of fit rather than the minimised (optimistic) value.
#'
#' @param a1,a2 target Beta shapes.
#' @param G,p_g,seed simulation design.
#' @param n_search draws used inside the optimisation; n_eval draws for the
#'   reported distance and the returned samples.
#' @param method "Nelder-Mead" or "L-BFGS-B".
#' @param grid list(a_g = , b_g = ) of grid values for stage 1; NULL uses a
#'   default grid spanning the box, spaced finely near the origin where the
#'   implied R2 changes fastest.
#' @param bounds list(lower = , upper = ) box constraints.
#' @param p order of the Wasserstein distance.
#' @param n_cores cores for the grid stage.
#' @param verbose print the grid-stage result.
#' @return list with `a_g`, `b_g`, `distance` (validation), `search_distance`,
#'   the evaluated `grid`, and the `target_R2`/`gigg_R2` validation samples.
calibrate_gigg <- function(a1, a2,
                           G = GIGG_DEFAULTS$G,
                           p_g = GIGG_DEFAULTS$p_g,
                           n_search = GIGG_DEFAULTS$n_search,
                           n_eval = GIGG_DEFAULTS$n_eval,
                           seed = GIGG_DEFAULTS$seed,
                           method = c("Nelder-Mead", "L-BFGS-B"),
                           grid = NULL,
                           bounds = GIGG_BOUNDS,
                           p = 1,
                           n_cores = GIGG_DEFAULTS$n_cores,
                           verbose = TRUE) {
  method <- match.arg(method)
  lower <- bounds$lower
  upper <- bounds$upper

  # --- Frozen randomness for the search (common random numbers) --------------
  unif <- make_gigg_uniforms(n_search, G, p_g, seed = seed)
  set.seed(seed + 1L)
  target_search <- draw_target_R2(n_search, a1 = a1, a2 = a2, u = runif(n_search))

  fn <- function(par) gigg_objective(par, target_R2 = target_search, unif = unif, p = p)

  # --- Stage 1: coarse grid --------------------------------------------------
  if (is.null(grid)) {
    grid <- list(
      a_g = c(0.01, 0.05, 0.1, 0.2, 0.35, 0.5),
      b_g = c(0.01, 0.05, 0.15, 0.4, 1, 2.5, 6, 10)
    )
  }
  grid_df <- expand.grid(a_g = grid$a_g, b_g = grid$b_g)
  grid_pars <- lapply(seq_len(nrow(grid_df)), function(i) c(grid_df$a_g[i], grid_df$b_g[i]))
  grid_vals <- if (n_cores > 1L) {
    unlist(parallel::mclapply(grid_pars, fn, mc.cores = n_cores))
  } else {
    vapply(grid_pars, fn, numeric(1))
  }
  grid_df$W <- as.numeric(grid_vals)
  par0 <- as.numeric(grid_df[which.min(grid_df$W), c("a_g", "b_g")])
  if (verbose) {
    cat(sprintf("  grid stage: best (a_g, b_g) = (%.3f, %.3f), W = %.5f over %d points\n",
                par0[1], par0[2], min(grid_df$W), nrow(grid_df)))
  }

  # --- Stage 2: local refine -------------------------------------------------
  # Logit map between the box and the whole real line.
  to_box   <- function(z) lower + (upper - lower) / (1 + exp(-z))
  from_box <- function(x) {
    x <- pmin(pmax(x, lower + 1e-8), upper - 1e-8)
    log((x - lower) / (upper - x))
  }

  fit <- if (method == "L-BFGS-B") {
    optim(par0, fn, method = "L-BFGS-B", lower = lower, upper = upper,
          control = list(factr = 1e10, pgtol = 1e-5, maxit = 60))
  } else {
    z_fit <- optim(from_box(par0), function(z) fn(to_box(z)),
                   method = "Nelder-Mead",
                   control = list(reltol = 1e-6, maxit = 120))
    z_fit$par <- to_box(z_fit$par)
    z_fit
  }
  # Keep the grid point if the refine somehow did worse (can happen if
  # Nelder-Mead terminates on its iteration cap in a flat region).
  best_par <- if (fit$value <= min(grid_df$W)) as.numeric(fit$par) else par0
  best_val <- min(fit$value, min(grid_df$W))

  a_g <- min(max(best_par[1], lower[["a_g"]]), upper[["a_g"]])
  b_g <- min(max(best_par[2], lower[["b_g"]]), upper[["b_g"]])

  # --- Validation on a larger, independently seeded sample -------------------
  # Only the resulting R2 draws are kept, not the uniforms behind them: those are
  # n_eval x (G*p_g) doubles per fit. `eval_seed` below reproduces them.
  eval_seed <- seed + 101L
  unif_eval <- make_gigg_uniforms(n_eval, G, p_g, seed = eval_seed)
  set.seed(seed + 102L)
  target_eval <- draw_target_R2(n_eval, a1 = a1, a2 = a2, u = runif(n_eval))
  gigg_eval <- simulate_gigg_R2(a_g, b_g, unif = unif_eval)

  # Flag boundary solutions: they mean the target is outside what GIGG can reach
  # under the constraints, not that the optimiser failed.
  on_bound <- c(a_g = isTRUE(all.equal(a_g, upper[["a_g"]], tolerance = 1e-3)) ||
                       isTRUE(all.equal(a_g, lower[["a_g"]], tolerance = 1e-3)),
                b_g = isTRUE(all.equal(b_g, upper[["b_g"]], tolerance = 1e-3)) ||
                       isTRUE(all.equal(b_g, lower[["b_g"]], tolerance = 1e-3)))

  list(
    a_g             = a_g,
    b_g             = b_g,
    distance        = wasserstein1d(gigg_eval, target_eval, p = p),  # validation
    search_distance = best_val,                                      # minimised value
    on_bound        = on_bound,
    method          = method,
    convergence     = fit$convergence,
    grid            = grid_df,
    target          = c(a1 = unname(a1), a2 = unname(a2)),
    design          = c(G = G, p_g = p_g, n_search = n_search, n_eval = n_eval,
                        seed = seed, eval_seed = eval_seed),
    target_R2       = target_eval,
    gigg_R2         = gigg_eval
  )
}

# ---------------------------------------------------------------------------
# 6. Summaries and plotting helpers
# ---------------------------------------------------------------------------

#' Compact distributional summary used for the printed report.
summarise_R2 <- function(x, label) {
  data.frame(
    distribution = label,
    mean         = mean(x),
    sd           = stats::sd(x),
    q05          = unname(quantile(x, 0.05)),
    median       = unname(quantile(x, 0.5)),
    q95          = unname(quantile(x, 0.95)),
    P_R2_lt_0.1  = mean(x < 0.1),
    P_R2_gt_0.9  = mean(x > 0.9)
  )
}

#' Long data frame of target vs calibrated GIGG draws, for plotting.
#' Uses the validation samples stored by `calibrate_gigg()`.
calibration_draws <- function(fit, aG) {
  rbind(
    data.frame(R2 = fit$target_R2, prior = "GRR2 target",       aG = aG),
    data.frame(R2 = fit$gigg_R2,   prior = "GIGG (calibrated)", aG = aG)
  )
}

#' Overlaid histogram + ECDF comparison, faceted by the aG setting.
#'
#' Both distributions pile up at the boundaries of [0, 1], where a KDE is
#' misleading; the ECDF panel is the honest companion, since the plotted vertical
#' gap between the two curves integrates to exactly the W1 distance.
plot_calibration <- function(draws, labels) {
  draws$facet <- factor(labels[as.character(draws$aG)], levels = unname(labels))
  draws$prior <- factor(draws$prior, levels = c("GRR2 target", "GIGG (calibrated)"))
  pal <- c("GRR2 target" = "#3B6EA5", "GIGG (calibrated)" = "#C1502E")

  p_hist <- ggplot(draws, aes(x = R2, fill = prior)) +
    geom_histogram(aes(y = after_stat(density)), breaks = seq(0, 1, length.out = 41),
                   position = "identity", alpha = 0.5, colour = NA) +
    facet_wrap(~facet, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = pal, name = NULL) +
    labs(x = expression(R^2), y = "density",
         title = "Implied prior on R2: GRR2 target vs. Wasserstein-calibrated GIGG") +
    theme_minimal(base_size = 13) +
    theme(legend.position = "top", axis.text.y = element_blank())

  p_ecdf <- ggplot(draws, aes(x = R2, colour = prior)) +
    stat_ecdf(linewidth = 0.8) +
    facet_wrap(~facet, nrow = 1) +
    scale_colour_manual(values = pal, name = NULL) +
    labs(x = expression(R^2), y = "ECDF",
         caption = "The area between the two ECDFs equals the 1D Wasserstein distance being minimised.") +
    theme_minimal(base_size = 13) +
    theme(legend.position = "none")

  list(histogram = p_hist, ecdf = p_ecdf)
}

# ---------------------------------------------------------------------------
# Self-checks (this is a test script: verify the pieces before trusting the fit)
# ---------------------------------------------------------------------------

run_self_checks <- function() {
  cat("Running self-checks ...\n")

  # (a) W1 of a sample against an independent sample from the same law is small,
  #     and W1(x, x) is exactly 0.
  set.seed(1)
  x <- rbeta(5000, 2, 3); y <- rbeta(5000, 2, 3)
  stopifnot(wasserstein1d(x, x) == 0)
  stopifnot(wasserstein1d(x, y) < 0.02)

  # (b) W1 recovers a known location shift for a pure translation.
  stopifnot(abs(wasserstein1d(x, x + 0.25) - 0.25) < 1e-8)

  # (c) The target sampler matches the Beta it claims to draw from.
  tgt <- draw_target_R2(20000, a1 = 5, a2 = 0.5)
  stopifnot(abs(mean(tgt) - 5 / 5.5) < 0.01)

  # (d) The GIGG simulator returns valid R2 values and honours common random
  #     numbers (same uniforms + same parameters => identical draws).
  u <- make_gigg_uniforms(2000, G = 10, p_g = 10, seed = 7)
  r1 <- simulate_gigg_R2(0.3, 1.5, unif = u)
  r2 <- simulate_gigg_R2(0.3, 1.5, unif = u)
  stopifnot(identical(r1, r2), all(r1 >= 0 & r1 <= 1), all(is.finite(r1)))

  # (e) Monotonicity: larger a_g (more group signal) shifts R2 up stochastically.
  stopifnot(mean(simulate_gigg_R2(0.5, 1.5, unif = u)) >
            mean(simulate_gigg_R2(0.05, 1.5, unif = u)))

  # (f) The objective is deterministic, so the optimiser sees a fixed surface.
  tgt_small <- draw_target_R2(2000, a1 = 5, a2 = 0.5, u = runif(2000))
  o1 <- gigg_objective(c(0.3, 1.5), tgt_small, u)
  o2 <- gigg_objective(c(0.3, 1.5), tgt_small, u)
  stopifnot(identical(o1, o2), is.finite(o1))

  # (g) Infeasible parameters are penalised, not fatal.
  stopifnot(is.finite(gigg_objective(c(-1, 1.5), tgt_small, u)))

  cat("All self-checks passed.\n\n")
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Main: calibrate at aG in {0.1, 0.5, 1}, report, and plot
# ---------------------------------------------------------------------------

main <- function(aG_grid = GRR2_TARGET_DEFAULTS$aG_grid,
                 G = GIGG_DEFAULTS$G,
                 p_g = GIGG_DEFAULTS$p_g,
                 n_search = GIGG_DEFAULTS$n_search,
                 n_eval = GIGG_DEFAULTS$n_eval,
                 seed = GIGG_DEFAULTS$seed,
                 method = "Nelder-Mead",
                 n_cores = GIGG_DEFAULTS$n_cores,
                 checks = TRUE,
                 out_dir = "scripts/sim_group/plots") {

  if (checks) run_self_checks()

  cat(sprintf("Design: G = %d groups x p_g = %d covariates = p %d, n_search = %d, n_eval = %d, cores = %d\n\n",
              as.integer(G), as.integer(p_g), as.integer(G * p_g),
              as.integer(n_search), as.integer(n_eval), as.integer(n_cores)))

  fits <- list()
  all_draws <- NULL
  labels <- character(0)

  for (aG in aG_grid) {
    shp <- grr2_beta_params(aG, G = G)
    cat(sprintf("--- GRR2 target: aG = %.2g  =>  R2 ~ Beta(a1 = %.3g, a2 = %.3g)  [G = %d] ---\n",
                aG, shp[["a1"]], shp[["a2"]], G))

    fit <- calibrate_gigg(a1 = shp[["a1"]], a2 = shp[["a2"]],
                          G = G, p_g = p_g,
                          n_search = n_search, n_eval = n_eval,
                          seed = seed, method = method, n_cores = n_cores)

    cat(sprintf("  optimal a_g = %.4f   (bounds (0, %.3g]%s)\n",
                fit$a_g, GIGG_BOUNDS$upper[["a_g"]],
                if (fit$on_bound[["a_g"]]) ", ON BOUNDARY" else ""))
    cat(sprintf("  optimal b_g = %.4f   (bounds (0, %.3g]%s)\n",
                fit$b_g, GIGG_BOUNDS$upper[["b_g"]],
                if (fit$on_bound[["b_g"]]) ", ON BOUNDARY" else ""))
    cat(sprintf("  W1 = %.5f on %d validation draws (%.5f minimised on %d search draws; %s, code %d)\n",
                fit$distance, n_eval, fit$search_distance, n_search,
                fit$method, fit$convergence))

    summ <- rbind(summarise_R2(fit$target_R2, "GRR2 target"),
                  summarise_R2(fit$gigg_R2, "GIGG (calibrated)"))
    print(format(summ, digits = 3), row.names = FALSE)
    cat("\n")

    fits[[as.character(aG)]] <- fit
    labels[as.character(aG)] <- sprintf(
      "aG = %.2g: Beta(%.3g, %.3g)  vs  GIGG(a_g = %.3f, b_g = %.3f), W1 = %.3f",
      aG, shp[["a1"]], shp[["a2"]], fit$a_g, fit$b_g, fit$distance)
    all_draws <- rbind(all_draws, calibration_draws(fit, aG))
  }

  # Tidy table of the calibrated hyperparameters.
  cat("Calibrated GIGG hyperparameters:\n")
  tab <- do.call(rbind, lapply(names(fits), function(k) {
    data.frame(aG = as.numeric(k),
               a1 = fits[[k]]$target[["a1"]], a2 = fits[[k]]$target[["a2"]],
               a_g = fits[[k]]$a_g, b_g = fits[[k]]$b_g, W1 = fits[[k]]$distance,
               on_bound = paste(names(which(fits[[k]]$on_bound)), collapse = ","))
  }))
  print(format(tab, digits = 4), row.names = FALSE)

  # Outputs are stamped with the design, so a G = 10 run and a G = 50 run can
  # sit side by side instead of overwriting each other.
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  stamp <- sprintf("G%d_p%d", as.integer(G), as.integer(G * p_g))

  # The table is what gets transcribed into sim/config.yaml, so keep it on disk.
  csv_file <- file.path(out_dir, sprintf("gigg_r2_calibration_%s.csv", stamp))
  write.csv(cbind(tab, G = G, p_g = p_g), csv_file, row.names = FALSE)

  plots <- plot_calibration(all_draws, labels)
  out_file <- file.path(out_dir, sprintf("gigg_r2_calibration_%s.pdf", stamp))
  pdf(out_file, width = 13, height = 8)
  print(plots$histogram)
  print(plots$ecdf)
  dev.off()
  cat(sprintf("\nSaved calibrated values to %s\nSaved comparison plots to %s\n",
              csv_file, out_file))

  invisible(list(fits = fits, table = tab, draws = all_draws, plots = plots))
}

# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

#' Turn `--key=value` arguments into a list of `main()` overrides.
#'
#' Deliberately strict: an unknown or malformed flag stops the run rather than
#' being ignored, so a typo in a batch script cannot silently produce a
#' calibration for the wrong design.
parse_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  numeric_opts <- c("G", "p_g", "n_search", "n_eval", "n_cores", "seed")
  string_opts <- c("method", "out_dir")
  opts <- list()

  for (arg in args) {
    if (!grepl("^--[A-Za-z_][A-Za-z_-]*(=.*)?$", arg)) {
      stop("Unrecognised argument: '", arg, "'", call. = FALSE)
    }
    kv <- sub("^--", "", arg)
    key <- sub("=.*$", "", kv)
    val <- if (grepl("=", kv)) sub("^[^=]*=", "", kv) else ""

    if (key %in% c("no-checks", "no_checks")) {
      opts$checks <- FALSE
    } else if (key %in% numeric_opts) {
      num <- suppressWarnings(as.numeric(val))
      if (is.na(num)) stop("--", key, " needs a number, got '", val, "'", call. = FALSE)
      opts[[key]] <- num
    } else if (key %in% string_opts) {
      opts[[key]] <- val
    } else if (key == "aG") {
      grid <- suppressWarnings(as.numeric(strsplit(val, ",")[[1]]))
      if (anyNA(grid) || length(grid) == 0) {
        stop("--aG needs a comma-separated list of numbers, got '", val, "'", call. = FALSE)
      }
      opts$aG_grid <- grid
    } else {
      stop("Unknown option: --", key, call. = FALSE)
    }
  }
  opts
}

# Run when executed as a script; stay silent when sourced for the functions.
if (!interactive() && sys.nframe() == 0L) {
  calibration <- do.call(main, parse_cli())
}
