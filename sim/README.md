# Group-R2 Simulation Pipeline

A Snakemake workflow for the simulation study behind the Group-R2 decomposition
prior, reproducing **Section 3** of *R2 priors for Grouped Variance Decomposition
in High-dimensional Regression*. It replaces the old "one SLURM array task = one
replicate of the whole grid" driver with a dependency-tracked workflow whose
outputs are **per model**, so a model can be added or re-run without touching any
other model's results.

`snakemake -s sim/Snakefile --cores N all` goes from nothing to the paper's
figures.

## What each run computes

For every (simulation condition, model, replication):

- **Data generation** — one dataset per (condition, replication), generated once
  and shared by every model, so all priors are compared on identical data. All
  reps of a condition live in one file, written by a single job.
- **Estimation** — a `cmdstanr` fit of one prior to that dataset.
- **Summaries** — `fit_summary()` output: posterior summaries with real values
  and z-scores (`model_summary`), plus RMSEs on all/null/non-null coefficients,
  train and test log predictive densities, divergences, max-treedepth hits and
  E-BFMI (`model_performance`).
- **Figures** — the Section 3 comparison of each grouped prior against its
  nongrouped counterpart; see [Figures](#figures).

## Directory layout

| Path | Purpose |
|:--|:--|
| `sim/Snakefile` | the workflow |
| `sim/config.yaml` | main configuration (conditions, models, MCMC) |
| `sim/config_smoketest.yaml` | tiny configuration for the smoke test |
| `sim/R/` | the scripts each rule runs |
| `sim/slurm_profile/` | cluster executor settings |
| `sim/create_py_env/env.yml` | conda/mamba environment |
| `sim/smoketest.sh` | local end-to-end test |
| `sim/run_snakemake.sh` | `sbatch` driver for the cluster |
| `sim/data/` | generated datasets *(gitignored)* |
| `sim/models/` | Stan compile stamps *(gitignored)* |
| `sim/results/` | per-model results *(gitignored)* |
| `sim/summaries/` | aggregated tables *(gitignored)* |
| `results/group_r2/` | legacy-layout results for the plotting scripts *(gitignored)* |
| `results/group_r2/plots/` | the paper's figures *(gitignored)* |
| `stan/compiled/` | Stan executables *(gitignored)* |

The simulation engine itself lives outside `sim/`, in
`scripts/aux_functions/` (DGPs, priors, Stan fitting, summaries) and
`stan/models/` — the pipeline calls it rather than reimplementing it.

## Run from the repository root (important)

Unlike most Snakemake projects, this workflow is **not** run from its own
directory. The engine hardcodes repo-root-relative paths — `stan/models` and
`stan/compiled` in `scripts/aux_functions/stan_fits.R`, and `results/group_r2`
in `scripts/sim_group/plot_utils.R` (marked *Hardcoded DO NOT CHANGE*) — so
Snakemake's working directory must be the repository root:

```bash
snakemake -s sim/Snakefile --cores 4 all
```

Every path in `config.yaml` is root-relative to match. The one exception is the
`script:` directives inside the Snakefile, which Snakemake always resolves
relative to the Snakefile itself; that is what the `SCRIPTS = "R/"` constant is
for. Both wrapper scripts `cd` to the root themselves.

## Which config is used (important)

Two mechanisms read the configuration, and they must agree:

- the **Snakefile** uses `--configfile` (default `sim/config.yaml`) to build the DAG;
- the **R scripts** re-read the YAML themselves via
  `yaml::read_yaml(Sys.getenv("SIM_CONFIG", "sim/config.yaml"))`, because
  `snakemake@config` flattens nested list-of-specs structures and would destroy
  the `simulations:`/`models:` nesting.

So when you point `--configfile` at a different file, export `SIM_CONFIG` to the
same path. `sim/smoketest.sh` and `sim/run_snakemake.sh` both do this for you.

One more YAML trap: the sample-size key is written `"n":`, quoted. R's `yaml`
package follows YAML 1.1 and parses a bare `n` key as the boolean `false`;
PyYAML does not, so leaving it unquoted breaks only the R half of the pipeline,
and silently. Keep the quotes.

## Quick start (local)

```bash
# minimal end-to-end run: 2 conditions x 3 models x 1 rep, 100/100 iterations
bash sim/smoketest.sh
```

```bash
# see what the full study would do, without running it
snakemake -s sim/Snakefile --cores 4 -n all
```

```bash
# run the full study locally
snakemake -s sim/Snakefile --cores 8 all
```

## Running on the cluster

1. Create the environment once, from the repository root:

   ```bash
   mamba env create -f sim/create_py_env/env.yml -p ./sim/env
   ```

2. Submit the driver job:

   ```bash
   sbatch sim/run_snakemake.sh
   ```

`run_snakemake.sh` runs as one long-lived job that submits the per-rule jobs via
`sim/slurm_profile/`, so its `--time` must exceed the whole workflow's wall time.
It loads the `cmdstan` module **last**, so the module CmdStan overrides the one
conda's `r-cmdstanr` bundles, and deliberately does not `module load r` (that
would shadow the conda R and its packages).

## Configuration

### Top-level (`config.yaml`)

| Field | Meaning |
|:--|:--|
| `paths.*` | output prefixes, all relative to the repository root, trailing slash included |
| `seed` | base seed; see *Seeding* below |
| `sim_reps` | replications per condition |
| `batch_size` | **reps per fit job** — see *Batching* |
| `resources.fit_threads` | `threads:` for `fit_model` |

### MCMC (`mcmc:`)

`nchains`, `iter_warmup`, `iter_sample`, `adapt_delta`, `prior_only` — passed
straight through to `run_fit()` and on to `cmdstanr`'s `$sample()`.

### Summary quantities (`smqoi:`)

`voi` (variables of interest), `moi` (metrics: mean, sd, rhat, ess_bulk, …) and
`probsoi` (quantiles) — handed to `fit_summary()`.

### Simulations (`simulations:`)

One entry per condition, listed explicitly so that Python and R agree on ids
without either side re-deriving the grid. Fields map onto the columns
`boss0_dgp()` reads:

| Field | Meaning |
|:--|:--|
| `id` | condition number; the `cond_{id}` output wildcard |
| `dgp` | dispatches `get(paste0(dgp, "_dgp"))` — `boss0` for the paper |
| `n`, `ntest`, `p` | training size, test size, number of coefficients |
| `Gs` | number of groups (the paper uses groups of 5, so `Gs = p / 5`) |
| `rho_in`, `rho_out` | within- and between-group correlation of `X` |
| `type` | coefficient pattern: `con`, `dist`, `rcon`, `rdist`, `rcoef` |
| `R2` | target R², which calibrates the noise scale |
| `nu`, `alpha`, `gencoef_function`, `proj_pred_flag` | carried through for compatibility |

The shipped grid is the paper's Section 3.2.1 design: `n = 200`, `p ∈ {100, 500}`
in groups of `pg = 10` (so `G = p/10`), `rho_in = 0.8`, `rho_out = 0.2`, all five
coefficient types crossed with `R2 ∈ {0.25, 0.8}` — 20 conditions. **ids 1–10 are
the `p = 100` block** (Figures 6–9, 12) and **ids 11–20 the `p = 500` block**
(Figures 10, 13–16). Comment entries out rather than deleting them, so ids stay
stable.

### Models (`models:`)

| Field | Meaning |
|:--|:--|
| `id` | the `{model_id}` output wildcard |
| `label` | pretty name for tables and plots |
| `mcmc_name` | selects `get_<mcmc_name>_fit_params()` and `<mcmc_name>_fit_params()` |
| `fit` | selects `<fit>fit()` in `scripts/aux_functions/stan_fits.R` |
| `stan_model` | the `.stan` file under `stan/models/` |
| `extra_params` | fixed prior hyperparameters |
| `derived` | hyperparameters computed per condition (see below) |

The eleven shipped models are the six prior configurations of Section 3.2.2, each
grouped and nongrouped (`R2-c` and `R2-d` share one nongrouped baseline):

| Paper label | nongrouped | grouped | Hyperparameters |
|:--|:--|:--|:--|
| `R2-c` | `D2new` | `D2new1g` | (µ_R2, ν_R2) = (1/3, 3), aG = 1, cg = 0.5 |
| `R2-d` | `D2new` | `D2new2g` | (µ_R2, ν_R2) = (1/3, 3), aG = 0.5, cg = 1 |
| `R2-0.1` | `D2new3` | `D2new3g` | aG = 0.1, cg = 0.5, a2 = 0.5 |
| `R2-0.5` | `D2new4` | `D2new4g` | aG = 0.5, cg = 0.5, a2 = 0.5 |
| `R2-1.0` | `D2new5` | `D2new5g` | aG = 1.0, cg = 0.5, a2 = 0.5 |
| `R2-u` | `D2unif` | `D2unifg` | a1 = a2 = 1, aG = cg = 1 |

The beta-prime, GIGG and horseshoe models appear commented out: they are not in
any Section 3 figure (Section 2.2 explains why GIGG is not compared).

**`derived:` blocks.** For `R2-0.1`/`R2-0.5`/`R2-1.0` the paper sets the R2 prior
automatically from the group-level concentration, `a1 = G · aG` with `a2 = 0.5`,
so (µ_R2, ν_R2) depend on the number of groups and differ between the `p = 100`
and `p = 500` blocks. The engine takes `R2_mean`/`R2_prec` as fixed numbers, so
`resolve_extra_params()` in [sim/R/helpers.R](R/helpers.R) computes them per
condition before the spec reaches the engine. It also fills the Dirichlet
concentrations: `api = aG` for the nongrouped model, `(api_groups, api_coefs) =
(aG, cg)` for its grouped counterpart. Models with fixed hyperparameters use
`extra_params:` and are passed through untouched.

The same function handles one non-R2 case: a beta prime whose shapes follow the
sample size, `derived: {a_from_n: true, b_from_n: true}` → `a = b = 1/n`. Either
shape can instead be pinned to a number (`{a_from_n: true, b: 0.5}`). This exists
so a beta prime can be matched to a GIGG that sets its own shapes from `n` — see
[Extra contrast sets](#extra-contrast-sets-contrast_sets).

### Contrasts (`contrasts:`)

Every Section 3 figure plots **ΔQ = Q(M_G) − Q(M)**, a grouped model minus its
nongrouped counterpart. Each entry is one violin on the figures' x-axis, in the
order listed:

```yaml
contrasts:
  - {label: "R2-c", grouped: "D2new1g", nongrouped: "D2new"}
```

ΔELPD > 0 and ΔRMSE < 0 favour the grouped model. This replaces the hardcoded
`diffs` list inside `create_difpreddf()` in `scripts/sim_group/plot_utils.R`, so
adding a prior to the study means adding one `models:` pair and one `contrasts:`
entry — no code change.

### Extra contrast sets (`contrast_sets:`)

A contrast set is a second, independent figure set: same four Δ figures plus ROC
curves, but between an arbitrary pair of models rather than a grouped/nongrouped
counterpart pair. Each set lands in its own subdirectory, so the Section 3
figures above keep their names and their styling.

```yaml
contrast_sets:
  comparators:
    title: "Beta prime and GIGG comparators"
    contrasts:
      - {label: "GIGG - BP", plus: "gigg", minus: "BP"}
```

`plus:`/`minus:` fix the direction, **ΔQ = Q(plus) − Q(minus)** (`grouped:`/
`nongrouped:` are accepted as synonyms). The configured set, `comparators`,
compares three GIGG parameterisations against the beta prime each one is matched
to, and then each grouped `R2-*` model against the GIGG calibrated to that same
implied R² prior — six violins side by side per panel:

| Contrast | ΔQ | Shapes |
| --- | --- | --- |
| `GIGG - BP` | GIGG − beta prime | a = b = 0.5 |
| `GIGG_nn - BP_nn` | GIGG − beta prime | a = b = 1/n |
| `GIGG_nh - BP_nh` | GIGG − beta prime | a = 1/n, b = 0.5 |
| `R2-0.1 - GIGG-0.1` | R2-0.1 (grouped) − GIGG-0.1 | calibrated, per block |
| `R2-0.5 - GIGG-0.5` | R2-0.5 (grouped) − GIGG-0.5 | calibrated, per block |
| `R2-1.0 - GIGG-1.0` | R2-1.0 (grouped) − GIGG-1.0 | calibrated, per block |

**Each calibrated GIGG is matched to its `R2-*` model on purpose.** `gigg01`,
`gigg05` and `gigg10` carry the `(a_g, b_g)` whose *implied* R² prior is closest
in 1D Wasserstein distance to the `Beta(G · aG, 0.5)` that the paired `R2-*`
model puts on R² directly, so the aG setting is held fixed down each pair and
only the variance decomposition differs. The values come from
[`scripts/sim_group/calibrate_gigg_r2.R`](../scripts/sim_group/calibrate_gigg_r2.R),
which prints the fits and writes an overlaid target-vs-GIGG figure plus a CSV of
the table.

Both the target and the GIGG's implied R² depend on the number of groups, so the
shapes are calibrated **per block** and resolved from the condition's `Gs`:

| Model | G = 10 (p = 100) | G = 50 (p = 500) |
| --- | --- | --- |
| `gigg01` | a_g = 0.363, b_g = 10 | a_g = 0.488, b_g = 3.826 |
| `gigg05` | a_g = 0.5, b_g = 1.394 | a_g = 0.051, b_g = 0.393 |
| `gigg10` | a_g = 0.5, b_g = 0.714 | a_g = 0.029, b_g = 0.201 |

```yaml
  - id: "gigg01"
    mcmc_name: "gigg"
    derived:
      by_G:
        10: {ag: 0.363, bg: 10}
        50: {ag: 0.488, bg: 3.826}
```

One model id per calibration target, rather than separate ids per block, because
a contrast set's `contrasts:` list is shared by every (n, p) block — the pairing
cannot be varied there. Adding a condition with a new `Gs` therefore means
calibrating that design first (`--G=<Gs>`); `resolve_extra_params()` stops with
an error naming the missing one instead of silently reusing another block's
shapes.

Two caveats on the numbers. At G = 10 the two larger targets sit **on** the
`a_g ≤ 0.5` bound (the constraint that keeps the pole at zero), and those fits
are over-dispersed relative to the target in the lower tail. At G = 50 nothing is
on a bound, but `Beta(50, 0.5)` is itself near-degenerate (mean 0.99) and the
fitted GIGG matches it by concentrating at 1 harder still — the small W₁ there
reflects both priors sitting on the boundary, not agreement in shape.

**Each beta prime is matched to its GIGG on purpose.** GIGG's two stages multiply
to `gamma_g · lambda_gj ~ BetaPrime(a_g, b_g)`
([gigg.stan](../stan/models/gigg.stan)), which is exactly the coefficient scale of
the beta prime, `V ~ Beta(a, b)`, `lambda² = V/(1−V)`. With `(a, b) = (a_g, b_g)`
the first three contrasts differ **only** in the group stage — the same
grouped-vs-nongrouped reading as the Section 3 contrasts. Two residual
differences remain and cannot be removed by hyperparameters: GIGG carries a
global `tau2 ~ half-t₁(0, σ)` that the beta prime has no counterpart for, and its
group factor is shared within a group by construction.

The 1/n shapes cannot be written down as fixed numbers, since n varies by
condition. GIGG resolves them inside the engine (`flag_ag`/`flag_bg` in
`get_gigg_fit_params()`); `betaprime_nn`/`betaprime_nh` use a `derived:` block
that `resolve_extra_params()` resolves per condition instead:

```yaml
  - id: "betaprime_nh"
    mcmc_name: "betaprime"
    derived: {a_from_n: true, b: 0.5}   # a = 1/n, b = 0.5
```

These priors can sample badly, which is what
[sim/R/plot_contrast_set.R](R/plot_contrast_set.R) is built around and what makes
it a separate script from `plot_results.R`:

- **every** quantity is drawn on the asinh scale (linear near zero, log-like in
  the tails), so a diverged fit compresses instead of flattening the panel;
- nothing is dropped for being extreme — the Section 3 figures cut at
  `|Δ| ≥ bound`, these do not;
- violins are drawn at equal width (`scale = "width"`), so one long-tailed
  contrast cannot squash its neighbour;
- each panel is annotated `lost k/N · divergent d` — contrasts that could not be
  formed because a fit failed outright, and how many of the retained contrasts
  had divergent transitions in either model.

The ROC figure draws one curve per model in the set (not the grouped/nongrouped
linetype pairing), since a model can appear in several contrasts.

## Batching

`batch_size` is how many replications **one fit job** covers. A fit job handles
exactly one model and loops over its batch's reps in a single R process, so the
cluster gets fewer, longer jobs instead of many short ones.

- `batch_size: 1` — one job per (condition, model, rep). Maximum parallelism.
- `batch_size: sim_reps` — one job per (condition, model), covering all reps.
- Job count is `n_conditions × n_models × ceil(sim_reps / batch_size)`.

Because a result file is keyed on the model, **adding a model only creates new
files** — it never invalidates or re-runs the models already estimated. Deleting
one model's result re-runs only that model.

`sim/slurm_profile/config.yaml` adds a second lever: `group-components` bundles
several jobs of a rule into one SLURM submission.

Data generation is deliberately **not** batched this way: `generate_data` is a
single job that loops over every (condition, rep) in one R process, because
simulating a dataset is cheap next to submitting a job for it. It writes one file
per condition, holding all of that condition's reps.

Two consequences worth knowing:

- A missing or outdated dataset file re-runs the whole loop, not just that cell.
- A fit job reads its condition's **entire** dataset file to reach the reps of
  its batch. At `p = 500` a rep is ≈ 7 MB (`X`, `Xtest`, `covx`, `corx`), so with
  `sim_reps: 100` that file is ≈ 700 MB and `batch_size: 1` means re-reading it
  once per (model, rep). Raise `batch_size` to amortise that read — at
  `batch_size: sim_reps` each fit job reads the file exactly once.

## Seeding

Each cell is seeded independently, so any single (condition, model, rep) can be
re-run in isolation and reproduce:

- data: `seed + 1000 × cond_id + rep`
- sampler: `seed + 100000 × cond_id + 1000 × rep`

The original driver instead chained `sample()` draws off one global seed, so
results could only be reproduced by replaying the entire grid. Numbers from this
pipeline are therefore **not** bit-comparable with the historical array runs.

## Outputs

Two layouts are written. The per-model one is primary:

```text
sim/data/cond_{cond_id}.rds                               all reps of one condition, named by rep
sim/models/{stan_model}/compile.rds                       compile stamp
sim/results/cond_{cond_id}/{model_id}/batch_{batch}.rds   per-model results, named by rep
sim/summaries/performance.csv                             one row per (condition, model, rep)
sim/summaries/simulation_results.rds                      performance + full posterior summaries
results/group_r2/plots/{kind}-n_{n}_p_{p}.pdf             Section 3 figures
results/group_r2/plots/{set}/{kind}-n_{n}_p_{p}.pdf       one extra set per `contrast_sets:` entry
```

The second reproduces the layout the existing plotting scripts expect, so
`scripts/sim_group/plots_results_sims.R` runs unchanged:

```text
results/group_r2/n_{n}_p_{p}/n_{n}_p_{p}_sim_conds.txt
results/group_r2/n_{n}_p_{p}/n_{n}_p_{p}_mcmc_lists.rds
results/group_r2/n_{n}_p_{p}/n_{n}_p_{p}_sim_setup.rds
results/group_r2/n_{n}_p_{p}/arrayid_{rep}_jobid_0_sim_{n}_p_{p}/…_{cond_id}.RDS
```

The replication number takes the place of the old SLURM array id and the job id
is fixed to `0`. `plot_utils.R` parses both back out of the file name with
regexes that cap them at 100, so **`sim_reps` ≤ 100 and the number of conditions
must be ≤ 100**.

To explore interactively, set `conditionsdf` in `plots_results_sims.R` to the
`(n, p)` you ran and run it as before.

## Figures

`plot_results` produces one figure set per `(n, p)` block — the same split the
paper uses — into `results/group_r2/plots/`:

| File | Paper figure (p = 100 / p = 500) | Contents |
|:--|:--|:--|
| `delta_elpd-n_{n}_p_{p}.pdf` | 6 / 10 | ΔELPD, asinh-transformed |
| `delta_rmse_all-n_{n}_p_{p}.pdf` | 7 / 13 | ΔRMSE, all coefficients |
| `delta_rmse_zero-n_{n}_p_{p}.pdf` | 8 / 14 | ΔRMSE, truly zero coefficients |
| `delta_rmse_nonzero-n_{n}_p_{p}.pdf` | 9 / 15 | ΔRMSE, truly nonzero coefficients |
| `roc-n_{n}_p_{p}.pdf` | 12 / 16 | ROC curves, grouped vs nongrouped |

Each Δ panel is a violin plus boxplot over replications, faceted by coefficient
scenario (rows) and R² (columns), with a dashed line at zero. The ROC curves
sweep the credible interval across the symmetric quantile pairs in
`smqoi.probsoi` and mark grouped versions with dashed lines.

[sim/R/plot_results.R](R/plot_results.R) reuses `qoi_plot()`, `diff_qoi_plot()`,
`compute_roc_data()` and `save_plot()` from
`scripts/sim_group/plot_utils.R`, so the styling matches the interactive script;
it reads `sim/summaries/simulation_results.rds` rather than re-scanning the
legacy tree.

Two details worth knowing:

- **RMSE is the per-parameter version.** The figures use `rmse_bpp*`, i.e.
  `prmse_per_parameter()`, which is the paper's
  `RMSE = (1/p) Σᵢ sqrt((1/S) Σₛ (bᵢ⁽ˢ⁾ − bᵢ)²)` over the whole posterior — not
  the posterior-mean RMSE in `rmse_b*`.
- **Outlier bounds.** Each panel drops `|value| ≥ bound` before plotting (15 for
  asinh ΔELPD, 3 for ΔRMSE all/zero, 5 for nonzero), matching the interactive
  script; a few diverged fits would otherwise flatten every panel. The bounds are
  the `delta_figure()` calls at the end of `plot_results.R`.

`plot_contrast_set` adds one such set per `contrast_sets:` entry under
`results/group_r2/plots/<set>/`, with the same five file names. Those figures use
neither the outlier bounds nor the linear RMSE scale described above — see
[Extra contrast sets](#extra-contrast-sets-contrast_sets).

Regenerate figures alone, without refitting, with `snakemake -s sim/Snakefile
--cores 2 plot_all`; that covers both the Section 3 set and every contrast set.

## Targets

| Target | Runs |
|:--|:--|
| `all` (default) | everything: summaries, legacy files, sidecars and figures |
| `compile_all` | Stan compilation only |
| `generate_data_all` | data generation only |
| `fit_all` | all fits, no aggregation |
| `legacy_all` | legacy files and sidecars |
| `plot_all` | all figures, Section 3 plus every contrast set (re-uses existing fits) |

## Adding simulations, models, or DGPs

- **New condition** — append an entry to `simulations:` with the next free `id`.
  Nothing already computed is invalidated.
- **New model** — append an entry to `models:` with a unique `id`, the
  `mcmc_name`/`fit` pair the engine dispatches on, and the `stan_model` file
  name. Only the new model's jobs are added. To have it appear in the figures,
  add its grouped/nongrouped pair to `contrasts:` as well.
- **New DGP** — add `<name>_dgp(params)` to `scripts/aux_functions/dgp_functions.R`
  returning the fields `boss0_dgp()` returns (`y`, `X`, `ytest`, `Xtest`,
  `real_theta`, `mu_tilde`, `log_lik`, `mu_tilde_test`, `log_lik_test`,
  `groups_n`, `group_ps`, …), then set `dgp: "<name>"` on a condition.
  `make_dgp()` dispatches on the name; no pipeline change is needed.

## Notes

- The engine files in `scripts/aux_functions/` (`dgp_functions.R`,
  `coef_functions.R`, `cov_functions.R`, `stan_fits.R`, `fit_params.R`,
  `fit_params_data.R`, `R2_alpha_gen.R`, `compile_stan_models.R`) and
  `scripts/sim_group/fit_params_data_lists.R` were vendored from the
  `ShrinkageLab3` working repo, which is where the simulations used to run.
  They are unmodified; the pipeline calls into them.
- Compile stamps are keyed on the Stan **file**, not the model id — three models
  share `R2D2.stan` and five share `R2D2_grouped.stan`, so a per-model compile
  rule would race on the same executable.
- A fit that fails is stored as `NULL` for that rep rather than aborting the job,
  which is exactly what the old `cond_sim()` did and what the plotting code
  already guards against. `sim/summaries/performance.csv` flags them in a
  `failed` column.
- Deleting an intermediate file (say one model's batch result) will not by itself
  trigger a rebuild under the `all` target, because Snakemake only rebuilds what
  a requested target needs and the downstream files are still up to date. Ask for
  `fit_all`, or use `--forcerun`, to regenerate it.
- `process_results.R` keeps only the `b_Intercept`, `beta[...]` and `sigma` rows
  of each posterior summary. The dropped `mu_tilde`/`log_lik` rows are one per
  observation, are used by nothing downstream, and would add `n + 2·ntest` rows
  per fit to `simulation_results.rds`.
- **The `con` and `dist` coefficient patterns in the code do not match the
  paper's text.** `generate_beta_boss()` in
  `scripts/aux_functions/coef_functions.R` sets the first coefficient of each
  group to `5.125` for `con` (Section 3.2.1 says `b_g1 = 2`) and all ten
  coefficients of the first group to `0.5` for `dist` (the paper says `0.5` for
  the first five and `1` for the next five). The random variants `rcon`, `rdist`
  and `rcoef` do match. The pipeline calls the vendored DGP unchanged, so the
  figures reflect the code as written — worth reconciling before the camera-ready
  version.
