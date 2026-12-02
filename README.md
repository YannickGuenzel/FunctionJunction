# FunctionJunction
A collection of useful MATLAB functions.

## Available functions

### `tc_lowpass`

Applies a first-order low-pass filter along any dimension of a floating-point array, preserving its shape.

```matlab
filtered = tc_lowpass(data, tau, dimension);

% Filter over time in an X-by-Y-by-Z-by-time array
filteredMovie = tc_lowpass(movie, 10, 4);
```

`tau` must be a scalar >= 1; larger values give stronger smoothing. If `dimension` is omitted, filtering uses the first nonsingleton dimension.

### `readPrairieViewTimes`

Extracts per-frame relative and absolute timestamps, in seconds, from PrairieView acquisition XML files.

```matlab
[relativeTime, absoluteTime] = readPrairieViewTimes('recording.xml');
```

For multiple cycles, each output is a planes-by-cycles matrix. For a single cycle, each output is a 1-by-N vector of frame timestamps. Assumes ordered cycles and frames, with equal plane counts across cycles. TIFF files are not required.

### `violinplot_advanced`

Plots a single violin (kernel density estimate via `ksdensity`) of a data vector at a given position, with optional mean/median markers and separately drawn outliers (1.5 x IQR).

```matlab
violinplot_advanced(data, pos, width, properties);

% Two violins side by side
hold on
violinplot_advanced(groupA, 1, 0.8);
props.FillViolin = 1; props.FaceCol = 'b'; props.AvgType = 'median';
violinplot_advanced(groupB, 2, 0.8, props);
```

`pos` is the x-position (vertical) or y-position (horizontal). `properties` is an optional struct; any field not set uses its default (e.g. `Orientation`, `AvgType`, `EdgeCol`, `FillViolin`, `FaceCol`, `SeparateOutliers`). See the function header for the full list. NaNs are ignored. Plots into the current axes, so use `hold on` for multiple violins.

### `beeswarmplot_advanced`

Plots the individual data points of a vector as a beeswarm, with random jitter scaled by the local data density.

```matlab
beeswarmplot_advanced(data, pos, width, properties);

% Overlay points on a violin
hold on
violinplot_advanced(data, 1, 0.8);
props.MarkerFaceColor = 'r'; props.MarkerSize = 3;
beeswarmplot_advanced(data, 1, 0.6, props);
```

`properties` is an optional struct with fields `Orientation`, `MarkerType`, `MarkerFaceColor`, `MarkerEdgeColor`, `MarkerSize`. NaNs are ignored. Jitter uses `rand`, so call `rng(...)` first for reproducible plots.

### `ColMapViridis`, `ColMapMagma`, `ColMapInferno`, `ColMapPlasma`

Return the matplotlib perceptually uniform colormaps as RGB matrices.

```matlab
cmap = ColMapViridis;       % 256-by-3
cmap = ColMapMagma(64);     % resampled to 64 colors

colormap(ColMapInferno(128));
```

Without an input, the full 256-color map is returned. With `m`, the map is interpolated to `m` colors.

### `elbowPoint`

Finds the elbow of a decreasing cost curve, e.g. to choose the number of clusters.

```matlab
[idx, d] = elbowPoint(x, y);

% Elbow of within-cluster scatter over k
k = 1:10;
[idx, d] = elbowPoint(k, wcss);
bestK = k(idx);
```

Both axes are min-max normalized; the elbow is the interior point furthest below the line connecting the first and last points. `idx` indexes the original input, `d` is that normalized distance. Returns NaN for fewer than three points, NaN/Inf values, constant axes, duplicate x-values, or no point below the line.

### `varianceRatioCriterion`

Computes the Calinski-Harabasz index (variance ratio criterion) of a clustering solution.

```matlab
[vrc, info] = varianceRatioCriterion(X, labels);

% Compare k-means solutions
labels = kmeans(X, 3);
vrc = varianceRatioCriterion(X, labels);
```

`X` is observations-by-features, `labels` holds numeric cluster IDs per observation. Larger values indicate better separated clusters. `info` contains `k`, `n`, between/within/total sum of squares and cluster counts. Returns NaN for k < 2, k >= n, or zero total scatter; Inf if within-cluster scatter is zero.

### `run_brms_glm`

Fits one or more Bayesian regression models in R with `brms` directly from a MATLAB table and returns summaries, fixed effects, diagnostics and optional adjusted predictions.

```matlab
results = run_brms_glm(Tbl, model_formulas, distribution, link, ...
    adjust_var, prior_from, comp_adjust_var, fit_rows, mcmc_settings, compute_loo);

% Logistic mixed model with adjusted predictions over x
r = run_brms_glm(T, "y ~ x + (1|subj)", "bernoulli", "logit", "x");

% Binomial model with trials() syntax
r = run_brms_glm(T, "y | trials(n) ~ x", "binomial", "logit");
```

Requires `Rscript` on the PATH; `brms` (and `loo` if requested) are installed automatically if missing, `cmdstanr` is used when available. Supported families: gaussian, bernoulli, binomial, poisson, gamma, negbinomial(1/2), von_mises. Optional inputs:

- `adjust_var`: one or two predictors to compute adjusted (marginal) predictions over.
- `prior_from`: a previous `results` struct (or fixef table) used as informative priors.
- `comp_adjust_var`: `true` for pairwise contrasts between adjusted grid cells.
- `fit_rows`: logical mask of rows used for fitting; model 1 then predicts all rows.
- `mcmc_settings`: struct with `chains`, `iter`, `warmup`, `adapt_delta`, `max_treedepth`, `threads`.
- `compute_loo`: `true` to run PSIS-LOO and `loo_compare` across models.

See the function header for all output fields.

### `run_mblogit_glm`

Fits one or more frequentist multinomial-logit (mixed) models in R with `mclogit::mblogit` from a MATLAB table, for unordered categorical responses.

```matlab
results = run_mblogit_glm(Tbl, model_formulas, adjust_var, comp_adjust_var, fit_rows, fit_settings);

% Three-choice behavior with subject random intercepts
r = run_mblogit_glm(T, "choice ~ stim + (1|subj)", "stim");

% Compare two models by AIC/BIC
s = struct('estimator', 'ML');
r = run_mblogit_glm(T, {"choice ~ stim + (1|subj)", "choice ~ stim*cond + (1|subj)"}, [], false, [], s);
```

Requires `Rscript` on the PATH; `mclogit` (>= 0.9) is installed automatically if missing. Returns fixed effects with Wald inference and odds ratios, joint Wald tests per term, random-effect (co)variances, convergence diagnostics, AIC/BIC comparison, and adjusted category probabilities over `adjust_var` (single formula only). `comp_adjust_var = true` adds FDR-corrected pairwise contrasts per response category. `fit_settings` controls e.g. `method` (PQL/MQL), `estimator` (ML/REML), `fixed_coding` (sum/treatment), `ref_level`, and optional whole-cluster bootstrap (`n_boot`, `boot_unit`, parallel workers, checkpointing). PQL/MQL estimates are approximate; see the function header for all settings, outputs and caveats.
