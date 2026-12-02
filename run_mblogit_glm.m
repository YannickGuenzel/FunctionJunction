function results = run_mblogit_glm(Tbl, model_formulas, adjust_var, comp_adjust_var, fit_rows, fit_settings)
%RUN_MBLOGIT_GLM Fit frequentist multinomial-logit (mixed) model(s) in R (mclogit::mblogit) from MATLAB.
%
% This wrapper writes the input table to CSV, generates an R script that fits one or more
% baseline-category multinomial logit models with mclogit::mblogit (random effects via
% PQL/MQL), and returns a MATLAB struct containing summaries, fixed effects (Wald inference),
% random-effect (co)variances, convergence diagnostics, AIC/BIC model comparison, and
% adjusted (marginally standardized) category probabilities over "adjust_var" predictors.
%
% Requirements
%   - R on PATH (callable as "Rscript")
%   - R package mclogit >= 0.9 (auto-installed if missing)
%   Extensions: joint Wald tests, sum coding by default, matched contrasts,
%   configurable FDR, and optional stratified whole-cluster bootstrap inference.
%
% Syntax
%   results = run_mblogit_glm(Tbl, model_formulas)
%   results = run_mblogit_glm(Tbl, model_formulas, adjust_var)
%   results = run_mblogit_glm(Tbl, model_formulas, adjust_var, comp_adjust_var)
%   results = run_mblogit_glm(Tbl, model_formulas, adjust_var, comp_adjust_var, fit_rows)
%   results = run_mblogit_glm(Tbl, model_formulas, adjust_var, comp_adjust_var, fit_rows, fit_settings)
%
% Inputs
%   Tbl
%     MATLAB table containing all variables referenced by the model formula(s).
%     Text variables (categorical/string/cellstr) become R factors; for categorical
%     variables the observed MATLAB category order is preserved. The first observed response
%     category is the default baseline. For fixed predictors, treatment coding uses the
%     first observed level; sum coding has no reference predictor level (last level implied).
%     Text values must not contain commas, double quotes or line breaks, or equal any
%     reserved missing token: "NA", "NaN", "<missing>", "<undefined>", or empty text.
%     For logical adjust variables, explicitly convert to categorical before calling.
%     Convert datetime/duration model variables to numeric or categorical explicitly.
%     Actual MATLAB missing strings/undefined categoricals are allowed and excluded
%     from fitting when used by a model. Text labels in results are returned as cellstr.
%
%   model_formulas
%     One or more formulas (char/string/cellstr) in lme4/brms style, e.g.
%       "choice ~ x1 + x2 + (1|subj)"     or     "choice ~ x + (x|subj) + (1|site)"
%     The response must be a single variable (treated as an unordered factor; numeric or
%     logical responses are converted). Random-effect terms must be top-level additive
%     "(expr | group)" terms; "group" must be a single variable (build nested/crossed IDs
%     as one variable). "||" is not supported (use fit_settings.catCov instead).
%     Multiple formulas must share the response and are fit on shared complete cases and
%     compared via AIC/BIC. REML mixed-model comparisons require identical fixed-effect
%     design matrices; comparisons with a fixed-only model are rejected under REML.
%
%   adjust_var (optional)
%     Empty, a single variable name, or a list of variable names (char/string/cellstr).
%     Only allowed with exactly one formula. Each variable must appear in the fixed part.
%     For model 1, category probabilities are averaged over the complete-case fitting data
%     while sweeping adjust_var(s) over a grid (marginal standardization), with random
%     effects set to zero (population level, i.e. "typical" group, not population-averaged):
%       - factor: all levels
%       - numeric: all unique values up to 100 points; otherwise 100 quantiles
%     The full grid must have <= 5,000 cells. Intervals come from parametric simulation
%     of the fixed effects, beta ~ MVN(beta_hat, vcov) (Krinsky-Robb), fit_settings.n_sim draws.
%
%   comp_adjust_var (optional)
%     Scalar logical (default false). If true (requires adjust vars), compute all selected
%     pairwise contrasts between adjusted grid cells, separately per response
%     category, on the probability scale: difference, simulation SE and percentile interval,
%     Wald z/p and configurable BH/BY q across selected rows (within each
%     pairwise_within level if specified, across all response categories in each family).
%     Category-specific families are not used by default; probabilities are compositional.
%     Written to m01/pairwise.csv and
%     returned as results.pairwise. Limited to 200,000 contrasts (cells*(cells-1)/2*categories).
%
%   fit_rows (optional)
%     Logical vector with one element per row of Tbl. Only rows marked true are used for
%     fitting. When explicitly provided, model 1 is then used to predict all rows of Tbl
%     (see results.predictions). If empty/omitted, all rows are used and no full-table
%     prediction is performed.
%
%   fit_settings (optional)
%     Struct overriding any of these controls (defaults in brackets):
%       method          'PQL' | 'MQL'                       ['PQL']  (random-effects models)
%       estimator       'ML'  | 'REML'                      ['ML']   (random-effects models)
%       catCov          'free' | 'diagonal' | 'single'      ['free'] covariance of random
%                       effects across response categories
%       maxit           max outer iterations                [100]
%       epsilon         convergence tolerance               [1e-8]
%       trace           print iteration log                 [false]
%       n_sim           simulation draws for adjusted CIs   [2000]   (>= 100)
%       seed            RNG seed for simulation             [1234]
%       alpha           1 - interval coverage               [0.05]
%       ref_level       baseline response category          [''] = first level
%       fixed_coding    'treatment' | 'sum'                    ['sum']
%       p_adjust        'BH' | 'BY'                             ['BY']
%       n_boot          whole-cluster bootstrap replicates     [0] (0 or >=99)
%       boot_unit       independent grouping variable          [''] (required if n_boot>0)
%       boot_strata     cellstr of between-unit strata          [{}] (empty = auto:
%                       all fixed categorical predictors constant within boot_unit)
%       boot_min_valid  minimum successful fraction             [0.95] (>=0.90)
%       boot_parallel   enable Windows-compatible PSOCK workers [false]
%       boot_workers    requested independent R workers         [4]
%       boot_checkpoint_every  draws per batch/checkpoint       [25]
%       boot_checkpoint_dir    persistent dedicated directory   [''] (disabled if empty)
%       boot_resume     reuse matching checkpoint batches       [false]
%                       Relative checkpoint paths are resolved against MATLAB pwd.
%                       Increasing n_boot or changing workers/batch size is allowed;
%                       decreasing below completed draws is rejected. Checkpoints from
%                       previous wrapper versions are not reusable after fit-code changes.
%                       Never share a
%                       directory across simultaneous runs. Stale lock: see Notes.
%       keep_temp       retain R outputs and fit objects        [false]
%       Bootstrap requires one model, sum coding, simple fixed predictors/interactions,
%       and any other random grouping variables nested within boot_unit. No crossed units.
%       Explicit strata must include every categorical between-unit fixed predictor.
%       Resampling preserves original stratum sizes, and duplicates get new group IDs.
%       pairwise_within  adjust variable held fixed       [''] (also FDR family)
%       pairwise_between binary factor required to differ [''] (A vs B); pairs are
%                       matched: all other adjust vars are held equal, so each
%                       contrast is (level 1 - level 2) of pairwise_between only
%       conditional_full  full-table predictions conditional on estimated random
%                       effects where all group levels were seen in fitting   [true]
%
% Output
%   results (struct) with fields:
%     .temp_dir        - temp folder used (empty if deleted on success)
%     .formulas        - cellstr of fitted formulas
%     .categories      - response categories (baseline first)
%     .adjust_vars     - cellstr of adjust vars used
%     .settings        - fit settings used
%     .r_output        - captured stdout/stderr from Rscript
%     .models(i)       - struct with .id, .formula, .categories, .summary_text,
%                        .fixef (table: term, category, predictor, Estimate, SE, z, p, lo, hi,
%                                OR, OR_lo, OR_hi; exponentiated coefficients),
%                        .coefficient_map (table: predictor, term, factor, level,
%                                weight, anchor_level; actual design-column factor
%                                weights relative to a nonzero anchor level),
%                        .omnibus (table: joint Wald chi-square tests by fixed term)
%                        .varcorr (table: random-effect SD on diagonal rows, correlations off),
%                        .diagnostics (table: converged, iterations, deviance, AIC, BIC,
%                                      vcov_min_eig, varcov_min_rel_eig, varcov_near_singular,
%                                      n_warnings, ...),
%                        .warnings (cellstr of R warnings raised during fitting)
%     .omnibus         - omnibus table of model 1 (convenience); pValue/p_wald are
%                        asymptotic, p_boot is centered cluster-bootstrap p (if requested)
%     .bootstrap       - table: requested/successful/failed draws, strata and status
%     .bootstrap_strata - cluster counts per resampling stratum
%     .bootstrap_failures - failure reasons and frequencies
%     .bootstrap_draws    - per-draw fit status, warning count and failure reason
%     .bootstrap          - also n_workers, n_boot_resumed, elapsed_sec, checkpoint_enabled
%     .model_compare   - table with deviance/AIC/BIC/delta/AIC weights (>= 2 models)
%     .adjusted_curve  - long table: adjust vars, category, estimate, se, lo, hi
%     .pairwise        - table of pairwise contrasts (if requested); p_wald/q_wald
%                        are approximate, p_boot/q_boot are cluster-bootstrap results.
%                        q_fdr = q_boot if requested, otherwise q_wald (exploratory).
%                        se_boot/lo_boot/hi_boot are pointwise percentile intervals/SE.
%                        Adjusted curve also includes se_boot/lo_boot/hi_boot.
%     .has_pairwise    - logical
%     .p_hat           - convenience: adjusted_curve.estimate (if available)
%     .CI_hat          - bootstrap percentile CI when requested, otherwise simulation CI
%     .CI_hat_wald     - original fixed-effect simulation CI
%     .CI_hat_boot     - cluster-bootstrap percentile CI (if requested)
%     .predictions     - full-table predictions from model 1 (if fit_rows provided):
%                        row, valid, conditional, prob (N x K, columns = .categories),
%                        predicted (categorical argmax)
%
% Examples
%   % Three-choice behavior with subject random intercepts
%   r = run_mblogit_glm(T, "choice ~ stim + (1|subj)", "stim");
%
%   % Two candidate models compared by approximate AIC, ML variance components
%   s = struct('estimator', 'ML', 'ref_level', '');
%   r = run_mblogit_glm(T, {"choice ~ stim + (1|subj)", "choice ~ stim*cond + (1|subj)"}, [], false, [], s);
%
% Notes
%   - PQL/MQL are approximate. Fixed-effect SEs, Wald p-values and variance components can
%     be biased with few observations per group or rare categories (PQL variance components
%     tend to be underestimated for binary-like data). AIC/BIC of random-effects fits use
%     an approximate deviance; compare random-effect structures with caution.
%   - Coefficients describe log-odds of each nonbaseline response category versus the
%     baseline response category. With sum coding, standard intercept-containing full
%     factorial models have an intercept equal to the unweighted mean of cell logits
%     at numeric predictors zero. Factor main effects are deviations from the equal-
%     level mean on the logit scale (other sum-coded factors averaged); the last level
%     is implied by the zero-sum constraint. Interactions are contrast components.
%     Predictor names such as stim1 refer to coding columns, not literal level names.
%     OR/OR_lo/OR_hi exponentiate coefficients/limits, not necessarily pairwise odds
%     ratios. The exponentiated intercept is baseline odds at the coded origin.
%     Under treatment coding, factor main effects are reference-level contrasts,
%     conditional on interacting predictors at their coded origin. No-intercept or
%     nonhierarchical formulas can use full indicator columns; inspect coefficient_map.
%     The map contains the relative design weight for each level of each factor in a
%     column's term, holding other model-frame entries fixed at a nonzero design row.
%     For each factor, weights are normalized to its first nonzero level (anchor_level).
%     This gives the usual +1/-1 sum contrast for standard factorial terms. Numeric-only
%     columns have blank factor/level fields. These are coding weights, not marginal effects.
%   - Joint Wald tests test all coefficients of a term across nonbaseline logits.
%     Use fixed_coding='sum' for equal-level factorial logit contrasts.
%   - Wald tests are asymptotic, not Satterthwaite F-tests. For mixed models,
%     Wald-only inference is exploratory. No automatic fallback if bootstrap fails.
%   - Bootstrap is a stratified pairs/cluster bootstrap, not a permutation test.
%     Full model refitted per draw; centered empirical tests preserve nuisance effects
%     without globally shuffling factor labels. Omnibus uses bootstrap covariance;
%     pairwise uses centered absolute probability differences. Approximate, not exact.
%   - Bootstrap conditions on observed standardization covariates; confidence limits
%     are pointwise percentile intervals. Failed draws counted as exceedances in p;
%     if too many fail, all bootstrap inference is withheld. Assess calibration for
%     the actual design; few independent units/stratum can invalidate approximation.
%   - Parallel bootstrap uses base R PSOCK workers and one L'Ecuyer-CMRG stream per draw.
%     The same seed reproduces resamples across serial/parallel runs, worker counts,
%     and extensions. The stream scheme differs from earlier wrapper versions.
%     Numerical fits may still differ slightly across machines/BLAS implementations.
%     Workers use best-effort single-thread BLAS/OpenMP limits; monitor available RAM.
%     No automatic serial fallback on worker/process failure. Committed batches remain.
%   - Checkpoints are immutable RDS batches in a persistent, dedicated directory,
%     bound to the fitting data, model, seed, code and software identity. The original
%     model is refitted on resume; only completed bootstrap draws are reused. Failed
%     draws are retained, not retried. A hard interruption may leave .bootstrap-lock;
%     remove ONLY that lock directory after verifying no previous R process is active.
%     Uncommitted batches are rerun; temporary worker logs follow keep_temp behavior.
%   - All random effects must be nested within independent boot_unit for resampling.
%     Repeated ROIs can be included as a globally unique nested random grouping ID.
%   - BY controls FDR under arbitrary dependence given valid p-values; BH is optional.
%   - Pairwise probabilities set random effects to zero; they are not integrated
%     over the random-effects distribution. Intervals are not multiplicity-adjusted.
%   - Adjusted-curve intervals ignore uncertainty in the variance components.
%   - On R errors, the temp folder is preserved and the full R output is included in the error.
%
% -------------------- Input defaults --------------------
if nargin < 2
    error('run_mblogit_glm requires Tbl and model_formulas.');
end
if nargin < 3, adjust_var = []; end
if nargin < 4, comp_adjust_var = false; end
if nargin < 5, fit_rows = []; end
if nargin < 6, fit_settings = []; end

if ~istable(Tbl)
    error('Tbl must be a MATLAB table.');
end
if height(Tbl) == 0
    error('Tbl is empty.');
end

fit_col = 'fit_row_mblogit__';
if ismember(fit_col, Tbl.Properties.VariableNames)
    error('Tbl must not contain a variable named "%s" (reserved).', fit_col);
end

% Full-table prediction is requested only when fit_rows is explicitly provided
predict_full_table = ~isempty(fit_rows);

% Normalize fitting-row mask
if isempty(fit_rows)
    fit_rows = true(height(Tbl), 1);
else
    if ~islogical(fit_rows) || ~isvector(fit_rows) || numel(fit_rows) ~= height(Tbl)
        error('fit_rows must be a logical vector with one element per row of Tbl.');
    end
    fit_rows = fit_rows(:);
end
if ~any(fit_rows)
    error('fit_rows does not contain any fitting observations.');
end

% Normalize comp_adjust_var
if isempty(comp_adjust_var), comp_adjust_var = false; end
if ~(islogical(comp_adjust_var) || isnumeric(comp_adjust_var)) || ~isscalar(comp_adjust_var) || ...
        ~(comp_adjust_var == 0 || comp_adjust_var == 1)
    error('comp_adjust_var must be a scalar logical (true/false) or 0/1.');
end
comp_adjust_var = logical(comp_adjust_var);

% Normalize and validate formulas
formulas = normalize_formulas(model_formulas);
if isempty(formulas)
    error('At least one model formula is required.');
end
for i = 1:numel(formulas)
    f = string(formulas{i});
    if count(f, "~") ~= 1
        error('Each formula must contain exactly one "~". Offending:\n%s', formulas{i});
    end
    rhs = strtrim(extractAfter(f, "~"));
    if rhs == ""
        error('Empty RHS in formula:\n%s', formulas{i});
    end
    if startsWith(rhs, "+") || endsWith(rhs, "+")
        error('Malformed RHS (leading/trailing "+") in formula:\n%s', formulas{i});
    end
    if ~isempty(regexp(rhs, '\+\s*\+', 'once'))
        error('Malformed RHS (consecutive "+") in formula:\n%s', formulas{i});
    end
    if contains(f, newline) || contains(f, char(13))
        error('Formulas must not contain line breaks:\n%s', formulas{i});
    end
end

% Normalize adjust vars
adjVars = normalize_adjust_vars(adjust_var);
if ~isempty(adjVars)
    if numel(formulas) ~= 1
        error('adjust_var is only allowed when exactly one formula is provided.');
    end
    for k = 1:numel(adjVars)
        if ~ismember(adjVars{k}, Tbl.Properties.VariableNames)
            error('adjust_var "%s" not found in Tbl.', adjVars{k});
        end
    end
    if numel(unique(adjVars)) ~= numel(adjVars)
        error('adjust_var contains duplicate variable names.');
    end
end
if comp_adjust_var
    if isempty(adjVars)
        error('comp_adjust_var=true requires non-empty adjust_var.');
    end
end

% ---------------------- Fit settings (edit defaults here) ----------------------
settings = default_fit_settings();
settings = apply_fit_settings(settings, fit_settings);
settings.predict_full_table = predict_full_table;

% Resolve the optional persistent checkpoint path before changing directories
if ~isempty(settings.boot_checkpoint_dir)
    if ~isempty(regexp(settings.boot_checkpoint_dir, '^[A-Za-z]:(?:$|[^\\/])', 'once'))
        error('Use an absolute or working-directory-relative bootstrap checkpoint path.');
    end
    if isempty(regexp(settings.boot_checkpoint_dir, '^([A-Za-z]:[\\/]|[\\/])', 'once'))
        settings.boot_checkpoint_dir = fullfile(pwd, settings.boot_checkpoint_dir);
    end
end

% Require explicit selection of the independent resampling unit
if settings.n_boot > 0
    assert(numel(formulas) == 1, 'Bootstrap requires exactly one model formula.');
    assert(strcmp(settings.fixed_coding, 'sum'), 'Bootstrap requires sum coding.');
    assert(~isempty(settings.boot_unit) && ismember(settings.boot_unit, Tbl.Properties.VariableNames), ...
        'Set fit_settings.boot_unit to the independent grouping variable.');
    assert(all(ismember(settings.boot_strata, Tbl.Properties.VariableNames)), ...
        'One or more bootstrap strata variables are absent from Tbl.');
end

% Validate the optional contrast restrictions against the adjusted grid
if ~isempty(settings.pairwise_within) || ~isempty(settings.pairwise_between)
    if ~comp_adjust_var
        error('Pairwise restrictions require comp_adjust_var=true.');
    end
    for v = {settings.pairwise_within, settings.pairwise_between}
        if ~isempty(v{1}) && ~ismember(v{1}, adjVars)
            error('Pairwise restriction "%s" must be included in adjust_var.', v{1});
        end
    end
    if ~isempty(settings.pairwise_within) && ...
            strcmp(settings.pairwise_within, settings.pairwise_between)
        error('pairwise_within and pairwise_between must differ.');
    end
end

% Adjusted-grid limits (edit here)
grid_cfg.max_grid_1d    = 100;
grid_cfg.max_grid_total = 5000;
grid_cfg.max_pairs      = 200000;

% -------------------- Temp folder behavior -----------------------------
keep_temp_on_success = settings.keep_temp;

% -------------------- Validate table contents --------------------------
vnames = Tbl.Properties.VariableNames;
isCat = false(size(vnames));
for i = 1:numel(vnames)
    x = Tbl.(vnames{i});
    if ischar(x)
        error('Variable "%s" is a char matrix; convert it to string or categorical.', vnames{i});
    end
    if size(x, 2) ~= 1
        error('Variable "%s" has %d columns; only single-column variables are supported.', vnames{i}, size(x, 2));
    end
    isCat(i) = iscategorical(x) || isstring(x) || iscellstr(x);
    if isCat(i)
        validate_text_values(vnames{i}, x);
    end
end
cat_names = vnames(isCat);

% -------------------- Setup temp dir -----------------------------------
temp_dir = tempname;
mkdir(temp_dir);
orig_dir = pwd;
cleanupObj = onCleanup(@() safe_cd(orig_dir)); %#ok<NASGU>

results = struct();
results.temp_dir = temp_dir;
results.formulas = formulas;
results.categories = {};
results.adjust_vars = adjVars(:);
results.settings = settings;
results.r_output = '';
results.models = struct('id', {}, 'formula', {}, 'categories', {}, 'summary_text', {}, ...
    'fixef', {}, 'coefficient_map', {}, 'omnibus', {}, 'varcorr', {}, 'diagnostics', {}, 'warnings', {});
results.omnibus = table();
results.bootstrap = table();
results.bootstrap_strata = table();
results.bootstrap_failures = table();
results.bootstrap_draws = table();
results.model_compare = table();
results.adjusted_curve = table();
results.pairwise = table();
results.has_pairwise = false;
results.p_hat = [];
results.CI_hat = [];
results.CI_hat_wald = [];
results.CI_hat_boot = [];
results.predictions = table();

success = false;

try
    % Write data.csv (with temporary fitting indicator)
    Tout = Tbl;
    Tout.(fit_col) = double(fit_rows);
    writetable(Tout, fullfile(temp_dir, 'data.csv'), 'WriteVariableNames', true, ...
        'Encoding', 'UTF-8');
    clear Tout

    write_lines(fullfile(temp_dir, 'formulas.txt'), formulas);
    write_lines(fullfile(temp_dir, 'categorical_vars.txt'), cellstr(string(cat_names(:))));
    write_factor_levels(temp_dir, Tbl);
    write_lines(fullfile(temp_dir, 'adjust_vars.txt'), adjVars);
    write_lines(fullfile(temp_dir, 'compute_pairwise.txt'), {char(string(double(comp_adjust_var)))});
    write_lines(fullfile(temp_dir, 'ref_level.txt'), {settings.ref_level});
    write_lines(fullfile(temp_dir, 'pairwise_within.txt'), {settings.pairwise_within});
    write_lines(fullfile(temp_dir, 'pairwise_between.txt'), {settings.pairwise_between});
    write_lines(fullfile(temp_dir, 'boot_unit.txt'), {settings.boot_unit});
    write_lines(fullfile(temp_dir, 'boot_strata.txt'), settings.boot_strata);
    write_lines(fullfile(temp_dir, 'boot_checkpoint_dir.txt'), {settings.boot_checkpoint_dir});

    % Ensure required R packages exist
    check_install_r_packages_matlab({'mclogit'}, {'0.9.0'});

    % Build and write R script
    r_script = build_r_script(settings, grid_cfg);
    r_path = fullfile(temp_dir, 'run_mblogit.R');
    fid = fopen(r_path, 'w');
    if fid < 0
        error('Could not create R script at %s', r_path);
    end
    fprintf(fid, '%s', r_script);
    fclose(fid);

    % Run R script
    cd(temp_dir);
    cmd = sprintf('Rscript "%s" 2>&1', r_path);
    [status, out] = system(cmd, '-echo');
    results.r_output = out;
    if status ~= 0
        error('Rscript failed. Temp dir preserved: %s\n\nOutput:\n%s', temp_dir, out);
    end

    % Parse per-model outputs
    for i = 1:numel(formulas)
        mid = sprintf('m%02d', i);
        mdir = fullfile(temp_dir, mid);

        mi = struct();
        mi.id = mid;
        mi.formula = formulas{i};
        mi.categories = read_lines_file(fullfile(mdir, 'categories.txt'));
        mi.summary_text = read_utf8_text(fullfile(mdir, 'summary.txt'));
        mi.fixef = read_csv_table(fullfile(mdir, 'fixef.csv'));
        mi.coefficient_map = read_csv_table(fullfile(mdir, 'coefficient_map.csv'));
        mi.omnibus = force_numeric_columns(read_csv_table(fullfile(mdir, 'omnibus.csv')), ...
            {'ChiSquare', 'DF', 'pValue', 'p_wald', 'BootWald', 'p_boot'});
        mi.varcorr = read_csv_table(fullfile(mdir, 'varcorr.csv'));
        mi.diagnostics = read_csv_table(fullfile(mdir, 'diagnostics.csv'));
        mi.warnings = read_lines_file(fullfile(mdir, 'warnings.txt'));

        if ~isempty(mi.diagnostics) && ismember('converged', mi.diagnostics.Properties.VariableNames) && ...
                mi.diagnostics.converged(1) ~= 1
            warning('run_mblogit_glm:notConverged', 'Model %s (%s) did not converge.', mid, mi.formula);
        end

        results.models(i) = mi;
    end
    results.categories = results.models(1).categories;
    results.omnibus = results.models(1).omnibus;
    results.bootstrap = read_csv_table(fullfile(temp_dir, 'm01', 'bootstrap.csv'));
    results.bootstrap_strata = read_csv_table(fullfile(temp_dir, 'm01', 'bootstrap_strata.csv'));
    results.bootstrap_failures = read_csv_table(fullfile(temp_dir, 'm01', 'bootstrap_failures.csv'));
    results.bootstrap_draws = read_csv_table(fullfile(temp_dir, 'm01', 'bootstrap_draws.csv'));
    if settings.n_boot > 0
        assert(~isempty(results.bootstrap), 'Bootstrap diagnostics missing.');
        if results.bootstrap.usable(1) ~= 1
            warning('run_mblogit_glm:bootstrapUnusable', ...
                'Bootstrap inference withheld. Inspect results.bootstrap and bootstrap_failures.');
        end
    elseif any(arrayfun(@(m) ~isempty(m.diagnostics) && m.diagnostics.has_random(1) == 1, results.models))
        warning('run_mblogit_glm:waldOnly', ...
            'Mixed-model Wald p-values are exploratory; use validated independent-unit resampling for inference.');
    end

    results.model_compare = read_csv_table(fullfile(temp_dir, 'model_compare.csv'));

    % Adjusted curve (model 1 only)
    if ~isempty(adjVars)
        results.adjusted_curve = force_numeric_columns( ...
            read_csv_table(fullfile(temp_dir, 'm01', 'adjusted_curve.csv'), ...
                intersect(adjVars, cat_names, 'stable')), ...
            {'se_boot', 'lo_boot', 'hi_boot'});
        if isempty(results.adjusted_curve)
            error('adjusted_curve.csv missing or empty.\n\nR output:\n%s', results.r_output);
        end
        results.p_hat = results.adjusted_curve.estimate;
        results.CI_hat_wald = [results.adjusted_curve.lo, results.adjusted_curve.hi];
        results.CI_hat = results.CI_hat_wald;
        if settings.n_boot > 0
            % Never fall back to the fixed-effect simulation intervals if bootstrap fails.
            assert(all(ismember({'lo_boot', 'hi_boot'}, results.adjusted_curve.Properties.VariableNames)), ...
                'Bootstrap confidence interval columns are missing.');
            % readtable may infer all-missing CSV columns as text; convert if necessary.
            lo_boot = results.adjusted_curve.lo_boot;
            hi_boot = results.adjusted_curve.hi_boot;
            if ~isnumeric(lo_boot), lo_boot = str2double(string(lo_boot)); end
            if ~isnumeric(hi_boot), hi_boot = str2double(string(hi_boot)); end
            results.CI_hat_boot = [lo_boot, hi_boot];
            results.CI_hat = results.CI_hat_boot;
        end

        if comp_adjust_var
            pw_path = fullfile(temp_dir, 'm01', 'pairwise.csv');
            adjCats = intersect(adjVars, cat_names, 'stable');
            pairLabels = [strcat(adjCats, '_i'), strcat(adjCats, '_j')];
            results.pairwise = force_numeric_columns(read_csv_table(pw_path, pairLabels), ...
                {'p_wald', 'q_wald', 'p_boot', 'q_boot', 'q_fdr', 'se_boot', 'lo_boot', 'hi_boot'});
            if isempty(results.pairwise)
                error('comp_adjust_var=true requested pairwise comparisons, but %s was not found or empty.\n\nR output:\n%s', ...
                    pw_path, results.r_output);
            end
            results.has_pairwise = true;
        end
    end

    % Full-table predictions from model 1
    if predict_full_table
        results.predictions = parse_full_predictions( ...
            fullfile(temp_dir, 'm01', 'full_predictions.csv'), results.categories, height(Tbl));
    end

    success = true;

catch ME
    safe_cd(orig_dir);
    rethrow(ME);
end

% Cleanup temp dir on success, unless user chose to keep
if success && ~keep_temp_on_success
    safe_cd(orig_dir);
    try
        rmdir(temp_dir, 's');
        results.temp_dir = '';
    catch ME
        warning('Could not delete temp_dir "%s": %s', temp_dir, ME.message);
    end
end

end

% -----------------------------------------------------------------

function s = default_fit_settings()
s.method           = 'PQL';
s.estimator        = 'ML';
s.catCov           = 'free';
s.maxit            = 100;
s.epsilon          = 1e-8;
s.trace            = false;
s.n_sim            = 2000;
s.seed             = 1234;
s.alpha            = 0.05;
s.ref_level        = '';
s.conditional_full = true;
s.fixed_coding     = 'sum';
s.p_adjust         = 'BY';
s.n_boot           = 0;
s.boot_unit        = '';
s.boot_strata      = {};
s.boot_min_valid   = 0.95;
s.boot_parallel    = false;
s.boot_workers     = 4;
s.boot_checkpoint_every = 25;
s.boot_checkpoint_dir = '';
s.boot_resume      = false;
s.keep_temp        = false;
s.pairwise_within  = '';
s.pairwise_between = '';
end

% -----------------------------------------------------------------

function s = apply_fit_settings(s, user)
if isempty(user)
    return;
end
if ~isstruct(user) || ~isscalar(user)
    error('fit_settings must be empty or a scalar struct.');
end
allowed = fieldnames(s);
supplied = fieldnames(user);
unknown = setdiff(supplied, allowed);
if ~isempty(unknown)
    error('Unknown fit_settings field(s): %s', strjoin(unknown, ', '));
end
for k = 1:numel(supplied)
    s.(supplied{k}) = user.(supplied{k});
end

s.method    = validate_enum(s.method, {'PQL', 'MQL'}, 'method', true);
s.estimator = validate_enum(s.estimator, {'ML', 'REML'}, 'estimator', true);
s.catCov    = validate_enum(s.catCov, {'free', 'diagonal', 'single'}, 'catCov', false);
s.fixed_coding = validate_enum(s.fixed_coding, {'treatment', 'sum'}, 'fixed_coding', false);
s.p_adjust = validate_enum(s.p_adjust, {'BH', 'BY'}, 'p_adjust', true);
s.boot_unit = validate_optional_name(s.boot_unit, 'boot_unit');
s.boot_strata = normalize_adjust_vars(s.boot_strata);
if numel(unique(s.boot_strata)) ~= numel(s.boot_strata)
    error('fit_settings.boot_strata contains duplicate names.');
end
if ~isnumeric(s.n_boot) || ~isscalar(s.n_boot) || ~isfinite(s.n_boot) || ...
        s.n_boot ~= fix(s.n_boot) || (s.n_boot ~= 0 && s.n_boot < 99)
    error('fit_settings.n_boot must be 0 or an integer >= 99.');
end
if ~isnumeric(s.boot_min_valid) || ~isscalar(s.boot_min_valid) || ...
        ~isfinite(s.boot_min_valid) || s.boot_min_valid < 0.90 || s.boot_min_valid > 1
    error('fit_settings.boot_min_valid must be in [0.90, 1].');
end
s.boot_parallel = validate_flag(s.boot_parallel, 'boot_parallel');
s.boot_resume = validate_flag(s.boot_resume, 'boot_resume');
s.boot_checkpoint_dir = validate_optional_name(s.boot_checkpoint_dir, 'boot_checkpoint_dir');
if ~is_pos_int(s.boot_workers) || s.boot_workers > 128
    error('fit_settings.boot_workers must be an integer in [1,128].');
end
if ~is_pos_int(s.boot_checkpoint_every) || s.boot_checkpoint_every > 2^31-1
    error('fit_settings.boot_checkpoint_every must be a positive integer <= 2^31-1.');
end
if s.boot_resume && isempty(s.boot_checkpoint_dir)
    error('fit_settings.boot_resume requires a persistent boot_checkpoint_dir.');
end
s.keep_temp = validate_flag(s.keep_temp, 'keep_temp');
s.pairwise_within = validate_optional_name(s.pairwise_within, 'pairwise_within');
s.pairwise_between = validate_optional_name(s.pairwise_between, 'pairwise_between');

if ~is_pos_int(s.maxit)
    error('fit_settings.maxit must be a positive integer.');
end
if ~isnumeric(s.epsilon) || ~isscalar(s.epsilon) || ~isfinite(s.epsilon) || s.epsilon <= 0
    error('fit_settings.epsilon must be a positive finite scalar.');
end
s.trace = validate_flag(s.trace, 'trace');
s.conditional_full = validate_flag(s.conditional_full, 'conditional_full');
if ~is_pos_int(s.n_sim) || s.n_sim < 100
    error('fit_settings.n_sim must be an integer >= 100.');
end
if ~isnumeric(s.seed) || ~isscalar(s.seed) || ~isfinite(s.seed) || s.seed ~= round(s.seed) || ...
        s.seed < 0 || s.seed > 2^31 - 1000
    error('fit_settings.seed must be a nonnegative integer < 2^31-1000.');
end
if ~isnumeric(s.alpha) || ~isscalar(s.alpha) || ~isfinite(s.alpha) || s.alpha <= 0 || s.alpha >= 1
    error('fit_settings.alpha must be in (0, 1).');
end
if s.n_sim * s.alpha / 2 < 10
    warning('run_mblogit_glm:fewTailDraws', ...
        'Only %.1f simulation draws per interval tail (n_sim*alpha/2); interval limits will be noisy.', ...
        s.n_sim * s.alpha / 2);
end

% ref_level: '' | char | string | numeric scalar
r = s.ref_level;
if isempty(r)
    r = '';
elseif isnumeric(r) && isscalar(r) && isfinite(r)
    r = sprintf('%.15g', r);
elseif (ischar(r) && isrow(r)) || (isstring(r) && isscalar(r) && ~ismissing(r))
    r = char(string(r));
else
    error('fit_settings.ref_level must be empty, a text scalar, or a numeric scalar.');
end
if any(r == newline) || any(r == char(13))
    error('fit_settings.ref_level must not contain line breaks.');
end
s.ref_level = r;
end

% -----------------------------------------------------------------

function v = validate_optional_name(v, name)
if isempty(v)
    v = '';
elseif (ischar(v) && isrow(v)) || (isstring(v) && isscalar(v) && ~ismissing(v))
    v = char(strtrim(string(v)));
    if any(v == newline) || any(v == char(13))
        error('fit_settings.%s must not contain line breaks.', name);
    end
else
    error('fit_settings.%s must be an empty or scalar variable name.', name);
end
end

% -----------------------------------------------------------------

function v = validate_enum(v, allowed, name, upper_case)
if ~((ischar(v) && isrow(v)) || (isstring(v) && isscalar(v)))
    error('fit_settings.%s must be one of: %s', name, strjoin(allowed, ', '));
end
v = strtrim(char(v));
if upper_case
    v = upper(v);
else
    v = lower(v);
end
if ~ismember(v, allowed)
    error('fit_settings.%s must be one of: %s', name, strjoin(allowed, ', '));
end
end

% -----------------------------------------------------------------

function tf = validate_flag(v, name)
if ~(islogical(v) || isnumeric(v)) || ~isscalar(v) || ~(v == 0 || v == 1)
    error('fit_settings.%s must be a scalar logical or 0/1.', name);
end
tf = logical(v);
end

% -----------------------------------------------------------------

function tf = is_pos_int(v)
tf = isnumeric(v) && isscalar(v) && isfinite(v) && v >= 1 && v == round(v);
end

% -----------------------------------------------------------------

function validate_text_values(name, x)
% R reads data.csv with a plain CSV parser; these values would be split or turned into NA.
if iscategorical(x)
    vals = string(categories(x));
elseif isstring(x)
    vals = x(~ismissing(x));
else
    vals = string(x);
end
vals = unique(vals(:));
bad = vals(contains(vals, [",", """", newline, string(char(13))]));
if ~isempty(bad)
    error('Variable "%s" contains values with commas, double quotes or line breaks (e.g. "%s"); recode them.', ...
        name, bad(1));
end
bad = vals(ismember(vals, ["NA", "NaN", "<missing>", "<undefined>", ""]));
if ~isempty(bad)
    error('Variable "%s" contains the value "%s", which R would read as missing; recode it.', name, bad(1));
end
end

% -----------------------------------------------------------------

function write_factor_levels(temp_dir, Tbl)
% One file per categorical variable: first line = variable name, then categories in order.
vnames = Tbl.Properties.VariableNames;
n = 0;
for i = 1:numel(vnames)
    x = Tbl.(vnames{i});
    if ~iscategorical(x)
        continue;
    end
    n = n + 1;
    lv = cellstr(categories(x));
    write_lines(fullfile(temp_dir, sprintf('factor_levels_%03d.txt', n)), [vnames(i); lv(:)]);
end
end

% -----------------------------------------------------------------

function safe_cd(p)
%SAFE_CD Avoid throwing if cd fails during cleanup
try
    if isfolder(p), cd(p); end
catch
end
end

% -----------------------------------------------------------------

function formulas = normalize_formulas(model_formulas)
if ischar(model_formulas) || isstring(model_formulas)
    formulas = cellstr(string(model_formulas));
    formulas = formulas(:);
elseif iscell(model_formulas)
    formulas = cell(numel(model_formulas), 1);
    for i = 1:numel(model_formulas)
        formulas{i} = char(string(model_formulas{i}));
    end
else
    error('model_formulas must be char, string, string array, or cell array.');
end
formulas = strtrim(formulas);
formulas = formulas(~cellfun(@isempty, formulas));
end

% -----------------------------------------------------------------

function adjVars = normalize_adjust_vars(adjust_var)
if isempty(adjust_var)
    adjVars = {};
    return;
end
if ischar(adjust_var) || isstring(adjust_var)
    s = strtrim(string(adjust_var));
    adjVars = cellstr(s(s ~= ""));
    adjVars = adjVars(:)';
    return;
end
if iscell(adjust_var)
    tmp = strings(numel(adjust_var), 1);
    for i = 1:numel(adjust_var)
        tmp(i) = strtrim(string(adjust_var{i}));
    end
    tmp = tmp(tmp ~= "");
    adjVars = cellstr(tmp)';
    return;
end
error('adjust_var must be empty, char, string, or cell array of names.');
end

% -----------------------------------------------------------------

function write_lines(path, lines)
fid = fopen(path, 'w', 'n', 'UTF-8');
if fid < 0, error('Could not open %s for writing', path); end
for i = 1:numel(lines)
    fprintf(fid, '%s\n', char(string(lines{i})));
end
fclose(fid);
end

% -----------------------------------------------------------------

function lines = read_lines_file(path)
lines = {};
if ~exist(path, 'file')
    return;
end
txt = read_utf8_text(path);
lines = regexp(txt, '\r?\n', 'split');
lines = lines(~cellfun(@isempty, lines));
lines = lines(:);
end

% -----------------------------------------------------------------

function txt = read_utf8_text(path)
% Read UTF-8 bytes explicitly, independent of the MATLAB/Windows locale.
fid = fopen(path, 'rb');
if fid < 0, error('Could not read %s.', path); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes = fread(fid, Inf, '*uint8');
txt = native2unicode(bytes(:)', 'UTF-8');
if ~isempty(txt) && txt(1) == char(65279), txt(1) = []; end
end

% -----------------------------------------------------------------

function T = read_csv_table(path, extraLabels)
% Use the known output schema rather than guessing types from CSV contents.
% In particular, quoted numeric-looking category labels remain literal text.
if nargin < 2, extraLabels = {}; end
T = table();
if ~exist(path, 'file') || numel(read_lines_file(path)) < 2
    return;
end
[~, kind] = fileparts(path);
opts = detectImportOptions(path, 'FileType', 'text', 'Delimiter', ',', ...
    'ReadVariableNames', true, 'Encoding', 'UTF-8', 'VariableNamingRule', 'preserve');
switch kind
    case 'fixef'
        labels = {'term','category','predictor'};
    case 'coefficient_map'
        labels = {'predictor','term','factor','level','anchor_level'};
    case 'omnibus'
        labels = {'term','status','inference','boot_status'};
    case 'varcorr'
        labels = {'group','term_1','term_2'};
    case 'diagnostics'
        labels = {'method','estimator'};
    case 'bootstrap'
        labels = {'boot_unit','boot_strata','p_adjust','status'};
    case 'bootstrap_strata'
        % R exports every stratum identity as text, even numeric strata.
        labels = setdiff(opts.VariableNames, {'stratum','n_units'}, 'stable');
    case {'bootstrap_failures','bootstrap_draws'}
        labels = {'reason'};
    case 'model_compare'
        labels = {'model','formula'};
    case 'adjusted_curve'
        labels = {'category','boot_status'};
    case 'pairwise'
        labels = {'category','label_i','label_j','inference','p_adjust','boot_status'};
    case 'full_predictions'
        labels = {};
    otherwise
        error('Unknown output CSV schema: %s.', kind);
end
labels = intersect(opts.VariableNames, [labels, extraLabels(:)'], 'stable');
numericNames = setdiff(opts.VariableNames, labels, 'stable');
if ~isempty(labels)
    opts = setvartype(opts, labels, 'char');
    opts = setvaropts(opts, labels, 'WhitespaceRule', 'preserve', 'TreatAsMissing', {});
end
if ~isempty(numericNames)
    opts = setvartype(opts, numericNames, 'double');
end
T = readtable(path, opts);
end

% -----------------------------------------------------------------

function T = force_numeric_columns(T, names)
% Convert known numeric output fields that CSV import inferred as text (all NA).
for i = 1:numel(names)
    v = names{i};
    if ismember(v, T.Properties.VariableNames) && ~isnumeric(T.(v))
        T.(v) = str2double(string(T.(v)));
    end
end
end

% -----------------------------------------------------------------

function P = parse_full_predictions(path, cats, n_rows)
T = read_csv_table(path);
if isempty(T)
    error('full_predictions.csv missing or empty at %s.', path);
end
if height(T) ~= n_rows
    error('Number of full-table predictions (%d) does not match number of input rows (%d).', height(T), n_rows);
end
K = numel(cats);
pcols = arrayfun(@(k) sprintf('p_%d', k), 1:K, 'UniformOutput', false);
if ~all(ismember(pcols, T.Properties.VariableNames))
    error('full_predictions.csv does not contain one probability column per category.');
end
prob = T{:, pcols};
[~, imax] = max(prob, [], 2);
pred = strings(n_rows, 1);
ok = all(isfinite(prob), 2);
pred(ok) = string(cats(imax(ok)));
pred(~ok) = missing;
P = table(T.row, logical(T.valid), logical(T.conditional), prob, ...
    categorical(pred, string(cats)), ...
    'VariableNames', {'row', 'valid', 'conditional', 'prob', 'predicted'});
end

% -----------------------------------------------------------------

function check_install_r_packages_matlab(pkgs, min_versions)
checkFile = [tempname, '_check_pkgs.R'];
fid = fopen(checkFile, 'w');
if fid < 0, error('Failed to create temp R script for package check.'); end

q = @(c) strjoin(cellfun(@(s) ['"', s, '"'], c, 'UniformOutput', false), ', ');
fprintf(fid, 'pkgs <- c(%s)\n', q(pkgs));
fprintf(fid, 'minv <- c(%s)\n', q(min_versions));
fprintf(fid, 'missing <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]\n');
fprintf(fid, 'if (length(missing) > 0) {\n');
fprintf(fid, '  cat("MISSING:", paste(missing, collapse=", "), "\\n")\n');
fprintf(fid, '  options(repos=c(CRAN="https://cloud.r-project.org"))\n');
fprintf(fid, '  install.packages(missing, dependencies=TRUE)\n');
fprintf(fid, '  still_missing <- missing[!sapply(missing, requireNamespace, quietly=TRUE)]\n');
fprintf(fid, '  if (length(still_missing) > 0) stop(paste("FAILED_INSTALL:", paste(still_missing, collapse=", ")))\n');
fprintf(fid, '}\n');
fprintf(fid, 'for (i in seq_along(pkgs)) {\n');
fprintf(fid, '  v <- utils::packageVersion(pkgs[i])\n');
fprintf(fid, '  if (v < minv[i]) stop(paste0(pkgs[i], " >= ", minv[i], " required; installed: ", v))\n');
fprintf(fid, '}\n');
fprintf(fid, 'cat("ALL_INSTALLED")\n');
fclose(fid);

[st, out] = system(sprintf('Rscript "%s" 2>&1', checkFile));
if exist(checkFile, 'file'), delete(checkFile); end
if st ~= 0
    error('Failed to check/install required R packages. Output:\n%s', out);
end
end

% -----------------------------------------------------------------

function r = build_r_script(s, grid_cfg)
% R script generator using token replacement and real newlines.
% Avoids MATLAB sprintf on R code, so "%in%" is safe.

nl = newline;
tf = {'FALSE', 'TRUE'};

lines = {
    'suppressPackageStartupMessages(library(mclogit))'
    'options(warn = 1)'
    ''
    '# ---------------------------------------------------------------- inputs'
    'read_txt <- function(path) {'
    '  if (!file.exists(path)) return(character(0))'
    '  x <- trimws(readLines(path, warn = FALSE, encoding = "UTF-8"))'
    '  x[nzchar(x)]'
    '}'
    ''
    'cat_vars <- read_txt("categorical_vars.txt")'
    ''
    '# Read categorical columns as character so that labels such as "01" survive'
    'hdr <- names(read.csv("data.csv", nrows = 1, check.names = FALSE, fileEncoding = "UTF-8"))'
    'cc <- NA'
    'cat_in_hdr <- intersect(cat_vars, hdr)'
    'if (length(cat_in_hdr) > 0) cc <- setNames(rep("character", length(cat_in_hdr)), cat_in_hdr)'
    ''
    '# Important: treat MATLAB-missing serialized strings as NA'
    'data <- read.csv("data.csv", check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8",'
    '                 colClasses = cc,'
    '                 na.strings = c("NA","NaN","<missing>","<undefined>",""))'
    'for (v in cat_vars) if (v %in% names(data)) data[[v]] <- as.factor(data[[v]])'
    ''
    '# MATLAB categorical variables: restore the MATLAB category order'
    'for (lf in sort(list.files(".", pattern = "^factor_levels_[0-9]+[.]txt$"))) {'
    '  x <- sub("\r$", "", readLines(lf, warn = FALSE, encoding = "UTF-8"))'
    '  if (length(x) < 1) next'
    '  v <- x[1]'
    '  lv <- x[-1]'
    '  lv <- lv[nzchar(lv)]'
    '  if (!(v %in% names(data))) next'
    '  vals <- as.character(data[[v]])'
    '  extra <- setdiff(unique(vals[!is.na(vals)]), lv)'
    '  if (length(extra) > 0) stop(paste0("Values of ", v, " not among its MATLAB categories: ", paste(extra, collapse = ", ")))'
    '  data[[v]] <- factor(vals, levels = lv)'
    '}'
    ''
    'formulas <- read_txt("formulas.txt")'
    'if (length(formulas) == 0) stop("No formulas provided")'
    'adj_vars <- read_txt("adjust_vars.txt")'
    'compute_pairwise <- identical(read_txt("compute_pairwise.txt")[1], "1")'
    'ref_level <- readLines("ref_level.txt", warn = FALSE, encoding = "UTF-8")'
    'ref_level <- if (length(ref_level) > 0) ref_level[1] else ""'
    'pair_within <- read_txt("pairwise_within.txt")'
    'pair_between <- read_txt("pairwise_between.txt")'
    'fixed_coding <- "__FIXEDCODING__"'
    'p_adjust <- "__PADJUST__"'
    'n_boot <- __NBOOT__'
    'boot_min_valid <- __BOOTMINVALID__'
    'boot_parallel <- __BOOTPARALLEL__'
    'boot_workers <- __BOOTWORKERS__'
    'boot_checkpoint_every <- __BOOTCHECKPOINTEVERY__'
    'boot_checkpoint_dir <- read_txt("boot_checkpoint_dir.txt")'
    'boot_resume <- __BOOTRESUME__'
    'boot_unit <- read_txt("boot_unit.txt")'
    'boot_strata <- read_txt("boot_strata.txt")'
    'options(contrasts = c(if (fixed_coding == "sum") "contr.sum" else "contr.treatment", "contr.poly"))'
    ''
    '# ---------------------------------------------------------------- settings'
    'method <- "__METHOD__"'
    'estimator <- "__ESTIMATOR__"'
    'cat_cov <- "__CATCOV__"'
    'ctrl_maxit <- __MAXIT__'
    'ctrl_eps <- __EPSILON__'
    'ctrl_trace <- __TRACE__'
    'n_sim <- __NSIM__'
    'seed <- __SEED__'
    'alpha <- __ALPHA__'
    'predict_full_table <- __PREDICTFULL__'
    'conditional_full <- __CONDFULL__'
    'max_grid_1d <- __MAXGRID1D__'
    'max_grid_total <- __MAXGRIDTOTAL__'
    'max_pairs <- __MAXPAIRS__'
    'sim_chunk_elems <- 2e7'
    'pred_chunk <- 5000'
    ''
    'nz <- function(x, alt = NA) if (is.null(x) || length(x) == 0) alt else x'
    ''
    '# ---------------------------------------------------------------- formula parsing'
    '# Split top-level "(expr | group)" terms from the fixed part (lme4/brms-style input)'
    'split_bars <- function(rhs) {'
    '  bars <- list()'
    '  walk <- function(e) {'
    '    if (is.call(e) && identical(e[[1]], as.name("("))) {'
    '      inner <- e[[2]]'
    '      if (is.call(inner) && (identical(inner[[1]], as.name("|")) || identical(inner[[1]], as.name("||")))) {'
    '        bars[[length(bars) + 1]] <<- inner'
    '        return(NULL)'
    '      }'
    '      return(e)'
    '    }'
    '    if (is.call(e) && (identical(e[[1]], as.name("+")) || identical(e[[1]], as.name("-")))) {'
    '      op <- e[[1]]'
    '      if (length(e) == 2) {'
    '        r <- walk(e[[2]])'
    '        if (is.null(r)) return(NULL)'
    '        return(as.call(list(op, r)))'
    '      }'
    '      l <- walk(e[[2]])'
    '      r <- walk(e[[3]])'
    '      if (identical(op, as.name("+"))) {'
    '        if (is.null(l)) return(r)'
    '        if (is.null(r)) return(l)'
    '        return(call("+", l, r))'
    '      }'
    '      if (is.null(l)) l <- 1'
    '      if (is.null(r)) return(l)'
    '      return(call("-", l, r))'
    '    }'
    '    e'
    '  }'
    '  fixed <- walk(rhs)'
    '  list(fixed = fixed, bars = bars)'
    '}'
    ''
    'parse_model_formula <- function(fstr) {'
    '  fml <- as.formula(fstr, env = globalenv())'
    '  if (length(fml) != 3) stop(paste("Formula must have a response:", fstr))'
    '  lhs <- fml[[2]]'
    '  if (!is.name(lhs)) stop(paste("Response must be a single variable name (matrix/cbind responses are not supported):", fstr))'
    '  sb <- split_bars(fml[[3]])'
    '  fixed_rhs <- if (is.null(sb$fixed)) 1 else sb$fixed'
    '  if (any(c("|", "||") %in% all.names(fixed_rhs))) {'
    '    stop(paste("Random-effect terms must be top-level additive terms of the form (expr | group):", fstr))'
    '  }'
    '  ffix <- as.formula(call("~", lhs, fixed_rhs), env = globalenv())'
    '  rnd <- NULL'
    '  groups <- character(0)'
    '  if (length(sb$bars) > 0) {'
    '    rnd <- lapply(sb$bars, function(b) {'
    '      if (identical(b[[1]], as.name("||"))) {'
    '        stop("Uncorrelated random effects (||) are not supported by mblogit; use fit_settings.catCov instead")'
    '      }'
    '      if (!is.name(b[[3]])) {'
    '        stop(paste("Grouping factor must be a single variable name (build nested/crossed IDs as one variable):", paste(deparse(b), collapse = "")))'
    '      }'
    '      as.formula(call("~", b), env = globalenv())'
    '    })'
    '    groups <- unique(vapply(sb$bars, function(b) as.character(b[[3]]), character(1)))'
    '    if (length(rnd) == 1) rnd <- rnd[[1]]'
    '  }'
    '  list(fml = fml, ffix = ffix, random = rnd, resp = as.character(lhs), groups = groups)'
    '}'
    ''
    'parsed <- lapply(formulas, parse_model_formula)'
    'resp <- unique(vapply(parsed, function(p) p$resp, character(1)))'
    'if (length(resp) != 1) stop("All formulas must share the same response variable (required for model comparison)")'
    ''
    'vars_all <- unique(unlist(lapply(parsed, function(p) all.vars(p$fml))))'
    'if (n_boot > 0) vars_all <- unique(c(vars_all, boot_unit, boot_strata))'
    'missing_vars <- setdiff(vars_all, names(data))'
    'if (length(missing_vars) > 0) stop(paste("Variables missing from data:", paste(missing_vars, collapse = ", ")))'
    'group_vars <- unique(unlist(lapply(parsed, function(p) p$groups)))'
    ''
    '# ---------------------------------------------------------------- fitting data'
    'data_fit <- data[data$fit_row_mblogit__ == 1, , drop = FALSE]'
    'missing_counts <- sapply(vars_all, function(v) sum(is.na(data_fit[[v]])))'
    'cat("Fitting rows:", nrow(data_fit), "of", nrow(data), "\n")'
    'cat("Missing counts in fitting data (nonzero only):\n")'
    'print(missing_counts[missing_counts > 0])'
    'data_all <- data_fit[complete.cases(data_fit[, vars_all, drop = FALSE]), , drop = FALSE]'
    'for (g in group_vars) if (!is.factor(data_all[[g]])) data_all[[g]] <- factor(data_all[[g]])'
    'data_all <- droplevels(data_all)'
    'cat("Complete fitting rows:", nrow(data_all), "\n")'
    'if (nrow(data_all) == 0) stop("No complete fitting cases")'
    ''
    '# Response: unordered factor, baseline = first level (or ref_level)'
    'y <- data_all[[resp]]'
    'if (!is.factor(y)) {'
    '  message("Response ", resp, " converted to factor")'
    '  y <- factor(y)'
    '}'
    'y <- factor(as.character(y), levels = levels(droplevels(y)))'
    'if (nzchar(ref_level)) {'
    '  if (!(ref_level %in% levels(y))) stop(paste0("ref_level \"", ref_level, "\" is not an observed category of ", resp))'
    '  y <- relevel(y, ref = ref_level)'
    '}'
    'if (nlevels(y) < 2) stop("Response must have at least 2 observed categories")'
    'data_all[[resp]] <- y'
    'cats <- levels(y)'
    'if (any(grepl("~", cats, fixed = TRUE))) stop("Response categories must not contain \"~\" (used by mclogit coefficient names)")'
    'cat("Response categories (baseline first):\n")'
    'print(table(y))'
    ''
    'for (g in group_vars) {'
    '  ng <- nlevels(data_all[[g]])'
    '  cat("Grouping factor", g, ":", ng, "levels\n")'
    '  if (ng < 5) message("Grouping factor ", g, " has only ", ng, " levels; variance components will be poorly estimated")'
    '}'
    ''
    '# ---------------------------------------------------------------- prediction engine'
    '# Population-level (random effects = 0) multinomial-logit probabilities computed from'
    '# the fixed-effect design matrix, plus parametric (Krinsky-Robb) simulation from'
    '# MVN(coef, vcov) for uncertainty. Verified against predict(conditional = FALSE).'
    'mvn_draws <- function(mu, V, S) {'
    '  V <- (V + t(V)) / 2'
    '  ev <- eigen(V, symmetric = TRUE)'
    '  vals <- ev$values'
    '  if (min(vals) < -1e-8 * max(abs(vals))) message("vcov is not positive semi-definite; negative eigenvalues clipped to 0")'
    '  A <- ev$vectors %*% diag(sqrt(pmax(vals, 0)), length(vals))'
    '  Z <- matrix(rnorm(S * length(mu)), length(mu), S)'
    '  mu + A %*% Z'
    '}'
    ''
    'make_engine <- function(fit, ffix, dsub, cats, n_sim) {'
    '  rhs_f <- ffix[-2]'
    '  mf0 <- model.frame(rhs_f, data = dsub, na.action = na.fail)'
    '  tt <- terms(mf0)                       # carries predvars (poly/ns/scale safe)'
    '  xlev <- .getXlevels(tt, mf0)'
    '  ctr <- fit$contrasts'
    '  X0 <- model.matrix(tt, mf0, contrasts.arg = ctr)'
    '  pcols <- colnames(X0)'
    ''
    '  beta <- coef(fit)'
    '  V <- vcov(fit)'
    '  nm <- names(beta)'
    '  if (is.null(nm) || !identical(nm, rownames(V))) stop("Unexpected coef/vcov naming from mblogit; cannot align")'
    '  cat_part <- sub("~.*$", "", nm)'
    '  term_part <- sub("^[^~]*~", "", nm)'
    '  nb <- cats[-1]'
    '  Kc <- length(nb)'
    '  if (!all(cat_part %in% nb) || !setequal(unique(term_part), pcols) || length(beta) != Kc * length(pcols)) {'
    '    stop("Could not align mblogit coefficients with the fixed-effect design matrix")'
    '  }'
    '  idx <- matrix(NA_integer_, Kc, length(pcols))'
    '  for (k in seq_len(Kc)) for (j in seq_along(pcols)) {'
    '    w <- which(cat_part == nb[k] & term_part == pcols[j])'
    '    if (length(w) != 1) stop(paste("Ambiguous coefficient mapping for", nb[k], pcols[j]))'
    '    idx[k, j] <- w'
    '  }'
    '  Bt_hat <- t(matrix(beta[idx], Kc, length(pcols)))          # p x Kc'
    ''
    '  Bst_sim <- NULL'
    '  if (n_sim > 0) {'
    '    theta <- mvn_draws(beta, V, n_sim)                       # n_coef x S'
    '    arr <- theta[as.vector(idx), , drop = FALSE]              # (Kc*p) x S, Kc fastest'
    '    dim(arr) <- c(Kc, length(pcols), n_sim)'
    '    arr <- aperm(arr, c(2, 1, 3))                             # p x Kc x S'
    '    dim(arr) <- c(length(pcols), Kc * n_sim)'
    '    Bst_sim <- arr'
    '  }'
    ''
    '  # List of K matrices (n x S): probability of each category for each row and draw'
    '  prob_pieces <- function(X, Bst) {'
    '    n <- nrow(X)'
    '    S <- ncol(Bst) / Kc'
    '    E <- X %*% Bst'
    '    dim(E) <- c(n, Kc, S)'
    '    m <- matrix(0, n, S)'
    '    for (k in seq_len(Kc)) m <- pmax(m, matrix(E[, k, ], n, S))'
    '    num <- vector("list", Kc + 1)'
    '    num[[1]] <- exp(-m)'
    '    den <- num[[1]]'
    '    for (k in seq_len(Kc)) {'
    '      num[[k + 1]] <- exp(matrix(E[, k, ], n, S) - m)'
    '      den <- den + num[[k + 1]]'
    '    }'
    '    lapply(num, function(a) a / den)'
    '  }'
    ''
    '  row_probs <- function(X) {'
    '    pp <- prob_pieces(X, Bt_hat)'
    '    P <- do.call(cbind, lapply(pp, function(a) a[, 1]))'
    '    P <- matrix(P, nrow(X), Kc + 1)'
    '    colnames(P) <- cats'
    '    P'
    '  }'
    '  avg_hat <- function(X) colMeans(row_probs(X))'
    '  avg_sims <- function(X) {'
    '    if (is.null(Bst_sim)) stop("n_sim = 0: no simulation draws available")'
    '    n <- nrow(X)'
    '    Sc <- max(1, floor(sim_chunk_elems / (n * Kc)))'
    '    out <- matrix(NA_real_, n_sim, Kc + 1)'
    '    for (s1 in seq(1, n_sim, by = Sc)) {'
    '      s2 <- min(s1 + Sc - 1, n_sim)'
    '      cols <- ((s1 - 1) * Kc + 1):(s2 * Kc)'
    '      pp <- prob_pieces(X, Bst_sim[, cols, drop = FALSE])'
    '      for (k in seq_len(Kc + 1)) out[s1:s2, k] <- colMeans(pp[[k]])'
    '    }'
    '    colnames(out) <- cats'
    '    out'
    '  }'
    '  design <- function(nd) {'
    '    for (v in names(xlev)) if (v %in% names(nd)) nd[[v]] <- factor(as.character(nd[[v]]), levels = xlev[[v]])'
    '    mf <- model.frame(tt, nd, xlev = xlev, na.action = na.pass)'
    '    X <- model.matrix(tt, mf, contrasts.arg = ctr)'
    '    if (nrow(X) != nrow(nd)) stop("Design matrix row count mismatch")'
    '    if (!identical(colnames(X), pcols)) stop("Design matrix columns differ from the fitted model")'
    '    X'
    '  }'
    ''
    '  # Consistency check against mclogit predict (population level)'
    '  pargs <- list(fit, newdata = dsub, type = "response")'
    '  if (inherits(fit, "mmblogit")) pargs$conditional <- FALSE'
    '  P_ref <- tryCatch(do.call(predict, pargs), error = function(e) {'
    '    message("Engine check skipped; predict() failed: ", conditionMessage(e))'
    '    NULL'
    '  })'
    '  if (!is.null(P_ref)) {'
    '    P_ref <- as.matrix(P_ref)[, cats, drop = FALSE]'
    '    md <- max(abs(row_probs(X0) - P_ref))'
    '    cat("Prediction engine check: max |own - predict()| =", format(md, digits = 3), "\n")'
    '    if (!is.finite(md) || md > 1e-6) stop("Prediction engine disagrees with predict.mblogit; aborting")'
    '  }'
    ''
    '  # Evaluate any refitted coefficient vector on the original fixed-effect design.'
    '  prob_beta <- function(X, b) {'
    '    if (!identical(names(b), nm)) stop("Bootstrap coefficient order mismatch")'
    '    Bt <- t(matrix(b[idx], Kc, length(pcols)))'
    '    pp <- prob_pieces(X, Bt)'
    '    P <- matrix(do.call(cbind, pp), nrow(X), Kc + 1L)'
    '    colnames(P) <- cats'
    '    colMeans(P)'
    '  }'
    '  list(design = design, row_probs = row_probs, avg_hat = avg_hat, avg_sims = avg_sims,'
    '       prob_beta = prob_beta, xlev = xlev, fvars = all.vars(rhs_f), cats = cats)'
    '}'
    ''
    '# ---------------------------------------------------------------- coefficient coding map'
    'coefficient_map <- function(ffix, dsub, ctr, X) {'
    '  mf <- model.frame(ffix[-2], data = dsub, na.action = na.fail)'
    '  tt <- terms(mf)'
    '  labels <- attr(tt, "term.labels")'
    '  factors <- attr(tt, "factors")'
    '  aa <- attr(X, "assign")'
    '  out <- vector("list", ncol(X))'
    '  for (j in seq_len(ncol(X))) {'
    '    term <- if (aa[j] == 0L) "(Intercept)" else labels[aa[j]]'
    '    vv <- if (aa[j] == 0L || !length(factors)) character(0) else rownames(factors)[factors[, aa[j]] != 0L]'
    '    vv <- intersect(vv, names(mf))'
    '    vv <- vv[vapply(mf[vv], function(x) is.factor(x) || is.logical(x), logical(1))]'
    '    if (!length(vv)) {'
    '      out[[j]] <- data.frame(predictor = colnames(X)[j], term = term, factor = "", level = "",'
    '                             weight = NA_real_, anchor_level = "", stringsAsFactors = FALSE)'
    '      next'
    '    }'
    '    anchor <- which.max(abs(X[, j]))'
    '    if (!length(anchor) || !is.finite(X[anchor, j]) || X[anchor, j] == 0) stop("Invalid coefficient-map anchor")'
    '    out[[j]] <- do.call(rbind, lapply(vv, function(v) {'
    '      x <- mf[[v]]'
    '      lv <- if (is.factor(x)) levels(x) else c("FALSE", "TRUE")'
    '      nd <- mf[rep(anchor, length(lv)), , drop = FALSE]'
    '      # Preserve model-frame terms, and preserve all factor levels in synthetic rows.'
    '      attr(nd, "terms") <- tt'
    '      if (is.factor(x)) nd[[v]] <- factor(lv, levels = lv, ordered = is.ordered(x)) else nd[[v]] <- as.logical(lv)'
    '      Z <- model.matrix(tt, nd, contrasts.arg = ctr)'
    '      if (!identical(colnames(Z), colnames(X))) stop("Coefficient-map design column mismatch")'
    '      a <- match(as.character(x[anchor]), lv)'
    '      if (is.na(a) || !isTRUE(all.equal(unname(Z[a, j]), unname(X[anchor, j]), tolerance = 1e-10)))'
    '        stop("Coefficient-map anchor does not reproduce design")'
    '      first_nonzero <- which(Z[, j] != 0)[1L]'
    '      data.frame(predictor = colnames(X)[j], term = term, factor = v, level = lv,'
    '                 weight = Z[, j] / Z[first_nonzero, j], anchor_level = lv[first_nonzero], stringsAsFactors = FALSE)'
    '    }))'
    '  }'
    '  do.call(rbind, out)'
    '}'
    '# ---------------------------------------------------------------- joint Wald tests'
    'joint_wald <- function(fit, ffix, dsub, cats) {'
    '  rhs <- ffix[-2]'
    '  X <- model.matrix(rhs, data = dsub, contrasts.arg = fit$contrasts)'
    '  term_names <- attr(terms(rhs), "term.labels")'
    '  a <- attr(X, "assign")'
    '  beta <- coef(fit)'
    '  V <- vcov(fit)'
    '  nm <- names(beta)'
    '  if (is.null(nm) || !setequal(nm, rownames(V)) || !setequal(nm, colnames(V))) stop("Cannot align coefficients and covariance for joint Wald tests")'
    '  V <- V[nm, nm, drop = FALSE]'
    '  category <- sub("~.*$", "", nm)'
    '  predictor <- sub("^[^~]*~", "", nm)'
    '  if (length(beta) != ncol(X) * (length(cats) - 1L) ||'
    '      !setequal(unique(predictor), colnames(X)) || !setequal(unique(category), cats[-1L]) ||'
    '      anyDuplicated(data.frame(category, predictor))) stop("Cannot map multinomial coefficients to model terms")'
    '  out <- data.frame(term = term_names, ChiSquare = rep(NA_real_, length(term_names)),'
    '                    DF = integer(length(term_names)), pValue = rep(NA_real_, length(term_names)),'
    '                    status = rep("not tested", length(term_names)), stringsAsFactors = FALSE)'
    '  for (j in seq_along(term_names)) {'
    '    ii <- which(predictor %in% colnames(X)[a == j])'
    '    q <- length(ii)'
    '    out$DF[j] <- q'
    '    if (q == 0L) { out$status[j] <- "no coefficients"; next }'
    '    b <- beta[ii]'
    '    S <- V[ii, ii, drop = FALSE]'
    '    S <- (S + t(S)) / 2'
    '    if (any(!is.finite(b)) || any(!is.finite(S))) { out$status[j] <- "nonfinite estimates"; next }'
    '    eig <- eigen(S, symmetric = TRUE, only.values = TRUE)$values'
    '    if (max(eig) <= 0 || min(eig) <= max(eig) * 1e-10) { out$status[j] <- "singular or ill-conditioned covariance"; next }'
    '    w <- tryCatch(sum(b * solve(S, b)), error = function(e) NA_real_)'
    '    if (!is.finite(w) || w < 0) { out$status[j] <- "invalid Wald statistic"; next }'
    '    out$ChiSquare[j] <- w'
    '    out$pValue[j] <- pchisq(w, df = q, lower.tail = FALSE)'
    '    out$status[j] <- if (isTRUE(fit$converged)) "ok" else "model not converged"'
    '  }'
    '  out'
    '}'
    ''
    '# ---------------------------------------------------------------- restricted pairs'
    'make_pairs <- function(grid_df, dsub, ncat) {'
    '  K <- nrow(grid_df)'
    '  if (length(pair_within) && !pair_within %in% names(grid_df)) stop("pairwise_within not in adjusted grid")'
    '  if (length(pair_between) && !pair_between %in% names(grid_df)) stop("pairwise_between not in adjusted grid")'
    '  if (length(pair_between)) {'
    '    # Matched A-vs-B pairs: cells differ ONLY in pair_between; every other adjust var'
    '    # (including pair_within) is held equal, so no contrast is confounded with another factor.'
    '    f <- dsub[[pair_between]]'
    '    if (!is.factor(f) || nlevels(f) != 2L) stop("pairwise_between must be a categorical factor with exactly two observed levels")'
    '    lev <- levels(f)'
    '    other <- setdiff(names(grid_df), pair_between)'
    '    key <- if (length(other)) do.call(paste, c(lapply(grid_df[other], function(x) match(x, unique(x))), sep = ":")) else rep("", K)'
    '    z <- as.character(grid_df[[pair_between]])'
    '    ia <- which(z == lev[1])'
    '    jb <- which(z == lev[2])'
    '    pr <- cbind(i = ia, j = jb[match(key[ia], key[jb])])'
    '    pr <- pr[!is.na(pr[, 2]), , drop = FALSE]'
    '    if (length(pair_within)) pr <- pr[order(match(grid_df[[pair_within]][pr[, 1]], unique(grid_df[[pair_within]])), pr[, 1]), , drop = FALSE]'
    '  } else {'
    '    groups <- if (length(pair_within)) split(seq_len(K), grid_df[[pair_within]], drop = TRUE) else list(seq_len(K))'
    '    groups <- groups[lengths(groups) >= 2]'
    '    pr <- if (length(groups)) do.call(rbind, lapply(groups, function(g) t(combn(g, 2)))) else matrix(integer(0), 0, 2)'
    '  }'
    '  if (nrow(pr) == 0) stop("No adjusted-grid pairs satisfy the restrictions")'
    '  if (nrow(pr) * ncat > max_pairs) stop("Selected pairwise comparisons exceed max_pairs")'
    '  pr'
    '}'
    ''
    '# ---------------------------------------------------------------- multiplicity'
    'adjust_family <- function(p, tab) {'
    '  q <- rep(NA_real_, length(p))'
    '  families <- if (length(pair_within)) split(seq_len(nrow(tab)), tab[[paste0(pair_within, "_i")]], drop = TRUE) else list(seq_len(nrow(tab)))'
    '  for (ii in families) {'
    '    ok <- ii[is.finite(p[ii])]'
    '    if (length(ok)) q[ok] <- p.adjust(p[ok], method = p_adjust, n = length(ii))'
    '  }'
    '  q'
    '}'
    '# ---------------------------------------------------------------- adjusted grid'
    'grid_for <- function(x) {'
    '  if (is.factor(x)) return(list(type = "factor", grid = levels(x)))'
    '  if (is.numeric(x) || is.integer(x)) {'
    '    ux <- sort(unique(x))'
    '    if (length(ux) <= max_grid_1d) return(list(type = "numeric", grid = ux))'
    '    qs <- unique(as.numeric(quantile(x, probs = seq(0, 1, length.out = max_grid_1d), names = FALSE, type = 8, na.rm = TRUE)))'
    '    return(list(type = "numeric", grid = sort(qs)))'
    '  }'
    '  stop("adjust_var must be factor or numeric/integer")'
    '}'
    ''
    'col_sd <- function(M) {'
    '  mu <- colMeans(M)'
    '  sqrt(colSums(sweep(M, 2, mu)^2) / (nrow(M) - 1))'
    '}'
    ''
    'adjusted_table <- function(eng, dsub, adj_vars, out_csv, compute_pairwise = FALSE, pairwise_csv = NULL) {'
    '  if (length(adj_vars) == 0) return(invisible(NULL))'
    '  if (!all(adj_vars %in% names(dsub))) stop("adjust_vars not all found in data")'
    '  if (!all(adj_vars %in% eng$fvars)) stop("adjust_var must appear in the fixed-effect part of model 1 (population-level predictions ignore grouping factors)")'
    '  cats <- eng$cats'
    '  ncat <- length(cats)'
    ''
    '  g_list <- lapply(adj_vars, function(v) grid_for(dsub[[v]]))'
    '  names(g_list) <- adj_vars'
    '  grid_list <- lapply(g_list, function(g) g$grid)'
    '  grid_df <- do.call(expand.grid, c(grid_list, list(KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)))'
    '  K <- nrow(grid_df)'
    '  if (K > max_grid_total) stop(paste("adjust_var grid too large:", K, "combinations"))'
    '  pr <- if (isTRUE(compute_pairwise)) make_pairs(grid_df, dsub, ncat) else NULL'
    ''
    '  est <- matrix(NA_real_, K, ncat); se <- est; lo <- est; hi <- est'
    '  store <- if (isTRUE(compute_pairwise)) vector("list", K) else NULL'
    '  for (i in seq_len(K)) {'
    '    nd <- dsub'
    '    for (v in adj_vars) {'
    '      val <- grid_df[[v]][i]'
    '      if (g_list[[v]]$type == "factor") nd[[v]] <- factor(val, levels = levels(dsub[[v]])) else nd[[v]] <- as.numeric(val)'
    '    }'
    '    # With all fixed predictors swept, every design row is identical.'
    '    if (all(eng$fvars %in% adj_vars)) nd <- nd[1L, , drop = FALSE]'
    '    X <- eng$design(nd)'
    '    est[i, ] <- eng$avg_hat(X)'
    '    sims <- eng$avg_sims(X)'
    '    se[i, ] <- col_sd(sims)'
    '    lo[i, ] <- apply(sims, 2, quantile, probs = alpha / 2, names = FALSE, type = 8)'
    '    hi[i, ] <- apply(sims, 2, quantile, probs = 1 - alpha / 2, names = FALSE, type = 8)'
    '    if (!is.null(store)) store[[i]] <- sims'
    '  }'
    ''
    '  out <- grid_df[rep(seq_len(K), each = ncat), , drop = FALSE]'
    '  rownames(out) <- NULL'
    '  out$category <- rep(cats, times = K)'
    '  out$estimate <- as.vector(t(est))'
    '  out$se <- as.vector(t(se))'
    '  out$lo <- as.vector(t(lo))'
    '  out$hi <- as.vector(t(hi))'
    '  write.csv(out, out_csv, row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    ''
    '  res <- NULL'
    '  if (isTRUE(compute_pairwise)) {'
    '    if (is.null(pairwise_csv) || !nzchar(pairwise_csv)) pairwise_csv <- "pairwise.csv"'
    '    label_vec <- vapply(seq_len(K), function(ii) {'
    '      paste(vapply(adj_vars, function(v) paste0(v, "=", as.character(grid_df[[v]][ii])), character(1)), collapse = "; ")'
    '    }, character(1))'
    '    P <- nrow(pr)'
    '    S <- nrow(store[[1]])'
    '    pc <- max(1, floor(sim_chunk_elems / S))'
    '    res_list <- vector("list", ncat)'
    '    for (k in seq_len(ncat)) {'
    '      Dk <- vapply(store, function(m) m[, k], numeric(S))     # S x K'
    '      if (!is.matrix(Dk)) Dk <- matrix(Dk, nrow = S)'
    '      d_se <- numeric(P); d_lo <- numeric(P); d_hi <- numeric(P)'
    '      for (p1 in seq(1, P, by = pc)) {'
    '        p2 <- min(p1 + pc - 1, P)'
    '        ii <- p1:p2'
    '        d <- Dk[, pr[ii, 1], drop = FALSE] - Dk[, pr[ii, 2], drop = FALSE]'
    '        d_se[ii] <- col_sd(d)'
    '        d_lo[ii] <- apply(d, 2, quantile, probs = alpha / 2, names = FALSE, type = 8)'
    '        d_hi[ii] <- apply(d, 2, quantile, probs = 1 - alpha / 2, names = FALSE, type = 8)'
    '      }'
    '      rk <- data.frame(category = cats[k], combo_i = pr[, 1], combo_j = pr[, 2],'
    '                       label_i = label_vec[pr[, 1]], label_j = label_vec[pr[, 2]],'
    '                       stringsAsFactors = FALSE)'
    '      for (v in adj_vars) {'
    '        rk[[paste0(v, "_i")]] <- grid_df[[v]][pr[, 1]]'
    '        rk[[paste0(v, "_j")]] <- grid_df[[v]][pr[, 2]]'
    '      }'
    '      rk$estimate_i <- est[pr[, 1], k]'
    '      rk$estimate_j <- est[pr[, 2], k]'
    '      rk$diff <- rk$estimate_i - rk$estimate_j'
    '      rk$se <- d_se'
    '      rk$lo <- d_lo'
    '      rk$hi <- d_hi'
    '      rk$z <- ifelse(d_se > 0, rk$diff / d_se, NA_real_)'
    '      rk$p_wald <- 2 * pnorm(-abs(rk$z))'
    '      res_list[[k]] <- rk'
    '    }'
    '    res <- do.call(rbind, res_list)'
    '    res$q_wald <- adjust_family(res$p_wald, res)'
    '    res$q_fdr <- res$q_wald'
    '    res$inference <- "wald_exploratory"'
    '    res$p_adjust <- p_adjust'
    '    write.csv(res, pairwise_csv, row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  }'
    '  invisible(list(grid = grid_df, curve = out, pairwise = res, estimates = est))'
    '}'
    ''
    '# ---------------------------------------------------------------- stratified cluster bootstrap'
    '# Full-model pairs bootstrap, centered for each null; no global label shuffling.'
    '# One refit per task; no captured original fit object or prediction-engine closure.'
    'bootstrap_fit_one <- function(task, st) {'
    '  assign(".Random.seed", task$rng, envir = .GlobalEnv)'
    '  nw <- 0L'
    '  ans <- tryCatch(withCallingHandlers({'
    '    draw <- task$draw'
    '    idx <- unlist(st$rows[draw], use.names = FALSE)'
    '    copy_id <- rep(seq_along(draw), lengths(st$rows[draw]))'
    '    db <- st$dsub[idx, , drop = FALSE]'
    '    rownames(db) <- NULL'
    '    for (g in st$groups) db[[g]] <- factor(paste(copy_id, as.integer(db[[g]]), sep = "_"))'
    '    if (any(table(db[[st$resp]]) == 0L)) stop("response category absent")'
    '    Xb <- model.matrix(st$ffix[-2], data = db, contrasts.arg = st$ctr)'
    '    if (!identical(colnames(Xb), st$xcols) || qr(Xb)$rank < ncol(Xb)) stop("rank deficient bootstrap sample")'
    '    fb <- mclogit::mblogit(st$ffix, data = db, random = st$rnd, method = st$method,'
    '                          estimator = st$estimator, catCov = st$cat_cov, contrasts = st$ctr,'
    '                          control = mclogit::mmclogit.control(epsilon = st$eps, maxit = st$maxit, trace = FALSE))'
    '    if (!isTRUE(fb$converged)) stop("bootstrap model not converged")'
    '    bb <- coef(fb)'
    '    if (length(bb) != length(st$nm) || anyDuplicated(names(bb)) || !setequal(names(bb), st$nm) || any(!is.finite(bb)))'
    '      stop("nonfinite or misaligned bootstrap coefficients")'
    '    list(id = task$id, beta = bb[st$nm], reason = "")'
    '  }, warning = function(w) {'
    '    nw <<- nw + 1L'
    '    invokeRestart("muffleWarning")'
    '  }), error = function(e) {'
    '    msg <- conditionMessage(e)'
    '    if (grepl("cannot allocate|out of memory|memory exhausted|bad_alloc|allocation failed", msg, ignore.case = TRUE)) stop(e)'
    '    list(id = task$id, beta = NULL, reason = msg)'
    '  })'
    '  ans$nw <- nw'
    '  ans'
    '}'
    '# Global-scope worker entry point: the compact state is transferred once per worker.'
    'bootstrap_worker <- function(task) bootstrap_fit_one(task, boot_state)'
    'bootstrap_worker_init <- function(paths, ctr, ver) {'
    '  .libPaths(paths)'
    '  suppressPackageStartupMessages(library(mclogit))'
    '  if (!identical(as.character(utils::packageVersion("mclogit")), ver)) stop("Worker mclogit version mismatch")'
    '  options(contrasts = ctr, warn = 1)'
    '  NULL'
    '}'
    ''
    '# Atomic publication of immutable checkpoint files, on the same filesystem.'
    'bootstrap_save <- function(object, path) {'
    '  if (file.exists(path)) stop(paste("Refusing to overwrite checkpoint:", path))'
    '  tmp <- tempfile(pattern = ".pending-", tmpdir = dirname(path))'
    '  on.exit(unlink(tmp), add = TRUE)'
    '  saveRDS(object, tmp, version = 2, compress = FALSE)'
    '  if (!file.rename(tmp, path)) stop(paste("Could not publish checkpoint:", path))'
    '  invisible(NULL)'
    '}'
    'bootstrap_hash <- function(object) {'
    '  tmp <- tempfile(pattern = "boot-signature-")'
    '  on.exit(unlink(tmp), add = TRUE)'
    '  saveRDS(object, tmp, version = 2, compress = FALSE)'
    '  unname(tools::md5sum(tmp))'
    '}'
    ''
    'cluster_bootstrap <- function(fit, pm, dsub, cats, om, eng, adj, mid) {'
    '  if (!isTRUE(fit$converged)) stop("Cannot bootstrap a nonconverged original model")'
    '  if (length(boot_unit) != 1L || !boot_unit %in% pm$groups)'
    '    stop("boot_unit must be an independent random grouping variable in the fitted model")'
    '  fv <- all.vars(pm$ffix[-2])'
    '  tl <- attr(terms(pm$ffix[-2]), "term.labels")'
    '  if (any(!unlist(strsplit(tl, ":", fixed = TRUE)) %in% fv))'
    '    stop("Bootstrap supports only untransformed fixed predictors and their interactions")'
    '  if (any(pm$groups %in% fv)) stop("A bootstrap grouping variable cannot also be a fixed predictor")'
    '  # Freeze original fixed-effect parameterization; group duplicates get new identities.'
    '  rows <- split(seq_len(nrow(dsub)), dsub[[boot_unit]], drop = TRUE)'
    '  first <- vapply(rows, function(ii) ii[1L], integer(1))'
    '  G <- length(rows)'
    '  if (G < 4L) stop("Too few independent units for cluster bootstrap")'
    '  const_unit <- function(v) all(vapply(rows, function(ii) length(unique(dsub[[v]][ii])) == 1L, logical(1)))'
    '  between <- fv[vapply(fv, function(v) is.factor(dsub[[v]]) && const_unit(v), logical(1))]'
    '  strata <- if (length(boot_strata)) boot_strata else between'
    '  if (length(setdiff(between, strata))) stop("boot_strata must include all between-unit categorical fixed predictors")'
    '  if (any(strata %in% c(pm$groups, pm$resp))) stop("Strata cannot include response or random grouping IDs")'
    '  if (length(strata) && !all(vapply(strata, const_unit, logical(1)))) stop("Each bootstrap stratum variable must be constant within unit")'
    '  stratum <- if (length(strata)) do.call(interaction, c(lapply(dsub[first, strata, drop = FALSE], function(x) match(x, unique(x))), list(drop = TRUE, lex.order = TRUE))) else factor(rep("all", G))'
    '  strata_groups <- split(seq_len(G), stratum, drop = TRUE)'
    '  n_by <- lengths(strata_groups)'
    '  st <- data.frame(stratum = seq_along(strata_groups), n_units = as.integer(n_by), stringsAsFactors = FALSE)'
    '  for (v in strata) st[[v]] <- as.character(dsub[[v]][first[vapply(strata_groups, function(ii) ii[1L], integer(1))]])'
    '  write.csv(st, file.path(mid, "bootstrap_strata.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  if (any(n_by < 2L)) stop("At least two independent units per bootstrap stratum are required")'
    '  if (any(n_by < 10L)) message("WARNING: fewer than 10 independent units in a bootstrap stratum; calibration may be poor")'
    '  # A crossed random grouping factor cannot be relabeled as if nested.'
    '  for (g in setdiff(pm$groups, boot_unit)) {'
    '    owners <- split(as.character(dsub[[boot_unit]]), dsub[[g]], drop = TRUE)'
    '    if (any(vapply(owners, function(x) length(unique(x)) != 1L, logical(1))))'
    '      stop(paste("Crossed random grouping variable is unsupported in bootstrap:", g))'
    '  }'
    '  ffix <- pm$ffix; rnd <- pm$random'
    '  beta <- coef(fit)'
    '  nm <- names(beta)'
    '  if (any(!is.finite(beta)) || is.null(nm) || anyDuplicated(nm)) stop("Invalid original model coefficients")'
    '  X0 <- model.matrix(pm$ffix[-2], data = dsub, contrasts.arg = fit$contrasts)'
    '  assign <- attr(X0, "assign")'
    '  pred <- sub("^[^~]*~", "", nm)'
    '  # Fixed original standardization distribution; one row suffices for factorial grid.'
    '  designs <- NULL'
    '  if (!is.null(adj)) {'
    '    if (as.double(nrow(adj$grid)) * as.double(length(cats)) * n_boot > 2e7)'
    '      stop("Bootstrap probability grid exceeds memory limit; reduce grid or n_boot")'
    '    if (!all(fv %in% adj_vars) && as.double(nrow(adj$grid)) * length(X0) > 2e7)'
    '      stop("Bootstrap standardization design exceeds memory limit; reduce grid")'
    '    designs <- lapply(seq_len(nrow(adj$grid)), function(k) {'
    '      nd <- if (all(fv %in% adj_vars)) dsub[1L, , drop = FALSE] else dsub'
    '      for (v in adj_vars) {'
    '        z <- adj$grid[[v]][k]'
    '        nd[[v]] <- if (is.factor(dsub[[v]])) factor(rep(z, nrow(nd)), levels = levels(dsub[[v]])) else rep(as.numeric(z), nrow(nd))'
    '      }'
    '      eng$design(nd)'
    '    })'
    '    ph <- t(vapply(designs, function(X) eng$prob_beta(X, beta), numeric(length(cats))))'
    '    if (!isTRUE(all.equal(unname(ph), unname(adj$estimates), tolerance = 1e-8))) stop("Bootstrap probability engine failed observed-fit check")'
    '  }'
    '  if (as.double(n_boot) * length(beta) > 2e7) stop("Bootstrap coefficient matrix exceeds memory limit")'
    '  B <- matrix(NA_real_, n_boot, length(beta), dimnames = list(NULL, nm))'
    '  PB <- if (is.null(designs)) NULL else matrix(NA_real_, n_boot, nrow(adj$grid) * length(cats))'
    '  reasons <- rep("", n_boot)'
    '  nw <- integer(n_boot)'
    '  boot_start <- proc.time()[["elapsed"]]'
    '  # Only immutable, necessary fitting state is sent to workers. Probability calculations stay on master.'
    '  boot_state <- list(dsub = dsub, rows = rows, groups = pm$groups, resp = pm$resp,'
    '                     ffix = ffix, rnd = rnd, ctr = fit$contrasts, xcols = colnames(X0), nm = nm,'
    '                     method = method, estimator = estimator, cat_cov = cat_cov, eps = ctrl_eps, maxit = ctrl_maxit)'
    '  # Checkpoint identity deliberately excludes n_boot, worker count, batch size and inference-only controls.'
    '  # Include original fitting data, factor levels, design/contrast mapping, controls and software versions.'
    '  done <- 0L'
    '  checkpoint_dir <- NULL'
    '  signature <- NULL'
    '  validate_result <- function(a, b) {'
    '    if (!is.list(a) || !identical(a$id, b) || !is.character(a$reason) || length(a$reason) != 1L || is.na(a$reason) ||'
    '        !is.numeric(a$nw) || length(a$nw) != 1L || !is.finite(a$nw) || a$nw < 0 || a$nw != floor(a$nw))'
    '      stop(paste("Malformed bootstrap result at draw", b))'
    '    if (!nzchar(a$reason)) {'
    '      if (!is.numeric(a$beta) || !identical(names(a$beta), nm) || any(!is.finite(a$beta))) stop("Invalid checkpoint coefficients")'
    '      if (!is.null(PB) && (!is.numeric(a$probs) || length(a$probs) != ncol(PB) || any(!is.finite(a$probs)))) stop("Invalid checkpoint probabilities")'
    '    }'
    '    invisible(NULL)'
    '  }'
    '  store_results <- function(answers, ids) {'
    '    if (length(answers) != length(ids)) stop("Bootstrap batch length mismatch")'
    '    for (j in seq_along(ids)) {'
    '      b <- ids[j]; a <- answers[[j]]'
    '      validate_result(a, b)'
    '      reasons[b] <<- a$reason; nw[b] <<- a$nw'
    '      if (!nzchar(a$reason)) {'
    '        B[b, ] <<- a$beta'
    '        if (!is.null(PB)) PB[b, ] <<- a$probs'
    '      }'
    '    }'
    '  }'
    '  if (length(boot_checkpoint_dir)) {'
    '    checkpoint_dir <- boot_checkpoint_dir[[1L]]'
    '    if (!dir.exists(checkpoint_dir) && !dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)) stop("Cannot create bootstrap checkpoint directory")'
    '    checkpoint_dir <- normalizePath(checkpoint_dir, winslash = "/", mustWork = TRUE)'
    '    lock <- file.path(checkpoint_dir, ".bootstrap-lock")'
    '    if (!dir.create(lock, showWarnings = FALSE)) stop(paste("Checkpoint is locked (another run or stale lock):", lock))'
    '    on.exit(unlink(lock, recursive = TRUE), add = TRUE)'
    '    writeLines(c(paste("PID", Sys.getpid()), paste("Started", Sys.time())), file.path(lock, "owner.txt"))'
    '    state_sig <- boot_state'
    '    state_sig$ffix <- deparse(ffix)'
    '    state_sig$rnd <- if (is.list(rnd)) lapply(rnd, deparse) else deparse(rnd)'
    '    ip <- utils::installed.packages()'
    '    deps <- tools::package_dependencies("mclogit", db = ip, which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)[[1L]]'
    '    pkg_names <- sort(unique(c("mclogit", "parallel", "stats", "methods", intersect(deps, rownames(ip)))))'
    '    versions <- vapply(pkg_names, function(p) as.character(utils::packageVersion(p)), character(1))'
    '    signature <- bootstrap_hash(list(schema = "cluster-bootstrap-parallel-v2", state = state_sig,'
    '                         strata_groups = strata_groups, strata = strata, seed = seed, cats = cats,'
    '                         designs = designs, rng = "LEcuyer-Inversion-Rejection-v1", contrasts = getOption("contrasts"),'
    '                         fit_code = deparse(body(bootstrap_fit_one)), prob_code = deparse(body(make_engine)),'
    '                         bootstrap_code = deparse(body(cluster_bootstrap)),'
    '                         R = R.version.string, platform = R.version$platform, libs = versions,'
    '                         BLAS = extSoftVersion()["BLAS"], LAPACK = La_library()))'
    '    rm(state_sig)'
    '    meta <- file.path(checkpoint_dir, "metadata.rds")'
    '    files <- sort(list.files(checkpoint_dir, pattern = "^batch-[0-9]{9}-[0-9]{9}[.]rds$", full.names = TRUE))'
    '    if (file.exists(meta)) {'
    '      if (!boot_resume) stop("Checkpoint already exists; set boot_resume=true or choose a fresh directory")'
    '      if (!identical(readRDS(meta), signature)) stop("Checkpoint does not match data, model, seed, design or software; choose a fresh directory")'
    '      for (f in files) {'
    '        z <- readRDS(f)'
    '        if (!is.list(z) || !identical(z$signature, signature) || !identical(z$first, done + 1L) ||'
    '            length(z$last) != 1L || !is.finite(z$last) || z$last != floor(z$last) || z$last < z$first || z$last > n_boot ||'
    '            !identical(basename(f), sprintf("batch-%09d-%09d.rds", z$first, z$last)))'
    '          stop(paste("Invalid, noncontiguous or longer-than-requested checkpoint:", f))'
    '        store_results(z$answers, as.integer(seq.int(z$first, z$last)))'
    '        done <- as.integer(z$last)'
    '      }'
    '    } else {'
    '      other <- setdiff(list.files(checkpoint_dir, all.files = TRUE, no.. = TRUE), ".bootstrap-lock")'
    '      if (length(other)) stop("Checkpoint directory is not empty and has no metadata; choose a fresh directory")'
    '      bootstrap_save(signature, meta)'
    '    }'
    '    cat("Bootstrap checkpoint:", checkpoint_dir, "; resumed:", done, "draws\n")'
    '  }'
    '  n_resumed <- done'
    '  # Independent stream per replicate, not per worker; prefix is invariant to n_boot and scheduling.'
    '  old_kind <- RNGkind()'
    '  old_seed <- .Random.seed'
    '  on.exit({ do.call(RNGkind, as.list(old_kind)); assign(".Random.seed", old_seed, envir = .GlobalEnv) }, add = TRUE)'
    '  RNGkind("L''Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")'
    '  set.seed(seed)'
    '  stream <- .Random.seed'
    '  if (done > 0L) for (b in seq_len(done)) stream <- parallel::nextRNGStream(stream)'
    '  cl <- NULL'
    '  workers_used <- if (done == n_boot) 0L else if (boot_parallel) min(boot_workers, n_boot-done, boot_checkpoint_every) else 1L'
    '  if (workers_used > 1L) {'
    '    # Limit common threaded BLAS/OpenMP runtimes in the new R processes (best effort).'
    '    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",'
    '               BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", RCPP_PARALLEL_NUM_THREADS = "1")'
    '    worker_log <- file.path(normalizePath(mid, winslash = "/", mustWork = TRUE), "bootstrap_workers.log")'
    '    cat("Starting", workers_used, "PSOCK workers; log:", worker_log, "\n")'
    '    cl <- parallel::makePSOCKcluster(workers_used, outfile = worker_log, rscript_args = "--vanilla")'
    '    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)'
    '    expected_version <- as.character(utils::packageVersion("mclogit"))'
    '    parallel::clusterCall(cl, bootstrap_worker_init, .libPaths(), getOption("contrasts"), expected_version)'
    '    parallel::clusterExport(cl, c("boot_state", "bootstrap_fit_one"), envir = environment())'
    '  }'
    '  cat("\nCluster bootstrap:", n_boot, "draws; unit:", boot_unit, "; strata:", paste(strata, collapse = ", "),'
    '      "; workers:", workers_used, "; already completed:", done, "\n")'
    '  while (done < n_boot) {'
    '    ids <- as.integer(seq.int(done + 1L, min(n_boot, done + boot_checkpoint_every)))'
    '    tasks <- lapply(ids, function(b) {'
    '      assign(".Random.seed", stream, envir = .GlobalEnv)'
    '      draw <- unlist(lapply(strata_groups, function(ii) ii[sample.int(length(ii), length(ii), replace = TRUE)]), use.names = FALSE)'
    '      task <- list(id = b, draw = draw, rng = .Random.seed)'
    '      stream <<- parallel::nextRNGStream(stream)'
    '      task'
    '    })'
    '    cat("Fitting bootstrap draws", ids[1L], "-", tail(ids, 1L), "of", n_boot, "\n")'
    '    # Worker/process failures propagate; do not mistake infrastructure errors for statistical failures.'
    '    answers <- if (is.null(cl)) lapply(tasks, bootstrap_fit_one, st = boot_state) else'
    '      parallel::parLapplyLB(cl, tasks, bootstrap_worker, chunk.size = 1L)'
    '    # The original prediction engine stays on the master, avoiding transfer of the full fitted model.'
    '    for (j in seq_along(answers)) {'
    '      a <- answers[[j]]'
    '      if (!nzchar(a$reason) && !is.null(designs)) {'
    '        prob_warnings <- 0L'
    '        a <- tryCatch(withCallingHandlers({'
    '          a$probs <- as.vector(vapply(designs, function(X) eng$prob_beta(X, a$beta), numeric(length(cats))))'
    '          if (any(!is.finite(a$probs))) stop("nonfinite bootstrap probabilities")'
    '          a'
    '        }, warning = function(w) { prob_warnings <<- prob_warnings + 1L; invokeRestart("muffleWarning") }),'
    '        error = function(e) {'
    '          msg <- conditionMessage(e)'
    '          if (grepl("cannot allocate|out of memory|memory exhausted|bad_alloc|allocation failed", msg, ignore.case = TRUE)) stop(e)'
    '          a$reason <- msg; a$beta <- NULL; a$probs <- NULL; a'
    '        })'
    '        a$nw <- a$nw + prob_warnings'
    '      }'
    '      answers[[j]] <- a'
    '    }'
    '    store_results(answers, ids)'
    '    if (!is.null(checkpoint_dir)) {'
    '      f <- file.path(checkpoint_dir, sprintf("batch-%09d-%09d.rds", ids[1L], tail(ids, 1L)))'
    '      bootstrap_save(list(signature = signature, first = ids[1L], last = tail(ids, 1L), answers = answers), f)'
    '    }'
    '    done <- tail(ids, 1L)'
    '    cat("Bootstrap", done, "/", n_boot, "; successful:", sum(!nzchar(reasons[seq_len(done)])),'
    '        "; elapsed seconds this run:", round(proc.time()[["elapsed"]] - boot_start, 1), "\n")'
    '    flush.console()'
    '  }'
    '  ok <- which(!nzchar(reasons))'
    '  n_ok <- length(ok); n_fail <- n_boot - n_ok'
    '  usable <- n_ok >= max(50L, ceiling(n_boot * boot_min_valid))'
    '  # Count failures as exceedances, never substitute nominal Wald p-values.'
    '  tail_p <- function(t, obs) (1 + n_fail + sum(t >= obs)) / (n_boot + 1)'
    '  quant <- function(x) unname(quantile(x, probs = c(alpha/2, 1-alpha/2), type = 8))'
    '  om$BootWald <- rep(NA_real_, nrow(om))'
    '  om$p_boot <- rep(NA_real_, nrow(om))'
    '  om$boot_status <- rep(if (usable) "not tested" else "too many failed draws", nrow(om))'
    '  om$inference <- rep("cluster_bootstrap", nrow(om))'
    '  om$n_boot_valid <- rep(n_ok, nrow(om)); om$n_boot_failed <- rep(n_fail, nrow(om))'
    '  if (usable) for (j in seq_len(nrow(om))) {'
    '    ii <- which(pred %in% colnames(X0)[assign == j])'
    '    if (!length(ii)) { om$boot_status[j] <- "no coefficients"; next }'
    '    Z <- sweep(B[ok, ii, drop = FALSE], 2, beta[ii])'
    '    S <- cov(Z)'
    '    ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values'
    '    if (any(!is.finite(ev)) || max(ev) <= 0 || min(ev) <= max(ev) * 1e-10) {'
    '      om$boot_status[j] <- "singular bootstrap covariance"; next'
    '    }'
    '    obs <- sum(beta[ii] * solve(S, beta[ii]))'
    '    stats <- rowSums((Z %*% solve(S)) * Z)'
    '    if (!is.finite(obs) || any(!is.finite(stats))) { om$boot_status[j] <- "nonfinite statistic"; next }'
    '    om$BootWald[j] <- obs'
    '    om$p_boot[j] <- tail_p(stats, obs)'
    '    om$boot_status[j] <- "ok"'
    '  }'
    '  write.csv(om, file.path(mid, "omnibus.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  if (!is.null(adj)) {'
    '    curve <- adj$curve'
    '    curve$se_boot <- curve$lo_boot <- curve$hi_boot <- rep(NA_real_, nrow(curve))'
    '    curve$n_boot_valid <- n_ok; curve$n_boot_failed <- n_fail'
    '    curve$boot_status <- if (usable) "ok" else "too many failed draws"'
    '    if (usable) {'
    '      cp <- PB[ok, , drop = FALSE]'
    '      curve$se_boot <- apply(cp, 2, sd)'
    '      ci <- apply(cp, 2, quant)'
    '      curve$lo_boot <- ci[1L, ]; curve$hi_boot <- ci[2L, ]'
    '    }'
    '    write.csv(curve, file.path(mid, "adjusted_curve.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '    pw <- adj$pairwise'
    '    if (!is.null(pw)) {'
    '      pw$se_boot <- pw$lo_boot <- pw$hi_boot <- pw$p_boot <- rep(NA_real_, nrow(pw))'
    '      if (usable) for (j in seq_len(nrow(pw))) {'
    '        k <- match(pw$category[j], cats)'
    '        ia <- (pw$combo_i[j]-1L)*length(cats)+k'
    '        ib <- (pw$combo_j[j]-1L)*length(cats)+k'
    '        delta <- PB[ok, ia]-PB[ok, ib]'
    '        pw$se_boot[j] <- sd(delta)'
    '        ci <- quant(delta)'
    '        pw$lo_boot[j] <- ci[1L]; pw$hi_boot[j] <- ci[2L]'
    '        pw$p_boot[j] <- tail_p(abs(delta-pw$diff[j]), abs(pw$diff[j]))'
    '      }'
    '      pw$q_boot <- adjust_family(pw$p_boot, pw)'
    '      pw$q_fdr <- pw$q_boot'
    '      pw$inference <- "cluster_bootstrap"'
    '      pw$boot_status <- if (usable) "ok" else "too many failed draws"'
    '      pw$n_boot_valid <- n_ok; pw$n_boot_failed <- n_fail'
    '      write.csv(pw, file.path(mid, "pairwise.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '    }'
    '  }'
    '  d <- data.frame(n_boot_requested = n_boot, n_boot_valid = n_ok, n_boot_failed = n_fail,'
    '                  usable = as.integer(usable), n_units = G, n_strata = length(n_by), min_units_per_stratum = min(n_by),'
    '                  boot_unit = boot_unit, boot_strata = paste(strata, collapse = ";"), n_draws_with_warnings = sum(nw > 0L),'
    '                  n_workers = workers_used, n_boot_resumed = n_resumed, elapsed_sec = proc.time()[["elapsed"]] - boot_start,'
    '                  checkpoint_enabled = as.integer(!is.null(checkpoint_dir)), p_adjust = p_adjust,'
    '                  status = if (usable) "ok" else "too many failed draws", stringsAsFactors = FALSE)'
    '  write.csv(d, file.path(mid, "bootstrap.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  write.csv(data.frame(draw = seq_len(n_boot), success = as.integer(!nzchar(reasons)), n_warnings = nw, reason = reasons), file.path(mid, "bootstrap_draws.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  ft <- table(reasons[nzchar(reasons)])'
    '  write.csv(data.frame(reason = as.character(names(ft)), n = as.integer(ft)), file.path(mid, "bootstrap_failures.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  if (!usable) message("WARNING: insufficient successful bootstrap draws; bootstrap inference withheld")'
    '  invisible(NULL)'
    '}'
    ''
    '# ---------------------------------------------------------------- model comparison guard'
    'if (length(parsed) > 1L && estimator == "REML") {'
    '  random_flags <- vapply(parsed, function(p) !is.null(p$random), logical(1))'
    '  if (any(random_flags)) {'
    '    if (!all(random_flags)) stop("REML mixed fits cannot be compared with fixed-only ML fits; use estimator=ML")'
    '    Xref <- model.matrix(parsed[[1L]]$ffix[-2], data = data_all)'
    '    for (j in seq.int(2L, length(parsed))) {'
    '      Xj <- model.matrix(parsed[[j]]$ffix[-2], data = data_all)'
    '      if (!identical(colnames(Xref), colnames(Xj)) || !identical(dim(Xref), dim(Xj)) ||'
    '          !isTRUE(all.equal(as.vector(Xref), as.vector(Xj), tolerance = 1e-12)))'
    '        stop("REML comparison requires identical fixed-effect designs; use estimator=ML for different fixed effects")'
    '    }'
    '    rm(Xref, Xj)'
    '  }'
    '}'
    '# ---------------------------------------------------------------- fit loop'
    'cmp_rows <- list()'
    'for (i in seq_along(formulas)) {'
    '  mid <- sprintf("m%02d", i)'
    '  dir.create(mid, showWarnings = FALSE)'
    '  pm <- parsed[[i]]'
    '  ffix <- pm$ffix'
    '  rnd <- pm$random'
    '  has_random <- !is.null(rnd)'
    '  dsub <- data_all'
    '  warn_msgs <- character(0)'
    '  Xcheck <- model.matrix(ffix[-2], data = dsub)'
    '  fixed_ctr <- attr(Xcheck, "contrasts")'
    '  if (qr(Xcheck)$rank < ncol(Xcheck)) stop(paste("Rank-deficient fixed-effect design:", formulas[[i]]))'
    ''
    '  cat("\n--- Fitting", mid, ":", formulas[[i]], "\n")'
    '  set.seed(seed + i)'
    '  fit <- withCallingHandlers({'
    '    if (has_random) {'
    '      mblogit(ffix, data = dsub, random = rnd, method = method, estimator = estimator, catCov = cat_cov, contrasts = fixed_ctr,'
    '              control = mmclogit.control(epsilon = ctrl_eps, maxit = ctrl_maxit, trace = ctrl_trace))'
    '    } else {'
    '      mblogit(ffix, data = dsub, contrasts = fixed_ctr,'
    '              control = mclogit.control(epsilon = ctrl_eps, maxit = ctrl_maxit, trace = ctrl_trace))'
    '    }'
    '  }, warning = function(w) {'
    '    warn_msgs <<- c(warn_msgs, conditionMessage(w))'
    '    message("Warning (", mid, "): ", conditionMessage(w))'
    '    invokeRestart("muffleWarning")'
    '  })'
    ''
    '  # Persist actual fixed-design coding even if an older package omits it.'
    '  if (is.null(fit$contrasts) && length(fixed_ctr)) fit$contrasts <- fixed_ctr'
    '  Xsaved <- model.matrix(ffix[-2], data = dsub, contrasts.arg = fit$contrasts)'
    '  if (!identical(colnames(Xsaved), colnames(Xcheck)) ||'
    '      !isTRUE(all.equal(as.vector(Xsaved), as.vector(Xcheck), tolerance = 1e-12)))'
    '    stop("Saved contrasts do not reproduce the fitting design")'
    '  rm(Xsaved)'
    '  sm_txt <- tryCatch(capture.output(print(summary(fit))),'
    '                     error = function(e) paste("summary() failed:", conditionMessage(e)))'
    '  writeLines(enc2utf8(c(paste("Formula:", formulas[[i]]), paste("Reference category:", cats[1]), "", sm_txt)),'
    '             file.path(mid, "summary.txt"), useBytes = TRUE)'
    '  writeLines(enc2utf8(cats), file.path(mid, "categories.txt"), useBytes = TRUE)'
    '  writeLines(enc2utf8(if (length(warn_msgs) > 0) gsub("[\r\n]+", " ", warn_msgs) else character(0)), file.path(mid, "warnings.txt"), useBytes = TRUE)'
    ''
    '  # Fixed effects: Wald inference (asymptotic; approximate under PQL/MQL)'
    '  beta <- coef(fit)'
    '  V <- vcov(fit)'
    '  nm <- names(beta)'
    '  if (is.null(nm) || !all(grepl("~", nm, fixed = TRUE))) stop("Unexpected mblogit coefficient names (expected category~term)")'
    '  se <- sqrt(pmax(diag(V), 0))'
    '  zc <- qnorm(alpha / 2, lower.tail = FALSE)'
    '  fx <- data.frame(term = nm, category = sub("~.*$", "", nm), predictor = sub("^[^~]*~", "", nm),'
    '                   Estimate = unname(beta), SE = unname(se), stringsAsFactors = FALSE)'
    '  if (!all(fx$category %in% cats[-1])) stop("Could not parse response categories from coefficient names")'
    '  fx$z <- ifelse(fx$SE > 0, fx$Estimate / fx$SE, NA_real_)'
    '  fx$p <- 2 * pnorm(-abs(fx$z))'
    '  fx$lo <- fx$Estimate - zc * fx$SE'
    '  fx$hi <- fx$Estimate + zc * fx$SE'
    '  fx$OR <- exp(fx$Estimate)'
    '  fx$OR_lo <- exp(fx$lo)'
    '  fx$OR_hi <- exp(fx$hi)'
    '  write.csv(fx, file.path(mid, "fixef.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  cmap <- coefficient_map(ffix, dsub, fit$contrasts, Xcheck)'
    '  write.csv(cmap, file.path(mid, "coefficient_map.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  rm(Xcheck, cmap)'
    '  om <- joint_wald(fit, ffix, dsub, cats)'
    '  om$p_wald <- om$pValue'
    '  om$inference <- rep(if (has_random) "wald_exploratory" else "wald_asymptotic", nrow(om))'
    '  if (fixed_coding != "sum") message("WARNING: treatment-coded omnibus tests are reference-level logit tests with interactions")'
    '  write.csv(om, file.path(mid, "omnibus.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    ''
    '  # Random-effect (co)variances'
    '  vc_df <- data.frame(block = integer(0), group = character(0), term_1 = character(0), term_2 = character(0),'
    '                      covariance = numeric(0), sd_or_corr = numeric(0), stringsAsFactors = FALSE)'
    '  varcov_min_rel_eig <- NA_real_'
    '  VC <- if (has_random) fit$VarCov else NULL'
    '  if (!is.null(VC)) {'
    '    if (is.matrix(VC)) VC <- list(VC)'
    '    gn <- names(VC)'
    '    if (is.null(gn)) gn <- rep("", length(VC))'
    '    rel <- numeric(length(VC))'
    '    for (b in seq_along(VC)) {'
    '      M <- as.matrix(VC[[b]])'
    '      rn <- rownames(M)'
    '      if (is.null(rn)) rn <- paste0("v", seq_len(nrow(M)))'
    '      sdv <- sqrt(pmax(diag(M), 0))'
    '      for (r in seq_len(nrow(M))) for (c2 in r:ncol(M)) {'
    '        val <- if (r == c2) sdv[r] else M[r, c2] / (sdv[r] * sdv[c2])'
    '        vc_df[nrow(vc_df) + 1, ] <- list(b, gn[b], rn[r], rn[c2], M[r, c2], val)'
    '      }'
    '      ev <- eigen((M + t(M)) / 2, symmetric = TRUE, only.values = TRUE)$values'
    '      rel[b] <- min(ev) / max(abs(ev), .Machine$double.eps)'
    '    }'
    '    varcov_min_rel_eig <- min(rel)'
    '  }'
    '  write.csv(vc_df, file.path(mid, "varcorr.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    ''
    '  aic <- tryCatch(AIC(fit), error = function(e) NA_real_)'
    '  bic <- tryCatch(BIC(fit), error = function(e) NA_real_)'
    '  vcov_min_eig <- tryCatch(min(eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values), error = function(e) NA_real_)'
    '  diag_df <- data.frame('
    '    converged = as.integer(isTRUE(fit$converged)),'
    '    iterations = as.numeric(nz(fit$iter)),'
    '    n_obs = nrow(dsub),'
    '    n_categories = length(cats),'
    '    n_coef = length(beta),'
    '    model_df = as.numeric(nz(fit$model.df)),'
    '    deviance = as.numeric(nz(fit$deviance)),'
    '    AIC = aic,'
    '    BIC = bic,'
    '    vcov_min_eig = vcov_min_eig,'
    '    varcov_min_rel_eig = varcov_min_rel_eig,'
    '    varcov_near_singular = if (is.na(varcov_min_rel_eig)) NA_integer_ else as.integer(varcov_min_rel_eig < 1e-6),'
    '    n_warnings = length(warn_msgs),'
    '    has_random = as.integer(has_random),'
    '    method = if (has_random) method else "ML",'
    '    estimator = if (has_random) estimator else "ML",'
    '    stringsAsFactors = FALSE)'
    '  write.csv(diag_df, file.path(mid, "diagnostics.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '  if (!isTRUE(fit$converged)) message("WARNING: ", mid, " did not converge")'
    ''
    '  cmp_rows[[i]] <- data.frame(model = mid, formula = formulas[[i]], n_obs = nrow(dsub),'
    '                              model_df = diag_df$model_df, deviance = diag_df$deviance,'
    '                              AIC = aic, BIC = bic, has_random = as.integer(has_random),'
    '                              stringsAsFactors = FALSE)'
    ''
    '  saveRDS(fit, file.path(mid, "fit.rds"))'
    ''
    '  adj_result <- NULL; eng <- NULL'
    '  if (i == 1 && (isTRUE(predict_full_table) || length(adj_vars) > 0)) {'
    '    set.seed(seed)'
    '    eng <- make_engine(fit, ffix, dsub, cats, if (length(adj_vars) > 0) n_sim else 0)'
    ''
    '    if (isTRUE(predict_full_table)) {'
    '      N <- nrow(data)'
    '      pred_data <- data'
    '      pred_data[[resp]] <- factor(rep(cats[1], N), levels = cats)   # not used for prediction'
    '      fv <- eng$fvars'
    '      valid <- if (length(fv) > 0) complete.cases(pred_data[, fv, drop = FALSE]) else rep(TRUE, N)'
    '      for (v in intersect(names(eng$xlev), fv)) valid <- valid & (as.character(pred_data[[v]]) %in% eng$xlev[[v]])'
    '      Pm <- matrix(NA_real_, N, length(cats))'
    '      cond <- integer(N)'
    '      vi <- which(valid)'
    '      for (c1 in seq(1, max(length(vi), 1), by = pred_chunk)) {'
    '        if (length(vi) == 0) break'
    '        ii <- vi[c1:min(c1 + pred_chunk - 1, length(vi))]'
    '        Pm[ii, ] <- eng$row_probs(eng$design(pred_data[ii, , drop = FALSE]))'
    '      }'
    '      if (has_random && isTRUE(conditional_full)) {'
    '        av <- setdiff(all.vars(pm$fml), resp)'
    '        seen <- valid & complete.cases(pred_data[, av, drop = FALSE])'
    '        nd <- pred_data'
    '        for (g in pm$groups) {'
    '          gv <- as.character(nd[[g]])'
    '          seen <- seen & (gv %in% levels(dsub[[g]]))'
    '          nd[[g]] <- factor(gv, levels = levels(dsub[[g]]))'
    '        }'
    '        for (v in names(eng$xlev)) if (v %in% names(nd)) nd[[v]] <- factor(as.character(nd[[v]]), levels = eng$xlev[[v]])'
    '        ci <- which(seen)'
    '        ok <- tryCatch({'
    '          for (c1 in seq(1, max(length(ci), 1), by = pred_chunk)) {'
    '            if (length(ci) == 0) break'
    '            ii <- ci[c1:min(c1 + pred_chunk - 1, length(ci))]'
    '            Pc <- as.matrix(predict(fit, newdata = nd[ii, , drop = FALSE], type = "response", conditional = TRUE))'
    '            if (nrow(Pc) != length(ii)) stop("conditional predict() returned the wrong number of rows")'
    '            Pm[ii, ] <- Pc[, cats, drop = FALSE]'
    '            cond[ii] <- 1L'
    '          }'
    '          TRUE'
    '        }, error = function(e) {'
    '          message("Conditional prediction failed (population-level values kept): ", conditionMessage(e))'
    '          FALSE'
    '        })'
    '        if (!ok) {'
    '          cond[] <- 0L'
    '          for (c1 in seq(1, max(length(vi), 1), by = pred_chunk)) {'
    '            if (length(vi) == 0) break'
    '            ii <- vi[c1:min(c1 + pred_chunk - 1, length(vi))]'
    '            Pm[ii, ] <- eng$row_probs(eng$design(pred_data[ii, , drop = FALSE]))'
    '          }'
    '        }'
    '        cat("Full-table prediction: conditional rows =", sum(cond), "; population-level rows =", sum(valid) - sum(cond), "; invalid rows =", sum(!valid), "\n")'
    '      }'
    '      pred_out <- data.frame(row = seq_len(N), valid = as.integer(valid), conditional = cond)'
    '      for (k in seq_along(cats)) pred_out[[paste0("p_", k)]] <- Pm[, k]'
    '      write.csv(pred_out, file.path(mid, "full_predictions.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '    }'
    ''
    '    if (length(adj_vars) > 0) {'
    '      adj_result <- adjusted_table(eng, dsub, adj_vars, file.path(mid, "adjusted_curve.csv"),'
    '                     compute_pairwise = compute_pairwise, pairwise_csv = file.path(mid, "pairwise.csv"))'
    '    }'
    '  }'
    '  if (n_boot > 0) {'
    '    cluster_bootstrap(fit, pm, dsub, cats, om, eng, adj_result, mid)'
    '  }'
    '}'
    ''
    '# ---------------------------------------------------------------- model comparison'
    'if (length(cmp_rows) >= 2) {'
    '  cmp <- do.call(rbind, cmp_rows)'
    '  cmp$delta_AIC <- cmp$AIC - min(cmp$AIC, na.rm = TRUE)'
    '  cmp$delta_BIC <- cmp$BIC - min(cmp$BIC, na.rm = TRUE)'
    '  w <- exp(-0.5 * cmp$delta_AIC)'
    '  cmp$AIC_weight <- w / sum(w, na.rm = TRUE)'
    '  if (any(cmp$has_random == 1)) message("NOTE: AIC/BIC of PQL/MQL fits are based on an approximate (quasi-)likelihood; compare with caution")'
    '  write.csv(cmp, "model_compare.csv", row.names = FALSE, na = "", fileEncoding = "UTF-8")'
    '}'
    ''
    'cat("\nDONE\n")'
    };

r = strjoin(lines, nl);
r = [r nl];

r = strrep(r, '__FIXEDCODING__',  s.fixed_coding);
r = strrep(r, '__PADJUST__', s.p_adjust);
r = strrep(r, '__NBOOT__', sprintf('%d', s.n_boot));
r = strrep(r, '__BOOTMINVALID__', sprintf('%.15g', s.boot_min_valid));
r = strrep(r, '__BOOTPARALLEL__', tf{s.boot_parallel + 1});
r = strrep(r, '__BOOTWORKERS__', sprintf('%d', s.boot_workers));
r = strrep(r, '__BOOTCHECKPOINTEVERY__', sprintf('%d', s.boot_checkpoint_every));
r = strrep(r, '__BOOTRESUME__', tf{s.boot_resume + 1});
r = strrep(r, '__METHOD__',       s.method);
r = strrep(r, '__ESTIMATOR__',    s.estimator);
r = strrep(r, '__CATCOV__',       s.catCov);
r = strrep(r, '__MAXIT__',        sprintf('%d', s.maxit));
r = strrep(r, '__EPSILON__',      sprintf('%.6e', s.epsilon));
r = strrep(r, '__TRACE__',        tf{s.trace + 1});
r = strrep(r, '__NSIM__',         sprintf('%d', s.n_sim));
r = strrep(r, '__SEED__',         sprintf('%d', s.seed));
r = strrep(r, '__ALPHA__',        sprintf('%.17g', s.alpha));
r = strrep(r, '__PREDICTFULL__',  tf{s.predict_full_table + 1});
r = strrep(r, '__CONDFULL__',     tf{s.conditional_full + 1});
r = strrep(r, '__MAXGRID1D__',    sprintf('%d', grid_cfg.max_grid_1d));
r = strrep(r, '__MAXGRIDTOTAL__', sprintf('%d', grid_cfg.max_grid_total));
r = strrep(r, '__MAXPAIRS__',     sprintf('%d', grid_cfg.max_pairs));
end
