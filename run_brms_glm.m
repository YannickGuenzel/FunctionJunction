function results = run_brms_glm(Tbl, model_formulas, distribution, link, adjust_var, prior_from, comp_adjust_var, fit_rows, mcmc_settings, compute_loo)
            %RUN_BRMS_GLM Fit Bayesian regression model(s) in R (brms) from MATLAB.
            %
            % This wrapper writes the input table to CSV, generates an R script that fits one or more
            % brms models, optionally computes LOO (with moment_match / reloo fallbacks), and returns
            % a MATLAB struct containing summaries, fixed effects, optional LOO, and adjusted
            % marginal predictions over 1–2 "adjust_var" predictors.
            %
            % Requirements
            %   - R on PATH (callable as "Rscript")
            %   - R packages: brms, lme4, and loo when requested (auto-installed if missing)
            %   - Optional: cmdstanr (used automatically when available; otherwise brms uses rstan)
            %
            % Syntax
            %   results = run_brms_glm(Tbl, model_formulas, distribution, link)
            %   results = run_brms_glm(Tbl, model_formulas, distribution, link, adjust_var)
            %   results = run_brms_glm(Tbl, model_formulas, distribution, link, adjust_var, prior_from)
            %   results = run_brms_glm(Tbl, model_formulas, distribution, link, adjust_var, prior_from, comp_adjust_var)
            %   results = run_brms_glm(Tbl, model_formulas, distribution, link, adjust_var, prior_from, comp_adjust_var, fit_rows)
            %   results = run_brms_glm(Tbl, model_formulas, distribution, link, adjust_var, prior_from, comp_adjust_var, fit_rows, mcmc_settings)
            %   results = run_brms_glm(Tbl, model_formulas, distribution, link, adjust_var, prior_from, comp_adjust_var, fit_rows, mcmc_settings, compute_loo)
            %
            % Inputs
            %   Tbl
            %     MATLAB table containing all variables referenced by the model formula(s).
            %
            %   model_formulas
            %     One or more model formulas (char/string/cellstr). brms-style syntax is passed through,
            %     e.g. "y ~ x1 + x2 + (1|subj)" or "y | trials(n) ~ x". Multiple formulas are fit and
            %     compared via loo_compare only when compute_loo=true, using shared complete cases.
            %
            %   distribution
            %     Distribution/family name (case-insensitive). Supported:
            %       gaussian (aka "normal"), bernoulli, binomial, poisson, gamma,
            %       negbinomial, negbinomial1, negbinomial2, von_mises (aka "vonmises").
            %     Notes:
            %       * If the formula uses trials() or cbind(), distribution is enforced to binomial.
            %       * Plain "binomial" without trials()/cbind() is treated as bernoulli (0/1 response).
            %
            %   link
            %     Link function name (case-insensitive), passed to brms family constructors.
            %     (e.g., identity, log, logit, inverse, etc. depending on the family).
            %
            %   adjust_var (optional)
            %     Empty, a single variable name, or a 1x2 list of variable names (char/string/cellstr).
            %     If provided, an "adjusted curve" is computed for model 1 by averaging predictions
            %     over the complete-case data while sweeping adjust_var(s):
            %       - factor: uses all levels
            %       - numeric/integer: uses all unique values up to 200 points; otherwise 200 quantiles
            %     For two adjust vars the Cartesian grid must be <= 10,000 combinations.
            %
            %   prior_from (optional)
            %     Informative priors from a previous fit. Provide either:
            %       (a) a results struct returned by this function (preferred), or
            %       (b) a fixef table with columns: term, Estimate, Est_Error (or Est.Error).
            %     Priors are Normal(mean=Estimate, sd=prior_sd_inflate*Est_Error) for b and Intercept.
            %     For multiple formulas, matching is attempted by identical formula strings; otherwise
            %     it falls back to index or the first prior model.
            %
            %   comp_adjust_var (optional)
            %     Boolean flag (default false). If true, and adjust_var is provided (1–2 vars),
            %     compute all ordered pairwise comparisons among the adjusted grid cells using
            %     per-draw marginal predictions on the RESPONSE scale (re_formula=NA).
            %     Results are written to m01/pairwise.csv and returned as results.pairwise.
            %
            %   fit_rows (optional)
            %     Logical vector with one element per row of Tbl. Only rows marked true are used
            %     for model fitting (and LOO if enabled). When explicitly provided, model 1 is
            %     then used to predict all rows of Tbl. If empty/omitted, all rows are used for
            %     fitting and no full-table prediction is performed (original behavior).
            %
            %   mcmc_settings (optional)
            %     Struct overriding any of these fitting controls:
            %       chains, iter, warmup, adapt_delta, max_treedepth, threads
            %     Omitted fields retain the defaults below. Prediction settings such as
            %     ndraws_pred are not changed by this input.
            %
            %   compute_loo (optional)
            %     Scalar logical flag (default false). If true, run pointwise PSIS-LOO,
            %     moment_match/reloo fallbacks, and loo_compare for multiple models.
            %     If false, fitting and prediction are unchanged; LOO outputs are empty.
            %
            % Output
            %   results (struct) with fields:
            %     .temp_dir        - temp folder used (empty if deleted on success)
            %     .formulas        - cellstr of fitted formulas
            %     .distribution    - normalized distribution string
            %     .link            - normalized link string
            %     .adjust_vars     - cellstr of adjust vars used
            %     .r_output        - captured stdout/stderr from Rscript
            %     .models(i)       - struct with .id, .formula, .summary_text, .fixef (table), .loo (table),
            %                        .diagnostics (table: max_rhat, n_divergent, min_neff_ratio)
            %     .loo_compare     - table from loo_compare (if enabled and >=2 models)
            %     .adjusted_curve  - table of adjusted predictions (if adjust_var provided)
            %     .pairwise        - table of ordered pairwise contrasts over the adjusted grid (if requested)
            %     .has_pairwise    - logical indicating whether pairwise contrasts are present
            %     .p_hat           - convenience: adjusted_curve.mean (if available)
            %     .CI_hat          - convenience: [adjusted_curve.lo, adjusted_curve.hi] (if available)
            %     .predictions     - full-table posterior predictions from model 1 (row/mean/lo/hi)
            %     .compute_loo     - whether LOO was requested
            %
            % Examples
            %   % Logistic regression (0/1 outcome)
            %   r = run_brms_glm(T, "y ~ x + (1|subj)", "bernoulli", "logit", "x");
            %
            %   % Binomial regression with trials() syntax
            %   r = run_brms_glm(T, "y | trials(n) ~ x", "binomial", "logit");
            %
            % Notes
            %   - Missing values: R reads the CSV with na.strings including "<missing>/<undefined>".
            %   - Responses are validated for common families (e.g., gamma > 0, bernoulli in {0,1},
            %     count families nonnegative integers, von_mises radians).
            %   - On R errors, the temp folder is preserved and the full R output is included in the error.
            %
            % -------------------- Input defaults --------------------
            if nargin < 4
                error('run_brms_glm requires Tbl, model_formulas, distribution, link.');
            end
            if nargin < 5, adjust_var = []; end
            if nargin < 6, prior_from = []; end
            if nargin < 7, comp_adjust_var = false; end
            if nargin < 8, fit_rows = []; end
            if nargin < 9, mcmc_settings = []; end
            if nargin < 10, compute_loo = false; end

            if ~istable(Tbl)
                error('Tbl must be a MATLAB table.');
            end

            % Validate optional LOO flag
            if isempty(compute_loo), compute_loo = false; end
            if ~(islogical(compute_loo) || isnumeric(compute_loo)) || ...
                    ~isscalar(compute_loo) || ...
                    ~(compute_loo == 0 || compute_loo == 1)
                error('compute_loo must be a scalar logical or 0/1.');
            end
            compute_loo = logical(compute_loo);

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

            % Add temporary fitting indicator to table sent to R
            Tbl.fit_row_brms = double(fit_rows);

            % Normalize comp_adjust_var
            if isempty(comp_adjust_var), comp_adjust_var = false; end
            if ~(islogical(comp_adjust_var) || isnumeric(comp_adjust_var)) || ~isscalar(comp_adjust_var)
                error('comp_adjust_var must be a scalar logical (true/false) or 0/1.');
            end
            comp_adjust_var = logical(comp_adjust_var);


            % Enforce scalar distribution/link to avoid vector logical issues in "if"
            dist_in = string(distribution);
            lnk_in  = string(link);
            if ~isscalar(dist_in) || ~isscalar(lnk_in)
                error('distribution and link must be scalar (char or scalar string).');
            end

            % Normalize formulas
            formulas = normalize_formulas(model_formulas);

            % Validate formulas early
            for i = 1:numel(formulas)
                f = string(formulas{i});
                if count(f, "~") ~= 1
                    error('Each formula must contain exactly one "~". Offending:\n%s', formulas{i});
                end
                rhs = strtrim(extractAfter(f, "~"));
                if startsWith(rhs, "+") || endsWith(rhs, "+")
                    error('Malformed RHS (leading/trailing "+") in formula:\n%s', formulas{i});
                end
                if ~isempty(regexp(rhs, '\+\s*\+', 'once'))
                    error('Malformed RHS (consecutive "+") in formula:\n%s', formulas{i});
                end
            end

            % Normalize dist/link
            dist = lower(strtrim(dist_in));
            dist = strrep(dist, "-", "_");
            dist = regexprep(dist, '\s+', '');
            if dist == "normal"
                dist = "gaussian";
            elseif dist == "vonmises"
                dist = "von_mises";
            end

            lnk  = lower(strtrim(lnk_in));
            lnk  = strrep(lnk, "-", "_");
            lnk  = regexprep(lnk, '\s+', '');

            if dist == "" || lnk == ""
                error('distribution and link must be non-empty.');
            end

            % Normalize adjust vars
            adjVars = normalize_adjust_vars(adjust_var);
            if ~isempty(adjVars)
                if numel(formulas) ~= 1
                    error('adjust_var is only allowed when exactly one formula is provided.');
                end
                % if numel(adjVars) > 2
                %     error('adjust_var may contain at most 2 variable names.');
                % end
                for k = 1:numel(adjVars)
                    if ~ismember(adjVars{k}, Tbl.Properties.VariableNames)
                        error('adjust_var "%s" not found in Tbl.', adjVars{k});
                    end
                end
                if numel(unique(adjVars)) ~= numel(adjVars)
                    error('adjust_var contains duplicate variable names.');
                end

            end
            % Validate comp_adjust_var constraints (pairwise comparisons over adjusted grid)
            if comp_adjust_var
                if isempty(adjVars)
                    error('comp_adjust_var=true requires a non-empty adjust_var (1–2 variables).');
                end
                if numel(adjVars) > 2
                    error('comp_adjust_var=true only supports up to 2 adjust_var predictors.');
                end
                if numel(formulas) ~= 1
                    error('comp_adjust_var=true requires exactly one model formula (same restriction as adjust_var).');
                end
            end


            % ---------------------- MCMC defaults (edit here) ----------------------
            mcmc.chains        = 8;
            mcmc.iter          = 10000;
            mcmc.warmup        = 2500;
            mcmc.seed          = 1234;
            mcmc.adapt_delta   = 0.95;
            mcmc.max_treedepth = 12;
            mcmc.threads       = 2;

            % Optional MCMC overrides
            if ~isempty(mcmc_settings)
                if ~isstruct(mcmc_settings) || ~isscalar(mcmc_settings)
                    error('mcmc_settings must be empty or a scalar struct.');
                end

                allowed_mcmc_fields = { ...
                    'chains', ...
                    'iter', ...
                    'warmup', ...
                    'adapt_delta', ...
                    'max_treedepth', ...
                    'threads'};

                supplied_mcmc_fields = fieldnames(mcmc_settings);
                unknown_mcmc_fields = setdiff(supplied_mcmc_fields, allowed_mcmc_fields);
                if ~isempty(unknown_mcmc_fields)
                    error('Unknown mcmc_settings field(s): %s', ...
                        strjoin(unknown_mcmc_fields, ', '));
                end

                for iM = 1:numel(supplied_mcmc_fields)
                    f = supplied_mcmc_fields{iM};
                    mcmc.(f) = mcmc_settings.(f);
                end
            end

            % Validate MCMC settings
            if ~isnumeric(mcmc.chains) || ~isscalar(mcmc.chains) || ...
                    ~isfinite(mcmc.chains) || mcmc.chains < 1 || mcmc.chains ~= round(mcmc.chains)
                error('mcmc_settings.chains must be a positive integer.');
            end

            if ~isnumeric(mcmc.iter) || ~isscalar(mcmc.iter) || ...
                    ~isfinite(mcmc.iter) || mcmc.iter < 1 || mcmc.iter ~= round(mcmc.iter)
                error('mcmc_settings.iter must be a positive integer.');
            end

            if ~isnumeric(mcmc.warmup) || ~isscalar(mcmc.warmup) || ...
                    ~isfinite(mcmc.warmup) || mcmc.warmup < 0 || mcmc.warmup ~= round(mcmc.warmup)
                error('mcmc_settings.warmup must be a nonnegative integer.');
            end

            if mcmc.warmup >= mcmc.iter
                error('mcmc_settings.warmup must be smaller than mcmc_settings.iter.');
            end

            if ~isnumeric(mcmc.adapt_delta) || ~isscalar(mcmc.adapt_delta) || ...
                    ~isfinite(mcmc.adapt_delta) || mcmc.adapt_delta <= 0 || mcmc.adapt_delta >= 1
                error('mcmc_settings.adapt_delta must be between 0 and 1.');
            end

            if ~isnumeric(mcmc.max_treedepth) || ~isscalar(mcmc.max_treedepth) || ...
                    ~isfinite(mcmc.max_treedepth) || mcmc.max_treedepth < 1 || ...
                    mcmc.max_treedepth ~= round(mcmc.max_treedepth)
                error('mcmc_settings.max_treedepth must be a positive integer.');
            end

            if ~isnumeric(mcmc.threads) || ~isscalar(mcmc.threads) || ...
                    ~isfinite(mcmc.threads) || mcmc.threads < 1 || mcmc.threads ~= round(mcmc.threads)
                error('mcmc_settings.threads must be a positive integer.');
            end

            % adjusted prediction defaults
            mcmc.alpha       = 0.05;    % central interval size (1-alpha)
            mcmc.ndraws_pred = 5000;    % posterior draws used for adjusted curve/full-table prediction
            mcmc.predict_full_table = predict_full_table;
            mcmc.compute_loo = compute_loo;

            % Prediction draws cannot exceed available post-warmup posterior draws
            n_posterior_draws = mcmc.chains * (mcmc.iter - mcmc.warmup);
            if (mcmc.predict_full_table || ~isempty(adjVars)) && ...
                    mcmc.ndraws_pred > n_posterior_draws
                error(['ndraws_pred (%d) exceeds the %d post-warmup posterior draws ' ...
                    'available from the requested MCMC settings. Increase iter, reduce warmup, ' ...
                    'or increase chains.'], ...
                    mcmc.ndraws_pred, n_posterior_draws);
            end

            % ---------------- Prior transfer defaults (edit here) ------------------
            prior_sd_inflate = 2.0;

            % -------------------- Temp folder behavior -----------------------------
            keep_temp_on_success = false;

            % -------------------- Setup temp dir -----------------------------------
            temp_dir = tempname;
            mkdir(temp_dir);
            orig_dir = pwd;
            cleanupObj = onCleanup(@() safe_cd(orig_dir));

            results = struct();
            results.temp_dir = temp_dir;
            results.formulas = formulas;
            results.distribution = char(dist);
            results.link = char(lnk);
            results.adjust_vars = adjVars(:);
            results.r_output = '';
            results.models = struct('id',{},'formula',{},'summary_text',{},'fixef',{},'loo',{},'diagnostics',{});
            results.loo_compare = table();
            results.adjusted_curve = table();
            results.pairwise = table();
            results.has_pairwise = false;
            results.p_hat = [];
            results.CI_hat = [];
            results.predictions = table();
            results.compute_loo = compute_loo;

            success = false;

            try
                % Write data.csv
                data_csv = fullfile(temp_dir, 'data.csv');
                writetable(Tbl, data_csv, 'WriteVariableNames', true);

                % Write formulas.txt
                fml_path = fullfile(temp_dir, 'formulas.txt');
                write_lines(fml_path, formulas);

                % categorical vars: treat MATLAB categorical/string/cellstr as factors in R
                vnames = Tbl.Properties.VariableNames;
                isCat = false(size(vnames));
                for i = 1:numel(vnames)
                    x = Tbl.(vnames{i});
                    isCat(i) = iscategorical(x) || isstring(x) || iscellstr(x);
                end
                cat_names = vnames(isCat);
                cat_path = fullfile(temp_dir, 'categorical_vars.txt');
                write_lines(cat_path, cellstr(string(cat_names(:))));

                % adjust vars file
                adj_path = fullfile(temp_dir, 'adjust_vars.txt');
                write_lines(adj_path, adjVars);

                % Pairwise adjusted-grid comparisons flag (read by R script)
                pair_flag_path = fullfile(temp_dir, 'compute_pairwise.txt');
                if comp_adjust_var
                    write_lines(pair_flag_path, {'1'});
                else
                    write_lines(pair_flag_path, {'0'});
                end


                % Optional: write informative priors derived from a previous fit
                write_prior_overrides(temp_dir, formulas, prior_from, prior_sd_inflate);

                % Ensure required R packages exist
                required_pkgs = {'brms', 'lme4'};
                if compute_loo, required_pkgs{end+1} = 'loo'; end
                check_install_r_packages_matlab(required_pkgs);

                % Build and write R script (once)
                r_script = build_r_script(mcmc, dist, lnk);
                r_path = fullfile(temp_dir, 'run_brms.R');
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

                % Parse outputs
                for i = 1:numel(formulas)
                    mid = sprintf('m%02d', i);
                    mdir = fullfile(temp_dir, mid);

                    mi = struct();
                    mi.id = mid;
                    mi.formula = formulas{i};
                    mi.summary_text = fileread(fullfile(mdir, 'summary.txt'));
                    mi.fixef = readtable(fullfile(mdir, 'fixef.csv'));      % includes term
                    mi.loo = table();
                    if compute_loo
                        mi.loo = readtable(fullfile(mdir, 'loo.csv')); % criterion/Estimate/SE
                    end
                    % MCMC convergence diagnostics written by the R script
                    mi.diagnostics = table();
                    diag_path = fullfile(mdir, 'diagnostics.csv');
                    if exist(diag_path, 'file')
                        mi.diagnostics = readtable(diag_path);
                    end

                    results.models(i) = mi; %#ok<AGROW>
                end

                if compute_loo
                    cmp_path = fullfile(temp_dir, 'loo_compare.csv');
                    if exist(cmp_path, 'file')
                        results.loo_compare = readtable(cmp_path);
                    end
                end

                % adjusted curve (only for first model)
                if ~isempty(adjVars)
                    ac_path = fullfile(temp_dir, 'm01', 'adjusted_curve.csv');
                    if exist(ac_path, 'file')
                        results.adjusted_curve = readtable(ac_path);
                        if ismember('mean', results.adjusted_curve.Properties.VariableNames)
                            results.p_hat = results.adjusted_curve.mean;
                        end
                        if all(ismember({'lo','hi'}, results.adjusted_curve.Properties.VariableNames))
                            results.CI_hat = [results.adjusted_curve.lo, results.adjusted_curve.hi];
                        end
                    end

                    % Pairwise comparisons over the adjusted grid (optional)
                    if comp_adjust_var
                        pw_path = fullfile(temp_dir, 'm01', 'pairwise.csv');
                        if exist(pw_path, 'file')
                            results.pairwise = readtable(pw_path);
                            results.has_pairwise = true;
                        else
                            error('comp_adjust_var=true requested pairwise comparisons, but pairwise.csv was not found at %s.\n\nR output:\n%s', pw_path, results.r_output);
                        end
                    end
                end

                % Full-table posterior predictions from model 1
                pred_path = fullfile(temp_dir, 'm01', 'full_predictions.csv');
                if exist(pred_path, 'file')
                    results.predictions = readtable(pred_path);
                    if height(results.predictions) ~= height(Tbl)
                        error('Number of full-table predictions does not match number of input rows.');
                    end
                end

                success = true;


            catch ME
                % Make sure we are back in the original directory (handled by cleanupObj too)
                safe_cd(orig_dir);
                rethrow(ME);
            end

            % cleanup temp dir on success, unless user chose to keep
            if success && ~keep_temp_on_success
                try
                    rmdir(temp_dir, 's');
                    results.temp_dir = '';
                catch ME
                    warning('Could not delete temp_dir "%s": %s', temp_dir, ME.message);
                end
            end

        end

        % -----------------------------------------------------------------

        function safe_cd(p)
            %SAF_CD Avoid throwing if cd fails during cleanup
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
                return;
            end
            if iscell(model_formulas)
                formulas = cell(size(model_formulas));
                for i = 1:numel(model_formulas)
                    formulas{i} = char(string(model_formulas{i}));
                end
                formulas = formulas(:);
                return;
            end
            error('model_formulas must be char, string, string array, or cell array.');
        end

        % -----------------------------------------------------------------

        function adjVars = normalize_adjust_vars(adjust_var)
            if isempty(adjust_var)
                adjVars = {};
                return;
            end
            if ischar(adjust_var) || isstring(adjust_var)
                s = strtrim(string(adjust_var));
                if s == ""
                    adjVars = {};
                else
                    adjVars = cellstr(s);
                end
                return;
            end
            if iscell(adjust_var)
                tmp = strings(numel(adjust_var), 1);
                for i = 1:numel(adjust_var)
                    tmp(i) = strtrim(string(adjust_var{i}));
                end
                tmp = tmp(tmp ~= "");
                adjVars = cellstr(tmp);
                return;
            end
            error('adjust_var must be empty, char, string, or cell array of names.');
        end

        % -----------------------------------------------------------------

        function write_lines(path, lines)
            fid = fopen(path, 'w');
            if fid < 0, error('Could not open %s for writing', path); end
            if isempty(lines)
                fclose(fid);
                return;
            end
            for i = 1:numel(lines)
                fprintf(fid, '%s\n', char(string(lines{i})));
            end
            fclose(fid);
        end

        % -----------------------------------------------------------------

        function write_prior_overrides(temp_dir, formulas, prior_from, prior_sd_inflate)
            %write_prior_overrides Write per-model prior override tables for the R script.
            %
            % Creates files: priors_m01.csv, priors_m02.csv, ... in temp_dir.
            % Each file contains columns: class, coef, mean, sd

            if nargin < 4 || isempty(prior_sd_inflate)
                prior_sd_inflate = 2.0;
            end
            if isempty(prior_from)
                return;
            end
            if ~isscalar(prior_sd_inflate) || ~isnumeric(prior_sd_inflate) || ~isfinite(prior_sd_inflate) || prior_sd_inflate <= 0
                error('prior_sd_inflate must be a positive finite scalar.');
            end

            nF = numel(formulas);
            fx_cells = cell(nF, 1);

            % --------- Resolve fixef source(s) ---------
            if istable(prior_from)
                if nF ~= 1
                    error('prior_from as a fixef table is only supported when a single formula is provided.');
                end
                fx_cells{1} = prior_from;

            elseif isstruct(prior_from)
                if isfield(prior_from, 'models') && ~isempty(prior_from.models)
                    pm = prior_from.models;

                    % Try to match by formula string, fallback to index, else first.
                    pforms = strings(numel(pm), 1);
                    for j = 1:numel(pm)
                        if isfield(pm(j), 'formula') && ~isempty(pm(j).formula)
                            pforms(j) = strtrim(string(pm(j).formula));
                        else
                            pforms(j) = "";
                        end
                    end

                    for i = 1:nF
                        tf = strtrim(string(formulas{i}));
                        idx = find(pforms == tf, 1, 'first');
                        if isempty(idx)
                            if numel(pm) == nF
                                idx = i;
                            else
                                idx = 1;
                            end
                        end
                        if ~isfield(pm(idx), 'fixef') || ~istable(pm(idx).fixef)
                            error('prior_from.models(%d) does not contain a valid fixef table.', idx);
                        end
                        fx_cells{i} = pm(idx).fixef;
                    end

                elseif isfield(prior_from, 'fixef') && istable(prior_from.fixef)
                    if nF ~= 1
                        error('prior_from.fixef provided but multiple formulas requested; provide prior_from.models array instead.');
                    end
                    fx_cells{1} = prior_from.fixef;
                else
                    error('Unsupported prior_from struct. Expected fields .models(i).fixef or .fixef.');
                end
            else
                error('prior_from must be empty, a results struct from this wrapper, or a fixef table.');
            end

            % --------- Write priors_mXX.csv for each model ---------
            for i = 1:nF
                fx = fx_cells{i};
                if isempty(fx)
                    continue;
                end
                if ~istable(fx)
                    error('Internal error: fixef is not a table for model %d.', i);
                end

                % Required columns
                if ~ismember('term', fx.Properties.VariableNames)
                    if ismember('Term', fx.Properties.VariableNames)
                        fx.term = fx.Term;
                    else
                        error('prior_from fixef must contain a "term" column.');
                    end
                end
                if ~ismember('Estimate', fx.Properties.VariableNames)
                    error('prior_from fixef must contain an "Estimate" column.');
                end
                sdCol = '';
                if ismember('Est_Error', fx.Properties.VariableNames)
                    sdCol = 'Est_Error';
                elseif ismember('Est.Error', fx.Properties.VariableNames)
                    sdCol = 'Est.Error';
                elseif ismember('EstError', fx.Properties.VariableNames)
                    sdCol = 'EstError';
                else
                    error('prior_from fixef must contain an "Est_Error" (posterior SD) column.');
                end

                terms = string(fx.term);
                mu = double(fx.Estimate);
                sd = double(fx.(sdCol));

                % Inflate SDs to allow condition differences
                sd = prior_sd_inflate .* sd;
                sd(~isfinite(sd) | sd <= 0) = NaN;
                mu(~isfinite(mu)) = NaN;

                % Drop malformed rows
                ok = isfinite(mu) & isfinite(sd);
                terms = terms(ok);
                mu = mu(ok);
                sd = sd(ok);

                cls = repmat("b", numel(terms), 1);
                coef = terms;
                isInt = (terms == "Intercept");
                cls(isInt) = "Intercept";
                coef(isInt) = "";

                pri_tbl = table(cls, coef, mu, sd, 'VariableNames', {'class','coef','mean','sd'});
                out_csv = fullfile(temp_dir, sprintf('priors_m%02d.csv', i));
                writetable(pri_tbl, out_csv);
            end
        end

        % -----------------------------------------------------------------

        function check_install_r_packages_matlab(pkgs)
            checkFile = [tempname, '_check_pkgs.R'];
            fid = fopen(checkFile, 'w');
            if fid < 0, error('Failed to create temp R script for package check.'); end

            fprintf(fid, 'pkgs <- c(%s)\n', strjoin(cellfun(@(s) ['"', s, '"'], pkgs, 'UniformOutput', false), ', '));
            fprintf(fid, 'missing <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]\n');
            fprintf(fid, 'if (length(missing) == 0) {\n');
            fprintf(fid, '  cat("ALL_INSTALLED")\n');
            fprintf(fid, '} else {\n');
            fprintf(fid, '  cat("MISSING:", paste(missing, collapse=", "), "\\n")\n');
            fprintf(fid, '  options(repos=c(CRAN="https://cloud.r-project.org"))\n');
            fprintf(fid, '  install.packages(missing, dependencies=TRUE)\n');
            fprintf(fid, '  still_missing <- missing[!sapply(missing, requireNamespace, quietly=TRUE)]\n');
            fprintf(fid, '  if (length(still_missing) > 0) stop(paste("FAILED_INSTALL:", paste(still_missing, collapse=", ")))\n');
            fprintf(fid, '  cat("INSTALLED_NOW")\n');
            fprintf(fid, '}\n');
            fclose(fid);

            [st, out] = system(sprintf('Rscript "%s" 2>&1', checkFile));
            if exist(checkFile, 'file'), delete(checkFile); end
            if st ~= 0
                error('Failed to check/install required R packages. Output:\n%s', out);
            end
        end

        % -----------------------------------------------------------------

        function r = build_r_script(mcmc, dist, lnk)
            % R script generator using token replacement and real newlines.
            % Avoids MATLAB sprintf on R code, so "%in%" is safe.

            nl = newline;

            dist_s   = char(lower(strtrim(string(dist))));
            link_s   = char(lower(strtrim(string(lnk))));
            alpha_s  = sprintf('%.6f', mcmc.alpha);
            ndraws_s = sprintf('%d',   mcmc.ndraws_pred);
            if mcmc.predict_full_table
                predict_full_s = 'TRUE';
            else
                predict_full_s = 'FALSE';
            end

            seed_s   = sprintf('%d',   mcmc.seed);
            chains_s = sprintf('%d',   mcmc.chains);
            iter_s   = sprintf('%d',   mcmc.iter);
            warmup_s = sprintf('%d',   mcmc.warmup);
            adapt_s  = sprintf('%.4f', mcmc.adapt_delta);
            depth_s  = sprintf('%d',   mcmc.max_treedepth);
            threads_s = sprintf('%d',   mcmc.threads);
            if mcmc.compute_loo
                compute_loo_s = 'TRUE';
            else
                compute_loo_s = 'FALSE';
            end

            % Cap numeric adjust-var grids (factor grids remain full)
            max_grid_1d_s = sprintf('%d', 500);

            max_grid_total_s = sprintf('%d', 20000);

            lines = {
                'suppressPackageStartupMessages(library(brms))'
                'compute_loo <- __COMPUTELOO__'
                'if (isTRUE(compute_loo)) suppressPackageStartupMessages(library(loo))'
                'suppressPackageStartupMessages(library(lme4))'
                'options(mc.cores = max(1, parallel::detectCores(logical = FALSE)))'
                ''
                '# Important: treat MATLAB-missing serialized strings as NA'
                'data <- read.csv("data.csv", check.names = FALSE, stringsAsFactors = FALSE,'
                '                 na.strings = c("NA","NaN","<missing>","<undefined>",""))'
                'formulas <- readLines("formulas.txt", warn = FALSE)'
                'formulas <- trimws(formulas)'
                'formulas <- formulas[nzchar(formulas)]'
                'if (length(formulas) == 0) stop("No formulas provided")'
                ''
                'cat_vars <- readLines("categorical_vars.txt", warn = FALSE)'
                'cat_vars <- trimws(cat_vars)'
                'cat_vars <- cat_vars[nzchar(cat_vars)]'
                'for (v in cat_vars) if (v %in% names(data)) data[[v]] <- as.factor(data[[v]])'
                ''
                'adj_vars <- readLines("adjust_vars.txt", warn = FALSE)'
                'adj_vars <- trimws(adj_vars)'
                'adj_vars <- adj_vars[nzchar(adj_vars)]'
                ''
                '# Toggle adjusted-grid pairwise comparisons (requested by MATLAB wrapper)'
                'compute_pairwise <- FALSE'
                'if (file.exists("compute_pairwise.txt")) {'
                '  compute_pairwise <- trimws(readLines("compute_pairwise.txt", warn=FALSE))[1] == "1"'
                '}'
                ''
                '# Backend selection: cmdstanr if available else rstan'
                'backend <- "rstan"'
                'if (requireNamespace("cmdstanr", quietly=TRUE)) {'
                '  ver <- tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error=function(e) NA)'
                '  if (!is.na(ver)) backend <- "cmdstanr"'
                '}'
                ''
                'dist <- "__DIST__"'
                'lnk  <- "__LINK__"'
                'max_grid_1d <- __MAXGRID1D__'
                'max_grid_total <- __MAXGRIDTOTAL__'
                'max_pairs <- 200000'
                ''
                '# Family mapping + safety checks:'
                '# - trials() or cbind() implies binomial; we enforce it'
                '# - plain binomial without trials/cbind is treated as bernoulli'
                'make_family <- function(dist, lnk, fml) {'
                '  dist <- tolower(trimws(dist))'
                '  dist <- gsub("-", "_", dist)'
                '  lnk  <- tolower(trimws(lnk))'
                '  lnk  <- gsub("-", "_", lnk)'
                '  lhs <- fml[[2]]'
                '  has_trials <- FALSE'
                '  has_cbind  <- FALSE'
                '  contains_trials <- function(expr) {'
                '    if (!is.call(expr)) return(FALSE)'
                '    if (identical(expr[[1]], as.name("trials"))) return(TRUE)'
                '    any(vapply(as.list(expr)[-1L], contains_trials, logical(1)))'
                '  }'
                '  if (is.call(lhs) && identical(lhs[[1]], as.name("|"))) {'
                '    has_trials <- contains_trials(lhs[[3]])'
                '    lhs <- lhs[[2]]'
                '  }'
                '  if (is.call(lhs) && identical(lhs[[1]], as.name("cbind"))) {'
                '    has_cbind <- TRUE'
                '  }'
                '  # Enforce binomial when trials/cbind are used'
                '  if (has_trials || has_cbind) {'
                '    if (dist %in% c("bernoulli","binomial")) dist <- "binomial"'
                '    else stop("Formula uses trials() or cbind(), which requires distribution=binomial/bernoulli.")'
                '  }'
                '  # Treat plain binomial without trials/cbind as bernoulli for scalar 0/1 responses'
                '  fam_dist <- dist'
                '  if (dist == "binomial" && !(has_trials || has_cbind)) fam_dist <- "bernoulli"'
                '  if (dist == "bernoulli" &&  (has_trials || has_cbind)) fam_dist <- "binomial"'
                '  fam <- switch('
                '    fam_dist,'
                '    "bernoulli"     = bernoulli(link = lnk), '
                '    "binomial"      = binomial(link = lnk), '
                '    "poisson"       = poisson(link = lnk), '
                '    "gaussian"      = gaussian(link = lnk), '
                '    "gamma"         = Gamma(link = lnk), '
                '    "negbinomial"   = negbinomial(link = lnk), '
                '    "negbinomial1"  = negbinomial1(link = lnk), '
                '    "negbinomial2"  = negbinomial2(link = lnk), '
                '    "von_mises"     = von_mises(link = lnk), '
                '    stop(paste("Unsupported distribution:", fam_dist))'
                '  )'
                '  list(fam=fam, fam_dist=fam_dist, has_trials=has_trials, has_cbind=has_cbind)'
                '}'
                ''
                '# Priors: generic weakly-informative (can be overridden via priors_mXX.csv)'
                'pri_int_default <- prior(student_t(3, 0, 5), class = "Intercept")'
                'pri_base <- c('
                '  prior(normal(0, 2.5), class = "b"), '
                '  prior(exponential(1), class = "sd")'
                ')'
                'prior_for <- function(fam_dist, include_intercept = TRUE) {'
                '  pri <- pri_base'
                '  if (include_intercept) pri <- c(pri_int_default, pri)'
                '  if (fam_dist == "von_mises") pri <- c(pri, prior(exponential(1), class = "kappa"))'
                '  pri'
                '}'
                ''
                '# Deduplicate priors by target parameter (brms errors on duplicates)'
                'dedupe_priors <- function(pri) {'
                '  df <- as.data.frame(pri)'
                '  key_cols <- intersect(c("class","coef","group","resp","dpar","nlpar","lb","ub"), names(df))'
                '  if (length(key_cols) == 0) return(pri)'
                '  key <- do.call(paste, c(df[key_cols], sep="|"))'
                '  keep <- !duplicated(key, fromLast=TRUE)'
                '  df2 <- df[keep, , drop=FALSE]'
                '  class(df2) <- c("brmsprior", class(df2))'
                '  df2'
                '}'
                ''
                'alpha <- __ALPHA__'
                'ndraws_pred <- __NDRAWS__'
                'predict_full_table <- __PREDICTFULL__'
                'loo_list <- list()'
                ''
                '# Response extraction (handles y | trials(n))'
                'get_resp_name <- function(fml) {'
                '  lhs <- fml[[2]]'
                '  if (is.call(lhs) && identical(lhs[[1]], as.name("|"))) lhs <- lhs[[2]]'
                '  if (is.name(lhs)) return(as.character(lhs))'
                '  if (is.call(lhs) && identical(lhs[[1]], as.name("cbind"))) return(NA_character_)'
                '  as.character(lhs)'
                '}'
                ''
                '# Validators'
                'wrap_pi <- function(x) atan2(sin(x), cos(x))'
                'validate_response <- function(fam_dist, y) {'
                '  if (fam_dist == "bernoulli") {'
                '    if (any(is.na(y))) stop("Bernoulli response contains NA after filtering")'
                '    if (any(!(y %in% c(0, 1)))) stop("Bernoulli requires 0/1 response")'
                '  } else if (fam_dist == "poisson" || grepl("^negbinomial", fam_dist)) {'
                '    if (any(is.na(y))) stop(paste(fam_dist, "response contains NA after filtering"))'
                '    if (any(y < 0) || any(abs(y - round(y)) > 1e-8)) stop(paste(fam_dist, "requires nonnegative integers"))'
                '  } else if (fam_dist == "gamma") {'
                '    if (any(is.na(y))) stop("Gamma response contains NA after filtering")'
                '    if (any(y <= 0)) stop("Gamma requires strictly positive response")'
                '  } else if (fam_dist == "von_mises") {'
                '    if (any(is.na(y))) stop("von_mises response contains NA after filtering")'
                '    if (!is.numeric(y)) stop("von_mises requires numeric response in radians")'
                '    y <- wrap_pi(y)'
                '    if (any(y < -pi-1e-6 | y > pi+1e-6)) stop("von_mises response must be in [-pi, pi] after wrap")'
                '  }'
                '}'
                ''
                '# Circular summaries'
                'row_circ_mean <- function(theta_mat) {'
                '  theta_mat <- as.matrix(theta_mat)'
                '  atan2(rowMeans(sin(theta_mat)), rowMeans(cos(theta_mat)))'
                '}'
                'circ_summary <- function(theta_draws, alpha) {'
                '  theta_draws <- as.numeric(theta_draws)'
                '  mu <- atan2(mean(sin(theta_draws)), mean(cos(theta_draws)))'
                '  dev <- wrap_pi(theta_draws - mu)'
                '  qs <- as.numeric(quantile(dev, probs=c(alpha/2, 1-alpha/2), names=FALSE, type=8))'
                '  lo <- wrap_pi(mu + qs[1])'
                '  hi <- wrap_pi(mu + qs[2])'
                '  list(mean=mu, lo=lo, hi=hi, mean_deg=mu*180/pi, lo_deg=lo*180/pi, hi_deg=hi*180/pi, crosses_wrap=as.integer(lo > hi))'
                '}'
                ''
                '# Grid selection: factor levels, else numeric grid capped via quantiles'
                'grid_for <- function(x) {'
                '  if (is.factor(x)) return(list(type="factor", grid=levels(x)))'
                '  if (is.numeric(x) || is.integer(x)) {'
                '    ux <- sort(unique(x))'
                '    if (length(ux) <= max_grid_1d) return(list(type="numeric", grid=ux))'
                '    qs <- unique(as.numeric(quantile(x, probs=seq(0, 1, length.out=max_grid_1d), names=FALSE, type=8, na.rm=TRUE)))'
                '    qs <- sort(qs)'
                '    return(list(type="numeric", grid=qs))'
                '  }'
                '  stop("adjust_var must be factor or numeric/integer")'
                '}'
                ''
                '# Standardized adjusted table for linear/probability AND circular (von_mises)'
                'adjusted_table <- function(fit, dsub, adj_vars, fam_dist, out_csv, compute_pairwise=FALSE, pairwise_csv=NULL) {'
                '  if (length(adj_vars) == 0) return(invisible(NULL))'
                '  if (!all(adj_vars %in% names(dsub))) stop("adjust_vars not all found in data")'
                '  is_circ <- identical(fam_dist, "von_mises")'
                ''
                '  set_col <- function(nd, var, val, g) {'
                '    if (g$type == "factor") nd[[var]] <- factor(val, levels=levels(dsub[[var]])) else nd[[var]] <- as.numeric(val)'
                '    nd'
                '  }'
                ''
                '  summarize_linear <- function(ep_mat) {'
                '    d <- rowMeans(ep_mat)'
                '    list(draws=d, mean=mean(d), lo=as.numeric(quantile(d, alpha/2, names=FALSE, type=8)), hi=as.numeric(quantile(d, 1-alpha/2, names=FALSE, type=8)))'
                '  }'
                ''
                '  summarize_circular <- function(mu_mat) {'
                '    mu_mat <- wrap_pi(mu_mat)'
                '    mu_bar <- row_circ_mean(mu_mat)'
                '    s <- circ_summary(mu_bar, alpha)'
                '    s$draws <- mu_bar'
                '    s'
                '  }'
                ''
                '  # Per-variable grids'
                '  g_list <- vector("list", length(adj_vars))'
                '  names(g_list) <- adj_vars'
                '  grid_list <- vector("list", length(adj_vars))'
                '  names(grid_list) <- adj_vars'
                '  for (j in seq_along(adj_vars)) {'
                '    v <- adj_vars[j]'
                '    g <- grid_for(dsub[[v]])'
                '    g_list[[v]] <- g'
                '    grid_list[[v]] <- g$grid'
                '  }'
                ''
                '  grid_df <- do.call(expand.grid, c(grid_list, list(KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)))'
                '  K <- nrow(grid_df)'
                '  if (K > max_grid_total) stop(paste("adjust_var grid too large:", K, "combinations. Reduce unique values or rely on the capped numeric grid."))'
                '  out <- vector("list", K)'
                '  store_draws <- NULL'
                '  if (isTRUE(compute_pairwise)) store_draws <- vector("list", K)'
                ''
                '  for (i in seq_len(K)) {'
                '    nd <- dsub'
                '    row_vals <- vector("list", length(adj_vars))'
                '    names(row_vals) <- adj_vars'
                '    for (j in seq_along(adj_vars)) {'
                '      v <- adj_vars[j]'
                '      g <- g_list[[v]]'
                '      val <- grid_df[[v]][i]'
                '      nd <- set_col(nd, v, val, g)'
                '      if (g$type == "factor") row_vals[[v]] <- as.character(val) else row_vals[[v]] <- as.numeric(val)'
                '    }'
                ''
                '    if (!is_circ) {'
                '      ep <- posterior_epred(fit, newdata=nd, re_formula=NA, ndraws=ndraws_pred, transform=TRUE)'
                '      s <- summarize_linear(ep)'
                '      if (isTRUE(compute_pairwise)) store_draws[[i]] <- s$draws'
                '      out[[i]] <- data.frame(row_vals, mean=s$mean, lo=s$lo, hi=s$hi, stringsAsFactors=FALSE, check.names=FALSE)'
                '    } else {'
                '      mu <- posterior_linpred(fit, newdata=nd, re_formula=NA, dpar="mu", transform=TRUE, ndraws=ndraws_pred)'
                '      s <- summarize_circular(mu)'
                '      if (isTRUE(compute_pairwise)) store_draws[[i]] <- s$draws'
                '      out[[i]] <- data.frame(row_vals, mean=s$mean, lo=s$lo, hi=s$hi, mean_deg=s$mean_deg, lo_deg=s$lo_deg, hi_deg=s$hi_deg, crosses_wrap=s$crosses_wrap, stringsAsFactors=FALSE, check.names=FALSE)'
                '    }'
                '  }'
                ''
                '  df <- do.call(rbind, out)'
                '  write.csv(df, out_csv, row.names=FALSE)'
                ''
                '  # Optional: ordered pairwise comparisons among adjusted grid cells'
                '  #   - Uses per-draw marginal expected values on the RESPONSE scale (re_formula=NA)'
                '  #   - "p-value-like" metrics are Bayesian tail-probabilities of the per-draw contrasts'
                '  if (isTRUE(compute_pairwise)) {'
                '    if (length(adj_vars) == 0) stop("compute_pairwise requires non-empty adj_vars")'
                '    if (length(adj_vars) > 2) stop("compute_pairwise only supports up to 2 adj_vars")'
                '    if (is.null(pairwise_csv) || !nzchar(pairwise_csv)) pairwise_csv <- "pairwise.csv"'
                '    K <- nrow(grid_df)'
                '    if (K < 2) stop("Need at least 2 adjusted grid cells for pairwise comparisons")'
                '    n_pairs <- K * (K - 1)'
                '    if (n_pairs > max_pairs) {'
                '      stop(paste0("Pairwise comparisons would create ", n_pairs, " ordered pairs, exceeding max_pairs=", max_pairs, ". ",'
                '                  "Reduce grid size (fewer unique numeric values, rely on the quantile-capped grid, etc.)."))'
                '    }'
                ''
                '    make_label <- function(ii) {'
                '      parts <- character(length(adj_vars))'
                '      for (j in seq_along(adj_vars)) {'
                '        v <- adj_vars[j]'
                '        parts[j] <- paste0(v, "=", as.character(grid_df[[v]][ii]))'
                '      }'
                '      paste(parts, collapse=",")'
                '    }'
                '    label_vec <- vapply(seq_len(K), make_label, character(1))'
                ''
                '    pairs <- expand.grid(combo_i=seq_len(K), combo_j=seq_len(K), KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)'
                '    pairs <- pairs[pairs$combo_i != pairs$combo_j, , drop=FALSE]'
                '    P <- nrow(pairs)'
                ''
                '    diff_mean <- numeric(P); diff_sd <- numeric(P); diff_lo <- numeric(P); diff_hi <- numeric(P)'
                '    p_gt0 <- numeric(P); p_lt0 <- numeric(P); p_two_sided <- numeric(P)'
                '    p_normapprox <- rep(NA_real_, P)'
                '    n_draws <- integer(P)'
                '    if (is_circ) {'
                '      diff_mean_deg <- numeric(P); diff_lo_deg <- numeric(P); diff_hi_deg <- numeric(P); diff_sd_deg <- numeric(P)'
                '    }'
                ''
                '    for (k in seq_len(P)) {'
                '      i <- pairs$combo_i[k]'
                '      j <- pairs$combo_j[k]'
                '      di <- store_draws[[i]]'
                '      dj <- store_draws[[j]]'
                '      if (!is_circ) {'
                '        d <- di - dj'
                '        diff_mean[k] <- mean(d)'
                '        diff_sd[k] <- sd(d)'
                '        diff_lo[k] <- as.numeric(quantile(d, alpha/2, names=FALSE, type=8))'
                '        diff_hi[k] <- as.numeric(quantile(d, 1-alpha/2, names=FALSE, type=8))'
                '        p_gt0[k] <- mean(d > 0)'
                '        p_lt0[k] <- mean(d < 0)'
                '        p_two_sided[k] <- 2 * min(p_gt0[k], p_lt0[k])'
                '        if (is.finite(diff_sd[k]) && diff_sd[k] > 0) {'
                '          p_normapprox[k] <- 2*(1 - pnorm(abs(diff_mean[k] / diff_sd[k])))'
                '        }'
                '        n_draws[k] <- length(d)'
                '      } else {'
                '        raw <- di - dj'
                '        d <- atan2(sin(raw), cos(raw))  # wrap to (-pi, pi]'
                '        s_sin <- mean(sin(d)); s_cos <- mean(cos(d))'
                '        diff_mean[k] <- atan2(s_sin, s_cos)'
                '        R <- sqrt(s_cos^2 + s_sin^2)'
                '        R <- min(max(R, 1e-12), 1)'
                '        diff_sd[k] <- sqrt(-2*log(R))  # dispersion approximation'
                '        unwrapped <- diff_mean[k] + atan2(sin(d - diff_mean[k]), cos(d - diff_mean[k]))'
                '        diff_lo[k] <- as.numeric(quantile(unwrapped, alpha/2, names=FALSE, type=8))'
                '        diff_hi[k] <- as.numeric(quantile(unwrapped, 1-alpha/2, names=FALSE, type=8))'
                '        p_gt0[k] <- mean(d > 0)'
                '        p_lt0[k] <- mean(d < 0)'
                '        p_two_sided[k] <- 2 * min(p_gt0[k], p_lt0[k])'
                '        n_draws[k] <- length(d)'
                '        diff_mean_deg[k] <- diff_mean[k] * 180/pi'
                '        diff_lo_deg[k]   <- diff_lo[k] * 180/pi'
                '        diff_hi_deg[k]   <- diff_hi[k] * 180/pi'
                '        diff_sd_deg[k]   <- diff_sd[k] * 180/pi'
                '      }'
                '    }'
                ''
                '    q_fdr <- p.adjust(p_two_sided, method="BH")'
                ''
                '    res <- pairs'
                '    res$label_i <- label_vec[res$combo_i]'
                '    res$label_j <- label_vec[res$combo_j]'
                '    for (v in adj_vars) {'
                '      res[[paste0(v, "_i")]] <- grid_df[[v]][res$combo_i]'
                '      res[[paste0(v, "_j")]] <- grid_df[[v]][res$combo_j]'
                '    }'
                '    res$diff_mean <- diff_mean'
                '    res$diff_sd <- diff_sd'
                '    res$diff_lo <- diff_lo'
                '    res$diff_hi <- diff_hi'
                '    res$p_gt0 <- p_gt0'
                '    res$p_lt0 <- p_lt0'
                '    res$p_two_sided <- p_two_sided'
                '    res$q_fdr <- q_fdr'
                '    res$p_normapprox <- p_normapprox'
                '    res$n_draws <- n_draws'
                '    if (is_circ) {'
                '      res$diff_mean_deg <- diff_mean_deg'
                '      res$diff_lo_deg <- diff_lo_deg'
                '      res$diff_hi_deg <- diff_hi_deg'
                '      res$diff_sd_deg <- diff_sd_deg'
                '    }'
                '    write.csv(res, pairwise_csv, row.names=FALSE)'
                '  }'
                ' }'
                ''
                '# Build a shared complete-case fitting dataset for ALL formulas (required for valid loo_compare)'
                'fml_objs <- lapply(formulas, as.formula)'
                'vars_all <- unique(unlist(lapply(fml_objs, all.vars)))'
                'missing_vars <- setdiff(vars_all, names(data))'
                'if (length(missing_vars) > 0) stop(paste("Variables missing from data:", paste(missing_vars, collapse=", ")))'
                ''
                '# Select only requested fitting rows'
                'data_fit <- data[data$fit_row_brms == 1, , drop=FALSE]'
                ''
                '# Complete-case filtering is applied only to fitting rows'
                'missing_counts <- sapply(vars_all, function(v) sum(is.na(data_fit[[v]])))'
                'cat("Fitting rows:", nrow(data_fit), "of", nrow(data), "\n")'
                'cat("Missing counts in fitting data (nonzero only):\n")'
                'print(missing_counts[missing_counts > 0])'
                'data_all <- data_fit[complete.cases(data_fit[, vars_all, drop=FALSE]), , drop=FALSE]'
                'data_all <- droplevels(data_all)'
                'cat("Complete fitting rows:", nrow(data_all), "\n")'
                'if (nrow(data_all) == 0) stop("No complete fitting cases")'
                ''
                'for (i in seq_along(formulas)) {'
                '  mid <- sprintf("m%02d", i)'
                '  dir.create(mid, showWarnings=FALSE)'
                ''
                '  fml <- as.formula(formulas[[i]])'
                '  mf <- make_family(dist, lnk, fml)'
                '  fam <- mf$fam'
                '  fam_dist <- mf$fam_dist'
                '  has_cbind <- mf$has_cbind'
                ''
                '  dsub <- data_all'
                ''
                '  # Validate / coerce response where applicable'
                '  if (!has_cbind) {'
                '    yname <- get_resp_name(fml)'
                '    if (is.na(yname) || !nzchar(yname)) stop("Could not determine scalar response variable name")'
                '    if (!yname %in% names(dsub)) stop(paste("Response not found:", yname))'
                '    y <- dsub[[yname]]'
                '    if (is.logical(y)) y <- as.numeric(y)'
                '    if (is.factor(y))  y <- suppressWarnings(as.numeric(as.character(y)))'
                '    if (!is.numeric(y) && !is.integer(y)) y <- suppressWarnings(as.numeric(y))'
                '    if (any(is.na(y))) stop(paste("Response has NA/non-numeric after coercion:", yname))'
                '    if (fam_dist == "von_mises") y <- wrap_pi(y)'
                '    dsub[[yname]] <- y'
                '    validate_response(fam_dist, y)'
                '  } else {'
                '    # cbind() response requires binomial family (already enforced in make_family)'
                '    if (fam_dist != "binomial") stop("cbind() response requires distribution=binomial/bernoulli (enforced to binomial)")'
                '  }'
                ''
                '  # Priors (optionally overridden via priors_mXX.csv written by the MATLAB wrapper)'
                '  pfile <- sprintf("priors_%s.csv", mid)'
                '  pdat <- NULL'
                '  if (file.exists(pfile)) {'
                '    pdat <- tryCatch(read.csv(pfile, stringsAsFactors=FALSE), error=function(e) { message("Failed to read ", pfile, ": ", e$message); NULL })'
                '    if (!is.null(pdat) && nrow(pdat) > 0) {'
                '      req <- c("class","coef","mean","sd")'
                '      if (!all(req %in% names(pdat))) {'
                '        message("Ignoring custom priors in ", pfile, ": required columns are class, coef, mean, sd")'
                '        pdat <- NULL'
                '      }'
                '    }'
                '    if (!is.null(pdat) && nrow(pdat) > 0) {'
                '      # normalize class/coef and drop duplicates (brms forbids duplicated prior specs)'
                '      pdat$class <- as.character(pdat$class)'
                '      pdat$coef  <- ifelse(is.na(pdat$coef), "", as.character(pdat$coef))'
                '      cls_l <- tolower(pdat$class)'
                '      pdat$class[cls_l == "intercept"] <- "Intercept"'
                '      pdat$class[cls_l == "b"] <- "b"'
                '      key0 <- paste(pdat$class, pdat$coef, sep="|")'
                '      pdat <- pdat[!duplicated(key0, fromLast=TRUE), , drop=FALSE]'
                '    }'
                '    if (!is.null(pdat) && nrow(pdat) > 0) {'
                '      gp <- get_prior(fml, data = dsub, family = fam)'
                '      gp$coef <- ifelse(is.na(gp$coef), "", as.character(gp$coef))'
                '      pdat$coef <- ifelse(is.na(pdat$coef), "", as.character(pdat$coef))'
                '      gp_key <- paste(gp$class, gp$coef, sep="|")'
                '      pd_key <- paste(pdat$class, pdat$coef, sep="|")'
                '      keep <- pd_key %in% gp_key'
                '      if (any(!keep)) {'
                '        message("Dropping non-matching custom priors from ", pfile, ":")'
                '        message(paste(pd_key[!keep], collapse=", "))'
                '      }'
                '      pdat <- pdat[keep, , drop=FALSE]'
                '      if (nrow(pdat) == 0) pdat <- NULL'
                '    }'
                '  }'
                '  has_int_override <- (!is.null(pdat) && any(tolower(pdat$class) == "intercept"))'
                '  pri <- prior_for(fam_dist, include_intercept = !has_int_override)'
                '  if (!is.null(pdat)) {'
                '    for (j in seq_len(nrow(pdat))) {'
                '      mu <- as.numeric(pdat$mean[j])'
                '      sd <- as.numeric(pdat$sd[j])'
                '      if (!is.finite(mu) || !is.finite(sd) || sd <= 0) next'
                '      if (pdat$class[j] == "Intercept") {'
                '        pstr <- sprintf("normal(%g, %g)", mu, sd)'
                '        pri <- c(pri, set_prior(pstr, class = "Intercept"))'
                '      } else if (pdat$class[j] == "b") {'
                '        pstr <- sprintf("normal(%g, %g)", mu, sd)'
                '        pri <- c(pri, set_prior(pstr, class = "b", coef = pdat$coef[j]))'
                '      }'
                '    }'
                '  }'
                ''
                '  # Final safety: remove duplicate prior targets (keep last)'
                '  pri <- dedupe_priors(pri)'
                ''
                '  cat("\n--- Fitting", mid, ":", formulas[[i]], "\n")'
                '  set.seed(__SEED__ + i)'
                ''
                '  fit <- brm('
                '    formula = fml, '
                '    data = dsub, '
                '    family = fam, '
                '    prior = pri, '
                '    backend = backend, '
                '    seed = __SEED__ + i, '
                '    chains = __CHAINS__, '
                '    threads = threading(__THREADS__), '
                '    iter = __ITER__, '
                '    warmup = __WARMUP__, '
                '    control = list(adapt_delta = __ADAPT__, max_treedepth = __DEPTH__), '
                '    save_pars = save_pars(all = TRUE)'
                '  )'
                ''
                '  writeLines(capture.output(summary(fit)), file.path(mid, "summary.txt"))'
                ''
                '  fx <- as.data.frame(fixef(fit))'
                '  fx$term <- rownames(fx)'
                '  rownames(fx) <- NULL'
                '  # Posterior probability of direction (p_dir) for each fixed effect'
                '  if (!requireNamespace("posterior", quietly=TRUE)) stop("Package ''posterior'' is required")'
                '  dr <- posterior::as_draws_df(fit)'
                '  p_dir <- rep(NA_real_, nrow(fx))'
                '  for (k in seq_len(nrow(fx))) {'
                '    termk <- fx$term[k]'
                '    par <- if (termk == "Intercept") "b_Intercept" else paste0("b_", termk)'
                '    if (par %in% names(dr)) {'
                '      v <- dr[[par]]'
                '      p_dir[k] <- max(mean(v > 0, na.rm=TRUE), mean(v < 0, na.rm=TRUE))'
                '    }'
                '  }'
                '  fx$p_dir <- p_dir'
                '  # Proper escaping for literal dots'
                '  names(fx) <- sub("Est\\.Error", "Est_Error", names(fx))'
                '  names(fx) <- sub("Q2\\.5", "Q2_5", names(fx))'
                '  names(fx) <- sub("Q97\\.5", "Q97_5", names(fx))'
                '  fx <- fx[, c("term", setdiff(names(fx), "term")), drop=FALSE]'
                '  write.csv(fx, file.path(mid, "fixef.csv"), row.names=FALSE)'
                ''
                '  # Convergence diagnostics: largest R-hat, number of divergent transitions,'
                '  # smallest ratio of effective to total posterior draws'
                '  diag_df <- tryCatch({'
                '    np <- brms::nuts_params(fit)'
                '    data.frame('
                '      max_rhat = max(brms::rhat(fit), na.rm = TRUE),'
                '      n_divergent = sum(np$Value[np$Parameter == "divergent__"]),'
                '      min_neff_ratio = min(brms::neff_ratio(fit), na.rm = TRUE))'
                '  }, error = function(e) {'
                '    message("Convergence diagnostics failed: ", conditionMessage(e))'
                '    data.frame(max_rhat = NA_real_, n_divergent = NA_real_, min_neff_ratio = NA_real_)'
                '  })'
                '  write.csv(diag_df, file.path(mid, "diagnostics.csv"), row.names = FALSE)'
                ''
                '  # Optional LOO with robust fallback'
                '  if (isTRUE(compute_loo)) {'
                '  l_base <- loo(fit, pointwise = TRUE)'
                '  l <- l_base'
                '  pk <- l_base$diagnostics$pareto_k'
                '  if (!is.null(pk) && any(pk > 0.7, na.rm=TRUE)) {'
                '    message("pareto_k > 0.7 detected; attempting moment_match=TRUE")'
                '    l_mm <- tryCatch(loo(fit, pointwise = TRUE, moment_match = TRUE), error=function(e) { message("moment_match failed: ", e$message); NULL })'
                '    if (!is.null(l_mm)) {'
                '      l <- l_mm'
                '    } else {'
                '      message("Attempting reloo=TRUE")'
                '      l_rl <- tryCatch(loo(fit, pointwise = TRUE, reloo = TRUE), error=function(e) { message("reloo failed: ", e$message); NULL })'
                '      if (!is.null(l_rl)) l <- l_rl'
                '    }'
                '  }'
                '  loo_list[[mid]] <- l'
                '  loo_df <- data.frame(criterion = rownames(l$estimates), Estimate = l$estimates[, "Estimate"], SE = l$estimates[, "SE"])'
                '  write.csv(loo_df, file.path(mid, "loo.csv"), row.names=FALSE)'
                '  }'
                ''
                '  saveRDS(fit, file.path(mid, "fit.rds"))'
                ''
                '  # Predict model 1 on the complete input table when requested'
                '  if (i == 1 && isTRUE(predict_full_table)) {'
                '    pred_data <- data'
                '    Npred <- nrow(pred_data)'
                '    chunk_size <- 2000'
                '    p_mean <- rep(NA_real_, Npred)'
                '    p_lo <- rep(NA_real_, Npred)'
                '    p_hi <- rep(NA_real_, Npred)'
                ''
                '    for (i1 in seq(1, Npred, by=chunk_size)) {'
                '      i2 <- min(i1 + chunk_size - 1, Npred)'
                '      idx <- i1:i2'
                '      cat(sprintf("Predicting rows %d-%d of %d\n", i1, i2, Npred))'
                ''
                '      ep <- posterior_epred('
                '        fit,'
                '        newdata = pred_data[idx, , drop=FALSE],'
                '        re_formula = NULL,'
                '        ndraws = ndraws_pred,'
                '        allow_new_levels = TRUE,'
                '        sample_new_levels = "gaussian"'
                '      )'
                ''
                '      p_mean[idx] <- colMeans(ep)'
                '      p_lo[idx] <- apply(ep, 2, quantile, probs=alpha/2, names=FALSE, type=8)'
                '      p_hi[idx] <- apply(ep, 2, quantile, probs=1-alpha/2, names=FALSE, type=8)'
                '      rm(ep)'
                '      gc(FALSE)'
                '    }'
                ''
                '    pred_out <- data.frame(row=seq_len(Npred), mean=p_mean, lo=p_lo, hi=p_hi)'
                '    write.csv(pred_out, file.path(mid, "full_predictions.csv"), row.names=FALSE)'
                '  }'
                ''
                '  if (i == 1 && length(adj_vars) > 0) {'
                '    adjusted_table(fit, dsub, adj_vars, fam_dist, file.path(mid, "adjusted_curve.csv"), compute_pairwise=compute_pairwise, pairwise_csv=file.path(mid, "pairwise.csv"))'
                '  }'
                '}'
                ''
                'if (isTRUE(compute_loo) && length(loo_list) >= 2) {'
                '  cmp <- tryCatch({'
                '    args <- c(list(x = loo_list[[1]]), loo_list[-1])'
                '    cc <- do.call(loo_compare, args)'
                '    rn <- rownames(cc)'
                '    rn[1] <- names(loo_list)[1]'
                '    rownames(cc) <- rn'
                '    cc'
                '  }, error=function(e) {'
                '    message("loo_compare failed: ", e$message)'
                '    NULL'
                '  })'
                '  if (!is.null(cmp)) {'
                '    cmp_df <- data.frame(model = rownames(cmp), cmp)'
                '    write.csv(cmp_df, "loo_compare.csv", row.names=FALSE)'
                '  }'
                '}'
                ''
                'cat("\nDONE\n")'
                };

            r = strjoin(lines, nl);
            r = [r nl];

            r = strrep(r, '__DIST__', dist_s);
            r = strrep(r, '__LINK__', link_s);
            r = strrep(r, '__MAXGRID1D__', max_grid_1d_s);
            r = strrep(r, '__MAXGRIDTOTAL__', max_grid_total_s);
            r = strrep(r, '__ALPHA__', alpha_s);
            r = strrep(r, '__NDRAWS__', ndraws_s);
            r = strrep(r, '__PREDICTFULL__', predict_full_s);
            r = strrep(r, '__SEED__', seed_s);
            r = strrep(r, '__CHAINS__', chains_s);
            r = strrep(r, '__ITER__', iter_s);
            r = strrep(r, '__WARMUP__', warmup_s);
            r = strrep(r, '__ADAPT__', adapt_s);
            r = strrep(r, '__DEPTH__', depth_s);
            r = strrep(r, '__THREADS__', threads_s);
            r = strrep(r, '__COMPUTELOO__', compute_loo_s);
        end
