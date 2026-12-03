function results = hierarchical_bootstrap_t(data, alpha, nBoot, seed)
% HIERARCHICAL_BOOTSTRAP_T Computes a studentized bootstrap p-value and 
% matching Bootstrap-t confidence interval for paired binary trial data.
%
% INPUTS:
%   data  : [N x 1] cell array, where data{i} is an [M_i x 2] binary (0/1)
%           matrix for subject i (col 1 = Cond A, col 2 = Cond B).
%   alpha : Significance level (default = 0.05).
%   nBoot : Number of bootstrap resamples (default = 10000).
%   seed  : Random seed for reproducibility (default = 42).
%
% OUTPUT:
%   results : Struct containing mean_diff, SE_obs, t_obs, p_val, is_sig,
%             ci, and the bootstrap t-distribution (t_boot).

    if nargin < 2 || isempty(alpha), alpha = 0.05; end
    if nargin < 3 || isempty(nBoot), nBoot = 10000; end
    if nargin < 4 || isempty(seed),  seed  = 42;    end
    rng(seed);

    N = length(data);
    if N < 2
        error('At least 2 subjects are required to estimate between-subject SE.');
    end

    % 1. Precompute trial-level differences (B - A) per subject for speed
    trial_diffs = cell(N, 1);
    subj_obs = zeros(N, 1);
    for i = 1:N
        trial_diffs{i} = data{i}(:, 2) - data{i}(:, 1);
        subj_obs(i) = mean(trial_diffs{i});
    end

    % Observed group statistics
    d_obs  = mean(subj_obs);
    se_obs = std(subj_obs) / sqrt(N);
    
    if se_obs == 0
        warning('Observed between-subject SE is 0. Cannot compute studentized t.');
        t_obs = NaN;
    else
        t_obs = d_obs / se_obs;
    end

    % 2. Single Hierarchical Bootstrap Loop
    t_boot = zeros(nBoot, 1);
    
    for b = 1:nBoot
        % Level 1: Resample N subjects with replacement
        boot_subjs = randi(N, N, 1);
        subj_boot_means = zeros(N, 1);
        
        for idx = 1:N
            s = boot_subjs(idx);
            diffs_s = trial_diffs{s};
            M_s = length(diffs_s);
            
            % Level 2: Resample M_s paired trials with replacement within subject s
            boot_trials = randi(M_s, M_s, 1);
            subj_boot_means(idx) = mean(diffs_s(boot_trials));
        end
        
        d_b  = mean(subj_boot_means);
        se_b = std(subj_boot_means) / sqrt(N);
        
        % Guard against degenerate resamples where all sampled subjects have identical means
        if se_b > 0
            t_boot(b) = (d_b - d_obs) / se_b;
        else
            t_boot(b) = NaN;
        end
    end

    % Remove any rare degenerate resamples (only possible if N is tiny and all responses tie)
    valid_t = t_boot(~isnan(t_boot));
    B_valid = length(valid_t);

    % 3. Compute Two-Sided Bootstrap p-value (Chapter 16)
    p_val = (sum(abs(valid_t) >= abs(t_obs)) + 1) / (B_valid + 1);

    % 4. Compute Matching Bootstrap-t Confidence Interval (Chapter 12 / 15)
    % Note the inverted order of quantiles: [q_(1 - alpha/2), q_(alpha/2)]
    q_low  = quantile(valid_t, alpha / 2);
    q_high = quantile(valid_t, 1 - alpha / 2);
    
    ci = [d_obs - q_high * se_obs, d_obs - q_low * se_obs];

    % 5. Package Results
    results.mean_diff = d_obs;
    results.SE_obs    = se_obs;
    results.t_obs     = t_obs;
    results.p_val     = p_val;
    results.is_sig    = p_val < alpha;
    results.ci        = ci;
    results.alpha     = alpha;
    results.t_boot    = valid_t;
end