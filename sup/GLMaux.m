%% 1. Prepare Trial-Level Table with Centered Coding (-0.5 / +0.5)
% Assumes Data_table has columns:
%   Report   : binary (0 = No, 1 = Yes)
%   Stim     : centered (-0.5 = Noise/Absent, +0.5 = Signal/Present)
%   Cond     : centered (-0.5 = Condition A,  +0.5 = Condition B)
%   Cov      : continuous trial-level covariate (numeric double)
%   subj     : categorical or numeric subject ID (N <= 6)

Data_table.subj  = categorical(Data_table.subj);
Data_table.Cov_c = Data_table.Cov - mean(Data_table.Cov, 'omitnan'); % Mean-center covariate

%% 2. Fit Nested Trial-Level Probit GLMMs (fitglme)
% Keep random effects parsimonious for N <= 6; use 'Laplace' for valid LRT comparison
f1 = 'Report ~ Stim + (1 + Stim + Cond | subj)';                         % Baseline d' & c
f2 = 'Report ~ Stim + Cond + (1 + Stim + Cond | subj)';                  % + Condition bias shift
f3 = 'Report ~ Stim * Cond + (1 + Stim + Cond | subj)';                  % + Condition d' change
f4 = 'Report ~ Stim * Cond + Stim * Cov_c + (1 + Stim + Cond | subj)';   % + Continuous covariate

glme1 = fitglme(Data_table, f1, 'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace');
glme2 = fitglme(Data_table, f2, 'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace');
glme3 = fitglme(Data_table, f3, 'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace');
glme4 = fitglme(Data_table, f4, 'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace');

%% 3. Compare Nested Models (LRT + AIC)
compare(glme1, glme2)   % Does criterion c differ across Cond?
compare(glme2, glme3)   % Does sensitivity d' differ across Cond?
compare(glme3, glme4)   % Does continuous Cov_c modulate c and/or d'?

%% 4. Extract Population d' and c from Centered Model (glme3)
beta = fixedEffects(glme3); % Order: [Intercept, Stim, Cond, Stim:Cond]

d_grand = beta(2);
c_grand = -beta(1);

d_CondA = d_grand - 0.5 * beta(4);   % Cond = -0.5
d_CondB = d_grand + 0.5 * beta(4);   % Cond = +0.5

c_CondA = c_grand + 0.5 * beta(3);   % Cond = -0.5
c_CondB = c_grand - 0.5 * beta(3);   % Cond = +0.5

fprintf('Cond A: d'' = %.3f, c = %.3f | Cond B: d'' = %.3f, c = %.3f\n', ...
    d_CondA, c_CondA, d_CondB, c_CondB);

%% 5. Individual-Subject Probit GLMs (Complementary Check for N <= 6)
subjs = categories(Data_table.subj);
nSubj = numel(subjs);
d_indiv = zeros(nSubj, 2); % Columns: [Cond A, Cond B]
c_indiv = zeros(nSubj, 2);

for s = 1:nSubj
    subData = Data_table(Data_table.subj == subjs{s}, :);
    glm_s   = fitglm(subData, 'Report ~ Stim * Cond', ...
                     'Distribution', 'Binomial', 'Link', 'probit');
    b_s     = glm_s.Coefficients.Estimate;
    
    d_indiv(s, :) = [b_s(2) - 0.5*b_s(4), b_s(2) + 0.5*b_s(4)];
    c_indiv(s, :) = [-b_s(1) + 0.5*b_s(3), -b_s(1) - 0.5*b_s(3)];
end