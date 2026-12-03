%% Synthetic Validation Test for runSDTProbitAnalysis
rng(42); % Fixed seed for reproducible validation

nSubj   = 5;
nTrials = 4000; % High trial count per subject so estimates converge closely to true parameters

% --- 1. Define Known Ground-Truth Parameters ---
% True model for X1 (with effects coding c1, c2, c3 in {-0.5, +0.5}):
%   Intercept (-c1)      = -0.20  (slight conservative bias: c1 = +0.20)
%   C1 (overall d'1)     =  1.50  (baseline sensitivity d'1 = 1.50)
%   C2 (bias shift)      =  0.00  (NO bias shift from C2 -> expect non-significant p)
%   C3 (bias shift)      =  0.40  (C3=1 shifts bias by +0.40 -> expect p < 0.05)
%   C1xC2 (Δd'1 | C2)    =  0.00  (NO sensitivity change from C2 -> expect non-significant p)
%   C1xC3 (Δd'1 | C3)    =  0.80  (C3=1 boosts sensitivity by +0.80 -> d'=1.10 vs 1.90)
%   C2xC3 (bias C2xC3)   =  0.00  (NO interaction -> expect non-significant p)
%   C1xC2xC3 (Δd'1|2x3)  = -0.50  (3-way sensitivity interaction -> expect p < 0.05)
trueBeta_X1 = [-0.20, 1.50, 0.00, 0.40, 0.00, 0.80, 0.00, -0.50];

% True model for X2 (ordered to match buildDesignMatrix columns: [1, c1, c2, c3, c1*c2, c1*c3, c2*c3, c1*c2*c3]):
%   Intercept (-c2)      =  0.10
%   C1 (bias shift)      =  0.00
%   C2 (overall d'2)     =  2.00  (baseline sensitivity d'2 = 2.00)
%   C3 (bias shift)      =  0.00
%   C1xC2 (Δd'2 | C1)    = -0.60  (C1=1 reduces sensitivity on X2 by -0.60)
%   C1xC3 (bias C1xC3)   =  0.00
%   C2xC3 (Δd'2 | C3)    =  0.00  (NO sensitivity change from C3 on X2)
%   C1xC2xC3 (Δd'2|1x3)  =  0.00
trueBeta_X2 = [0.10, 0.00, 2.00, 0.00, -0.60, 0.00, 0.00, 0.00];

% Add small realistic between-subject variability (SD = 0.08) centered around group truth
subjOffsets_X1 = randn(nSubj, numel(trueBeta_X1)) * 0.08;
subjOffsets_X1 = subjOffsets_X1 - mean(subjOffsets_X1, 1); % Force exact group mean = trueBeta_X1

subjOffsets_X2 = randn(nSubj, numel(trueBeta_X2)) * 0.08;
subjOffsets_X2 = subjOffsets_X2 - mean(subjOffsets_X2, 1);

% --- 2. Simulate Trial-Level Data (X and C) ---
subjData = struct('X', cell(1, nSubj), 'C', cell(1, nSubj));

for s = 1:nSubj
    % Balanced factorial draws of C = [C1, C2, C3] in {0, 1}
    C = randi([0, 1], nTrials, 3);
    c1 = C(:,1) - 0.5;
    c2 = C(:,2) - 0.5;
    c3 = C(:,3) - 0.5;
    
    D = [ones(nTrials,1), c1, c2, c3, c1.*c2, c1.*c3, c2.*c3, c1.*c2.*c3];
    
    % Latent Gaussian decision variables + standard normal internal noise (sigma = 1)
    z1 = D * (trueBeta_X1 + subjOffsets_X1(s,:)).' + randn(nTrials, 1);
    z2 = D * (trueBeta_X2 + subjOffsets_X2(s,:)).' + randn(nTrials, 1);
    
    % Binary responses (X = 1 when internal evidence exceeds criterion)
    X1 = double(z1 > 0);
    X2 = double(z2 > 0);
    
    subjData(s).C = C;
    subjData(s).X = [X1, X2];
end

% --- 3. Test Model 1: C3_on_X1 ---
fprintf('=== TEST 1: C3_on_X1 ===\n');
resSimple = runSDTProbitAnalysis(subjData, 'ModelScope', 'C3_on_X1', 'nPerm', 1000, 'MakePlots', false);
% Expected GroupMeanBeta: Intercept ≈ -0.20, C1 ≈ 1.50, C3 ≈ 0.40, C1xC3 ≈ 0.80
disp(resSimple.X1.table);

% --- 4. Test Model 2: Full_C_on_X (with plots) ---
fprintf('=== TEST 2: Full_C_on_X (X1) ===\n');
resFull = runSDTProbitAnalysis(subjData, 'ModelScope', 'Full_C_on_X', ...
    'IncludeCoupling', true, 'nPerm', 1000, 'MakePlots', true);

% Compare True vs Estimated for X1 (first 8 terms + coupling = 0)
expected_X1 = [trueBeta_X1, 0].';
compTable_X1 = table(resFull.X1.termNames(:), expected_X1, resFull.X1.T(:), ...
    resFull.X1.T(:) - expected_X1, resFull.X1.p(:), ...
    'VariableNames', {'Term', 'TrueBeta', 'EstimatedBeta', 'Error', 'Perm_pValue'});
disp(compTable_X1);

fprintf('=== TEST 2: Full_C_on_X (X2) ===\n');
expected_X2 = [trueBeta_X2, 0].';
compTable_X2 = table(resFull.X2.termNames(:), expected_X2, resFull.X2.T(:), ...
    resFull.X2.T(:) - expected_X2, resFull.X2.p(:), ...
    'VariableNames', {'Term', 'TrueBeta', 'EstimatedBeta', 'Error', 'Perm_pValue'});
disp(compTable_X2);