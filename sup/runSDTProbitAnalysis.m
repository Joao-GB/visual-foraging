function res = runSDTProbitAnalysis(subjData, options)
% RUNSDTPROBITANALYSIS Fits per-subject effects-coded probit SDT regressions,
% performs stratified within-subject permutation tests, and visualizes results.
%
% Input:
%   subjData - Struct array (1 x nSubj) with fields:
%                .X : [nTrials x 2] binary responses (0 or 1)
%                .C : [nTrials x 3] binary conditions (0 or 1)
%
% Options:
%   'ModelScope'      - 'C3_on_X1' (tests C1, C3, C1*C3 on X1) OR
%                       'Full_C_on_X' (tests full C1*C2*C3 factorial on both X1 and X2)
%   'IncludeCoupling' - true/false: adds centered other-response (X2 or X1) as predictor
%                       to test trial-by-trial decision coupling (default: false)
%   'nPerm'           - Number of within-subject stratified permutations (default: 2000)
%   'MakePlots'       - true/false: generate forest & condition d' plots (default: true)

    arguments
        subjData struct
        options.ModelScope      {mustBeMember(options.ModelScope, {'C3_on_X1', 'Full_C_on_X'})} = 'C3_on_X1'
        options.IncludeCoupling (1,1) logical = false
        options.nPerm           (1,1) double  = 2000
        options.MakePlots       (1,1) logical = true
    end

    nSubj = numel(subjData);
    
    % Define which response dimensions to model
    if strcmp(options.ModelScope, 'C3_on_X1')
        respDims = 1;
    else
        respDims = [1, 2];
    end

    % Suppress iteration warnings during random null permutations
    warnState = warning('off', 'stats:glmfit:IterationLimit');
    warnSep   = warning('off', 'stats:glmfit:PerfectSeparation');
    cleanupObj = onCleanup(@() warning([warnState; warnSep]));

    for rDim = respDims
        respName = sprintf('X%d', rDim);
        otherDim = 3 - rDim;

        % 1. Fit observed probit GLM per subject
        [termNames, permGroups] = getDesignSpec(options.ModelScope, rDim, options.IncludeCoupling);
        nTerms = numel(termNames);
        betaSubj = zeros(nSubj, nTerms);

        for s = 1:nSubj
            y = subjData(s).X(:, rDim);
            Xother = subjData(s).X(:, otherDim) - 0.5;
            D = buildDesignMatrix(subjData(s).C, options.ModelScope, options.IncludeCoupling, Xother);
            
            % Fit probit GLM (Constant = 'off' because D(:,1) is the explicit intercept)
            b = glmfit(D, y, 'binomial', 'link', 'probit', 'Constant', 'off');
            betaSubj(s, :) = b(:).';
        end

        % Group-averaged test statistic T (1 x nTerms)
        T_obs = mean(betaSubj, 1);

        % 2. Stratified Within-Subject Permutation Test
        permT = zeros(options.nPerm, nTerms);
        uniqueStrataGroups = unique(permGroups); % 1=C1, 2=C2, 3=C3, 4=Xother

        for g = uniqueStrataGroups(:).'
            targetCols = find(permGroups == g);
            
            for pIdx = 1:options.nPerm
                bPermSubj = zeros(nSubj, nTerms);
                for s = 1:nSubj
                    y = subjData(s).X(:, rDim);
                    C_perm = subjData(s).C;
                    Xother_perm = subjData(s).X(:, otherDim) - 0.5;

                    if g <= 3
                        % Shuffle condition column g within strata of the OTHER conditions
                        otherCondCols = setdiff(1:3, g);
                        [~, ~, strataID] = unique(C_perm(:, otherCondCols), 'rows');
                        C_perm(:, g) = shuffleWithinStrata(C_perm(:, g), strataID);
                    else
                        % Shuffle other response within strata of all 3 conditions (C1,C2,C3)
                        [~, ~, strataID] = unique(C_perm, 'rows');
                        Xother_perm = shuffleWithinStrata(Xother_perm, strataID);
                    end

                    D_perm = buildDesignMatrix(C_perm, options.ModelScope, options.IncludeCoupling, Xother_perm);
                    bTmp = glmfit(D_perm, y, 'binomial', 'link', 'probit', 'Constant', 'off');
                    bPermSubj(s, :) = bTmp(:).';
                end
                permT(pIdx, targetCols) = mean(bPermSubj(:, targetCols), 1);
            end
        end

        % Two-sided permutation p-values (with +1/(nPerm+1) continuity correction)
        pVals = (sum(abs(permT) >= abs(T_obs), 1) + 1) ./ (options.nPerm + 1);

        % Store results in clean struct + summary table
        res.(respName).termNames = termNames;
        res.(respName).betaSubj  = betaSubj;   % [nSubj x nTerms]
        res.(respName).T         = T_obs;      % [1 x nTerms] -> pass T(k) to plotPSAPermTest
        res.(respName).permT     = permT;      % [nPerm x nTerms] -> pass permT(:,k) to plotPSAPermTest
        res.(respName).p         = pVals;      % [1 x nTerms]
        res.(respName).table     = table(termNames(:), T_obs(:), std(betaSubj,0,1).', pVals(:), ...
            'VariableNames', {'Term', 'GroupMeanBeta', 'SD_AcrossSubj', 'Perm_pValue'});
    end

    if options.MakePlots
        plotSDTRegressionResults(res, subjData, options.ModelScope);
    end
end

%% --- HELPER: DESIGN MATRIX & TERM DEFINITIONS ---
function [termNames, permGroups] = getDesignSpec(modelScope, rDim, includeCoupling)
    if strcmp(modelScope, 'C3_on_X1')
        % Effects coding (-0.5, +0.5):
        % B1 = overall d'1, B3 = bias shift by C3, B13 = delta d'1 by C3
        termNames  = {'Intercept (-c1)', 'C1 (d''1)', 'C3 (Bias shift)', 'C1xC3 (\Deltad''1)'};
        permGroups = [1, 1, 3, 3];
    else
        if rDim == 1
            termNames  = {'Intercept (-c1)', 'C1 (d''1)', 'C2 (Bias C2)', 'C3 (Bias C3)', ...
                          'C1xC2 (\Deltad''1|C2)', 'C1xC3 (\Deltad''1|C3)', 'C2xC3 (Bias C2xC3)', ...
                          'C1xC2xC3 (\Deltad''1|C2xC3)'};
            permGroups = [1, 1, 2, 3, 2, 3, 3, 3];
        else
            termNames  = {'Intercept (-c2)', 'C2 (d''2)', 'C1 (Bias C1)', 'C3 (Bias C3)', ...
                          'C2xC1 (\Deltad''2|C1)', 'C2xC3 (\Deltad''2|C3)', 'C1xC3 (Bias C1xC3)', ...
                          'C2xC1xC3 (\Deltad''2|C1xC3)'};
            permGroups = [2, 2, 1, 3, 1, 3, 3, 3];
        end
    end
    if includeCoupling
        termNames{end+1}  = sprintf('X%d (Choice coupling)', 3 - rDim);
        permGroups(end+1) = 4;
    end
end

function D = buildDesignMatrix(C, modelScope, includeCoupling, Xother)
    % Center binary 0/1 predictors to -0.5 / +0.5
    c1 = C(:, 1) - 0.5;
    c2 = C(:, 2) - 0.5;
    c3 = C(:, 3) - 0.5;
    n  = size(C, 1);

    if strcmp(modelScope, 'C3_on_X1')
        D = [ones(n,1), c1, c3, c1.*c3];
    else
        % Order main sensitivity predictor first for clean interpretation
        D = [ones(n,1), c1, c2, c3, c1.*c2, c1.*c3, c2.*c3, c1.*c2.*c3];
    end
    if includeCoupling
        D = [D, Xother];
    end
end

function colPerm = shuffleWithinStrata(col, strataID)
    colPerm = col;
    for st = 1:max(strataID)
        idx = find(strataID == st);
        if numel(idx) > 1
            colPerm(idx) = col(idx(randperm(numel(idx))));
        end
    end
end