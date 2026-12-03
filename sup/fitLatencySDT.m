function [sdtPerSubj, binLatA, binLatB] = fitLatencySDT(trl, allSubj)
% FITLATENCYSDT Fits an independent probit GLM (Lat > 0) per subject.
%
% Outputs:
%   sdtPerSubj : 1 x nSubj cell array of structs from extractSDT
%   binLatA    : 2 x nSubj centered mean latencies for [M1; M2]
%   binLatB    : 4 x nSubj centered mean latencies for [Q1; Q2; Q3; Q4]

    nSubj      = numel(allSubj);
    sdtPerSubj = cell(1, nSubj);
    binLatA    = nan(2, nSubj);
    binLatB    = nan(4, nSubj);

    for i = 1:nSubj
        subTrl = trl([trl.subjNum] == allSubj(i));

        Y1 = [subTrl.probeResp]';
        Y2 = [subTrl.nSaccProbeResp]';
        Y  = [Y1; Y2];

        X1 = [subTrl.probeCat]'      - 0.5;
        X2 = [subTrl.nSaccProbeCat]' - 0.5;
        X  = [X1; X2];

        C  = [zeros(numel(X1), 1); ones(numel(X2), 1)] - 0.5; % -0.5 = Sacc, +0.5 = nSacc

        stimOff = arrayfun(@(s) s.phaseLimsTime(3,2), subTrl);
        fixOff  = arrayfun(@(s) s.P3FixLimsTime(end,end), subTrl);
        L_raw   = fixOff(:) - stimOff(:); % Column vector (nTrl x 1)
        L       = repmat(L_raw, [2, 1]);

        T_sub = table(Y, X, C, L, 'VariableNames', {'Report', 'Cat', 'Cond', 'Lat'});
        T_pos = T_sub(T_sub.Lat > 0, :);

        latMean     = mean(T_pos.Lat);
        T_pos.Lat_c = T_pos.Lat - latMean;

        mdl = fitglm(T_pos, 'Report ~ Cat * Cond * Lat_c', ...
            'Distribution', 'Binomial', 'Link', 'probit');
        sdtPerSubj{i} = extractSDT(mdl, 'Cat', {'Cond'});

        % Subject-specific centered mean latencies for M1/M2 and Q1..Q4
        posVals = L_raw(L_raw > 0);
        medVal  = median(posVals);
        binLatA(1, i) = mean(posVals(posVals <= medVal)) - latMean;
        binLatA(2, i) = mean(posVals(posVals >  medVal)) - latMean;

        qEdges = quantile(posVals, [0, 0.25, 0.50, 0.75, 1.0]);
        for q = 1:4
            if q == 1
                qIdx = posVals >= qEdges(q) & posVals <= qEdges(q+1);
            else
                qIdx = posVals >  qEdges(q) & posVals <= qEdges(q+1);
            end
            binLatB(q, i) = mean(posVals(qIdx)) - latMean;
        end
    end
end