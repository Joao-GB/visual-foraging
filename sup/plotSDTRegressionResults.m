function plotSDTRegressionResults(res, subjData, modelScope)
    respFields = fieldnames(res);
    nResp = numel(respFields);
    figure('Color', 'w', 'Units', 'centimeters', 'Position', [3 3 16 7.5*nResp]);
    tl = tiledlayout(nResp, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    subjCols = lines(numel(subjData));

    for r = 1:nResp
        fName = respFields{r};
        R = res.(fName);
        
        % Skip Intercept (col 1) in forest plot so interaction scales stay readable
        idxPlot = 2:numel(R.termNames);
        betas   = R.betaSubj(:, idxPlot);
        means   = R.T(idxPlot);
        pVals   = R.p(idxPlot);
        labels  = R.termNames(idxPlot);
        nTerms  = numel(idxPlot);

        %% PANEL A: Coefficient Forest Plot (Subject Dots + Group Mean + Perm Sig)
        ax1 = nexttile(tl); hold(ax1, 'on');
        xline(ax1, 0, '--k', 'LineWidth', 1);

        for k = 1:nTerms
            yPos = nTerms - k + 1;
            % Individual subject estimates with slight vertical jitter
            jit = linspace(-0.18, 0.18, size(betas, 1));
            for s = 1:size(betas, 1)
                plot(ax1, betas(s, k), yPos + jit(s), 'o', 'MarkerSize', 5, ...
                    'MarkerFaceColor', subjCols(s,:), 'MarkerEdgeColor', 'none');
            end
            % Group mean & range bar
            plot(ax1, [min(betas(:,k)), max(betas(:,k))], [yPos, yPos], '-', ...
                'Color', [0.2 0.2 0.2], 'LineWidth', 1.2);
            plot(ax1, means(k), yPos, 'd', 'MarkerSize', 7, ...
                'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w');

            % Significance star from permutation test
            if pVals(k) < 0.05
                text(ax1, max(betas(:,k)) + 0.08, yPos, sprintf('* p=%.3g', pVals(k)), ...
                    'FontSize', 7.5, 'FontWeight', 'bold', 'VerticalAlignment', 'middle');
            end
        end

        set(ax1, 'YTick', 1:nTerms, 'YTickLabel', fliplr(labels), ...
            'YLim', [0.4, nTerms + 0.6], 'TickDir', 'out', 'Box', 'off', 'FontSize', 8);
        xlabel(ax1, 'Probit Weight \beta (z / d'' units)');
        title(ax1, sprintf('%s: Probit SDT Effects', fName));

        %% PANEL B: Empirical vs. Model-Predicted d' across Conditions
        ax2 = nexttile(tl); hold(ax2, 'on');
        rDim = str2double(fName(2));
        nSubj = numel(subjData);

        if strcmp(modelScope, 'C3_on_X1')
            % 2 Conditions: C3 = 0 vs C3 = 1
            empD = zeros(nSubj, 2);
            for s = 1:nSubj
                for c3 = 0:1
                    mask = subjData(s).C(:,3) == c3;
                    empD(s, c3+1) = computeHautusDPrime(subjData(s).C(mask, rDim), subjData(s).X(mask, rDim));
                end
            end
            for s = 1:nSubj
                plot(ax2, [1 2], empD(s,:), '-o', 'Color', [subjCols(s,:) 0.5], 'MarkerFaceColor', subjCols(s,:));
            end
            % Overlay Probit Model Prediction: d'(C3=0) = B1 - 0.5*B13, d'(C3=1) = B1 + 0.5*B13
            predD = [R.T(2) - 0.5*R.T(4), R.T(2) + 0.5*R.T(4)];
            plot(ax2, [1 2], predD, 'ks--', 'LineWidth', 2, 'MarkerSize', 7, 'MarkerFaceColor', 'k');
            set(ax2, 'XTick', [1 2], 'XTickLabel', {'C3 = 0', 'C3 = 1'}, 'XLim', [0.7 2.3]);
        else
            % 4 Conditions: (C_other, C3) = (0,0), (0,1), (1,0), (1,1)
            otherCond = 3 - rDim;
            empD = zeros(nSubj, 4);
            condLabels = {'C_{oth}=0, C3=0', 'C_{oth}=0, C3=1', 'C_{oth}=1, C3=0', 'C_{oth}=1, C3=1'};
            for s = 1:nSubj
                idx = 1;
                for co = 0:1
                    for c3 = 0:1
                        mask = (subjData(s).C(:,otherCond) == co) & (subjData(s).C(:,3) == c3);
                        empD(s, idx) = computeHautusDPrime(subjData(s).C(mask, rDim), subjData(s).X(mask, rDim));
                        idx = idx + 1;
                    end
                end
            end
            for s = 1:nSubj
                plot(ax2, 1:4, empD(s,:), '-o', 'Color', [subjCols(s,:) 0.45], 'MarkerFaceColor', subjCols(s,:));
            end
            plot(ax2, 1:4, mean(empD, 1), 'ks-', 'LineWidth', 1.8, 'MarkerFaceColor', 'k');
            set(ax2, 'XTick', 1:4, 'XTickLabel', condLabels, 'XTickLabelRotation', 20, 'XLim', [0.7 4.3]);
        end
        ylabel(ax2, sprintf('Sensitivity (d''_%d)', rDim));
        title(ax2, sprintf('%s: Empirical vs. Model d''', fName));
        set(ax2, 'TickDir', 'out', 'Box', 'off', 'FontSize', 8);
    end
end

function dp = computeHautusDPrime(sig, resp)
    % Log-linear (Hautus, 1995) d' correction to prevent Inf at 0% or 100%
    nSig   = sum(sig == 1);
    nNoise = sum(sig == 0);
    hRate  = (sum(sig == 1 & resp == 1) + 0.5) / (nSig + 1);
    faRate = (sum(sig == 0 & resp == 1) + 0.5) / (nNoise + 1);
    dp = norminv(hRate) - norminv(faRate);
end