function [mapX, breakCenters, xMaxHist] = setupBrokenXAxis(ax, permT, T, tol, margin)
% SETUPBROKENXAXIS Trims extreme permutation tail (99.5th prctile) and inserts 
% at most ONE axis break if the observed statistic T lies far beyond it.
%
% Inputs:
%   ax     - Target axes handle
%   permT  - Vector of null permutation statistics
%   T      - Observed statistic scalar
%   tol    - Distance threshold between histogram body and T to trigger a break
%   margin - Plotted gap width for the break (e.g., 15% of histogram width)

    permT = permT(isfinite(permT));
    
    % 1. Define o limite do corpo principal do histograma (ignora cauda extrema > 99.5%)
    xMin = min(0, min(permT));
    xMaxHist = prctile(permT, 99.5); 
    
    % 2. Verifica se T está distante o suficiente para exigir quebra
    if (T - xMaxHist) <= tol
        % Sem quebra: escala linear normal cobrindo até max(xMaxHist, T)
        mapX = @(x) x;
        breakCenters = [];
        
        upperLim = max(xMaxHist, T);
        pad = (upperLim - xMin) * 0.08;
        xlim(ax, [xMin - pad*0.3, upperLim + pad]);
        set(ax, 'TickDir', 'out', 'Box', 'off');
        return;
    end

    % 3. Com quebra única entre xMaxHist e T
    segStartRaw  = [xMin; T];
    segEndRaw    = [xMaxHist; T];
    segStartPlot = [xMin; xMaxHist + margin];
    segEndPlot   = [xMaxHist; xMaxHist + margin];
    breakCenters = xMaxHist + margin / 2;

    % Mapeamento linear por partes (apenas 2 segmentos)
    mapX = @(x) mapRawToPlot(x, segStartRaw, segEndRaw, segStartPlot);

    % 4. Ticks limpos para o histograma + 1 tick exato em T
    niceSteps  = [0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 20, 25, 50, 100];
    targetStep = (xMaxHist - xMin) / 3;
    [~, idx]   = min(abs(niceSteps - targetStep));
    step       = niceSteps(idx);

    ticksHist  = ceil(xMin/step)*step : step : floor(xMaxHist/step)*step;
    if numel(ticksHist) < 2
        ticksHist = round([xMin, xMaxHist], 1);
    end

    allTicksRaw  = [ticksHist, T];
    allTicksPlot = [mapX(ticksHist), mapX(T)];

    [allTicksPlot, uIdx] = unique(allTicksPlot);
    allTicksRaw = allTicksRaw(uIdx);
    trueLabels  = arrayfun(@(v) sprintf('%.3g', v), allTicksRaw, 'UniformOutput', false);

    % Deixa espaço extra à direita de mapX(T) para caber o texto 'p = ...'
    rightPad = margin * 1.2; 
    set(ax, 'XLim', [xMin - margin*0.2, segEndPlot(end) + rightPad], ...
            'XTickMode', 'manual', ...
            'XTickLabelMode', 'manual', ...
            'XTick', allTicksPlot, ...
            'XTickLabel', trueLabels, ...
            'TickDir', 'out', 'Box', 'off');
end