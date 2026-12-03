function plotPSAPermTest(T, permT, p, params, ax, tol, margin, numBins, lineWidth, alpha)
    if nargin < 8 || isempty(numBins),   numBins   = 15;  end
    if nargin < 9 || isempty(lineWidth), lineWidth = 1;   end
    if nargin < 10 || isempty(alpha),    alpha     = .05; end

    permT    = permT(:);
    histSpan = prctile(permT, 99.5);

    % Se tol ou margin não forem passados, calcula proporcionalmente ao corpo do histograma
    if nargin < 6 || isempty(tol),    tol    = histSpan * 0.5;  end
    if nargin < 7 || isempty(margin), margin = histSpan * 0.25; end

    hold(ax, 'on');

    % 1. Configura eixo X com no máximo uma quebra entre o corpo do histograma e T
    [mapT, breakCenters, xMaxHist] = setupBrokenXAxis(ax, permT, T, tol, margin);

    % 2. Plota apenas o corpo da distribuição nula (até 99.5%)
    validPerm = permT(permT <= xMaxHist);
    edges     = linspace(min(0, min(validPerm)), xMaxHist, numBins + 1);
    histogram(ax, mapT(validPerm), mapT(edges), 'Normalization', 'count', ...
        'FaceColor', params.darkBlue, 'EdgeColor', 'w', 'FaceAlpha', 0.75);

    set(ax, 'TickDir', 'out', 'Box', 'off', 'FontSize', 7.5);

    % 3. Linha vertical e rótulo do valor-p à direita de mapT(T)
    xline(ax, mapT(T), '--k', 'LineWidth', lineWidth);
    yl = ylim(ax);
    ylim(ax, [-.25, yl(2)*1.15]);

    if p < alpha
        pStr = sprintf('  p < %.2g', alpha);
    else
        pStr = sprintf('  p = %.2f', p);
    end

    text(ax, mapT(T), yl(2)*0.9, pStr, ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'top', ...
        'FontSize', 7);

    % 4. Desenha as barras de quebra ('//') por último (após fixar ylim)
    drawAxisBreakSlashes(ax, breakCenters, margin * 0.35, 0.04, lineWidth);
end