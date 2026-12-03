function plotPSAPermTestOLD(T, permT, p, params, ax, tol, margin, numBins, lineWidth, alpha)
    if nargin < 6 || isempty(tol), tol    = 5;   end
    if nargin < 7 || isempty(margin), margin = 1.5; end
    if nargin < 8 || isempty(numBins), numBins= 10;  end
    if nargin < 9 || isempty(lineWidth), lineWidth = 1;end
    if nargin <10 || isempty(alpha), alpha  = .05; end
    
    hold(ax, 'on');
    allData = [T; permT(:)];
    [mapT, breakCenters] = setupBrokenXAxis(ax, allData, tol, margin);
    
    mappedPerm = mapT(permT(:));
    binWidth   = (max(mappedPerm) - min(mappedPerm)) / numBins;

    histogram(ax, mapT(allData), 'BinWidth', binWidth, 'Normalization', 'count', 'FaceColor', params.darkBlue, 'EdgeColor', 'w', 'FaceAlpha', 0.75);
    set(ax, 'TickDir', 'out', 'Box', 'off', 'FontSize', 7.5);

    % P-valor two sided
    xline(ax, mapT(T), '--k', 'LineWidth', lineWidth);
    yl = ylim(ax);
    ylim(ax, [-.25, yl(2)*1.15]);

    if p < alpha
        pStr = sprintf('  p < %.2g', alpha);
    else
        pStr = sprintf('  p = %.2f', p);
    end
    
    text(ax, mapT(T), yl(2)*0.9, pStr, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 7);
    drawAxisBreakSlashes(ax, breakCenters, margin * 0.35, 0.04, lineWidth);
%     xlabel(ax, 'Average subject \Deltad''');
%     ylabel(ax, 'Proportion');
end