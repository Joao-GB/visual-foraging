function plotForagingFig4TimeOLD(trl, goodTrl, probes, mat, allSubj, nPerm, groupLabels, condLabels, saveFig)
    trl = trl(goodTrl);
    if nargin < 7 || isempty(groupLabels)
        groupLabels = {'short', 'M1', 'M2'};
    end
    if nargin < 8 || isempty(condLabels)
        condLabels = {'Sacc', 'nSacc'};
    end
    if nargin < 9
        saveFig = false;
    end

    stimOff = arrayfun(@(s) s.phaseLimsTime(3,2), trl);
    fixOff  = arrayfun(@(s) s.P3FixLimsTime(end,end), trl);

    nSubj = numel(allSubj);
    dPerCondA = zeros(3, 2, nSubj); % Panel A: [short, <= med, > med] x [Sacc, nSacc] x nSubj
    dPerCondB = zeros(4, 2, nSubj); % Panel B: [Q1, Q2, Q3, Q4]       x [Sacc, nSacc] x nSubj

    for i = 1:nSubj
        subj = allSubj(i);
        subjIdx = [trl.subjNum] == subj;
        subjTrl = trl(subjIdx);
        diffStmFix = fixOff(subjIdx) - stimOff(subjIdx);

        % --- Panel A: short (<= 0) vs median split of > 0 ---
        subjIdx0 = diffStmFix <= 0;
        posVals  = diffStmFix(~subjIdx0);
        subjMed  = median(posVals);
        subjIdx1 = ~subjIdx0 & (diffStmFix <= subjMed);
        subjIdx2 = diffStmFix > subjMed;

        [m0, ~] = getPSAeffect(subjTrl(subjIdx0), 0);
        [m1, ~] = getPSAeffect(subjTrl(subjIdx1), 0);
        [m2, ~] = getPSAeffect(subjTrl(subjIdx2), 0);
        dPerCondA(:, :, i) = [m0.sacc.d, m0.nSacc.d;
                              m1.sacc.d, m1.nSacc.d;
                              m2.sacc.d, m2.nSacc.d];

        % --- Panel B: quartiles of non-short trials (diffStmFix > 0) ---
        posTrl = subjTrl(~subjIdx0);
        qEdges = quantile(posVals, [0, 0.25, 0.50, 0.75, 1.0]);
        for q = 1:4
            if q == 1
                qIdx = posVals >= qEdges(q) & posVals <= qEdges(q+1);
            else
                qIdx = posVals >  qEdges(q) & posVals <= qEdges(q+1);
            end
            [mq, ~] = getPSAeffect(posTrl(qIdx), 0);
            dPerCondB(q, :, i) = [mq.sacc.d, mq.nSacc.d];
        end
    end

    % Mesmo layout da figura 3, em tamanho e forma
    width_cm = 9; height_cm = 12;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2.5, 2.5, width_cm, height_cm], ...
        'PaperUnits', 'centimeters', 'PaperSize', [width_cm, height_cm]);
    set(fig, 'GraphicsSmoothing', 'on');
    t = tiledlayout(75, 20, 'TileSpacing', 'compact', 'Padding', 'compact');
    getTile = @(r, c) (r - 1) * 20 + c;

    panelTitle = @(ax, txt) text(ax, ax.XLim(1) - (width_cm/14) * (diff(ax.XLim) / getcm(ax, 'Width')), ...
        ax.YLim(2) + 0.2 * (diff(ax.YLim) / getcm(ax, 'Height')), ...
        txt, 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

    palette = [mat.drP.darkBlue; mat.drP.brown];
    hMargin = 2; vMargin = 3;

    % --- Panel A (Top: rows 1..35, 3 tiles across cols 3..20) ---
    axsA = drawBoxPanel(t, getTile, dPerCondA, groupLabels, condLabels, palette, ...
        1 + vMargin, 35 - vMargin, 1 + hMargin, 20, 'within', false);
    panelTitle(axsA(1), 'a');

    % --- Panel B (Bottom: rows 39..73, 4 tiles across cols 3..20) ---
    qLabels = {'Q1', 'Q2', 'Q3', 'Q4'};
    axsB = drawBoxPanel(t, getTile, dPerCondB, qLabels, condLabels, palette, ...
        39 + vMargin, 73 - vMargin, 1 + hMargin, 20, 'across', false);
    panelTitle(axsB(1), 'b');

    if saveFig
        exportgraphics(fig, 'Fig4_Time.pdf', 'ContentType', 'vector');
    end
end

%% Helper to render a multi-group boxchart + left stripplot panel inside the master grid
function ax = drawBoxPanel(t, getTile, dPerCond, grpLabels, condLabels, palette, rStart, rEnd, cStart, cEnd, lineMode, showLegend)
    [nGroups, nConds, nSubj] = size(dPerCond);

    rowSpan = rEnd - rStart + 1;
    colSpan = cEnd - cStart + 1;
    ax = nexttile(t, getTile(rStart, cStart), [rowSpan, colSpan]);
    hold(ax, 'on');

    yline(ax, 0, '--', 'Color', [0.65, 0.65, 0.65], 'HandleVisibility', 'off');

    % Group centers spaced 3 units apart: [1.5, 4.5, 7.5, ...]
    groupStep  = 3.0;
    boxShift   = +0.16;
    stripShift = -0.16;
    rng(42);
    jitter     = (rand(1, nSubj) - 0.5) * 0.08;

    % Precompute exact x-positions for every group (g), condition (c), and subject (s)
    xStripAll = zeros(nGroups, nConds, nSubj);
    xBoxBase  = zeros(nGroups, nConds);
    grpCenter = zeros(1, nGroups);

    for g = 1:nGroups
        xConds = (g - 1) * groupStep + [1, 2];
        grpCenter(g) = mean(xConds);
        for c = 1:nConds
            xBoxBase(g, c)     = xConds(c) + boxShift;
            xStripAll(g, c, :) = xConds(c) + stripShift + jitter;
        end
    end

    % 1. Bottom layer: BOXCHARTS
    hBox = gobjects(1, nConds);
    for g = 1:nGroups
        for c = 1:nConds
            vals = squeeze(dPerCond(g, c, :));
            h = boxchart(ax, repmat(xBoxBase(g, c), nSubj, 1), vals, ...
                'BoxWidth', 0.26, ...
                'BoxFaceColor', palette(c, :), ...
                'BoxFaceAlpha', 0.35, ...
                'WhiskerLineColor', palette(c, :), ...
                'MarkerStyle', 'none', ...
                'LineWidth', 1.0);
            if g == 1
                hBox(c) = h;
            end
        end
    end

    % 2. Middle layer: LINES (in front of boxcharts, behind scatter dots)
    if strcmp(lineMode, 'within')
        % Panel A: connect Sacc <-> nSacc within each group
        for g = 1:nGroups
            xMat = squeeze(xStripAll(g, :, :)); % 2 x nSubj
            yMat = squeeze(dPerCond(g, :, :));  % 2 x nSubj
            plot(ax, xMat, yMat, '-', 'Color', [0.78, 0.78, 0.78, 0.7], ...
                'LineWidth', 0.8, 'HandleVisibility', 'off');
        end
    elseif strcmp(lineMode, 'across')
        % Panel B: 2 separate trajectories per subject across quartiles (Sacc & nSacc)
        for c = 1:nConds
            lineCol = [palette(c, :), 0.28];
            xMat = squeeze(xStripAll(:, c, :)); % nGroups x nSubj
            yMat = squeeze(dPerCond(:, c, :));  % nGroups x nSubj
            plot(ax, xMat, yMat, '-', 'Color', lineCol, ...
                'LineWidth', 0.8, 'HandleVisibility', 'off');
        end
    end

    % 3. Top layer: SCATTER DOTS
    for g = 1:nGroups
        for c = 1:nConds
            vals = squeeze(dPerCond(g, c, :));
            scatter(ax, squeeze(xStripAll(g, c, :)), vals, 22, palette(c, :), 'filled', ...
                'MarkerEdgeColor', 'w', 'LineWidth', 0.5, 'HandleVisibility', 'off');
        end
    end

    % Axes formatting & y-limits
    yMin = min(dPerCond(:));
    yMax = max(dPerCond(:));
    yPad = 0.12 * (yMax - yMin + eps);
    yLims = [min(0, yMin) - yPad, yMax + yPad];

    set(ax, ...
        'XLim', [0.4, (nGroups - 1) * groupStep + 2.6], ...
        'YLim', yLims, ...
        'FontName', 'Helvetica', ...
        'FontSize', 9.5, ...
        'TickDir', 'out', ...
        'Box', 'off', ...
        'LineWidth', 0.9);
    ax.XAxis.Visible = 'off';
    ylabel(ax, 'Sensitivity ({\itd''})', 'FontSize', 10.5, 'FontWeight', 'bold');

    % Group labels placed right below the bottom of the y-axis (exact same look as before)
    yLabelPos = yLims(1) - 0.02 * diff(yLims);
    for g = 1:nGroups
        text(ax, grpCenter(g), yLabelPos, grpLabels{g}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 9.5);
    end

    if showLegend
        legend(ax, hBox, condLabels, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8.5);
    end
end

function len = getcm(ax, dimension)
    oldUnits = ax.Units;
    ax.Units = 'centimeters';
    pos = ax.Position;
    ax.Units = oldUnits;
    if strcmp(dimension, 'Width')
        len = pos(3);
    else
        len = pos(4);
    end
end