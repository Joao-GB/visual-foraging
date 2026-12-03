function statsTbl = plotForagingFig4Time(trl, goodTrl, probes, mat, allSubj, nPerm, groupLabels, condLabels, saveFig, nTimeBins)
    trl = trl(goodTrl);
    if nargin < 7 || isempty(groupLabels)
        groupLabels = {'short', 'M1', 'M2'};
    end
    if nargin < 8 || isempty(condLabels)
        condLabels = {'Sacc', 'nSacc'};
    end
    if nargin < 9 || isempty(saveFig)
        saveFig = false;
    end
    if nargin < 10 || isempty(nTimeBins)
        nTimeBins = 4; % Equal-width time bins for Figure 3 model-fit check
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

    width_cm = 9; height_cm = 12;
    hMargin = 2; vMargin = 3;
    qLabels = {'Q1', 'Q2', 'Q3', 'Q4'};
    getTile = @(r, c) (r - 1) * 20 + c;

    panelTitle = @(ax, txt) text(ax, ax.XLim(1) - (width_cm/14) * (diff(ax.XLim) / getcm(ax, 'Width')), ...
        ax.YLim(2) + 0.2 * (diff(ax.YLim) / getcm(ax, 'Height')), ...
        txt, 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

    palette1 = [mat.drP.darkBlue; mat.drP.brown];

    %% ====================================================================
    %  FIGURE 1: Per-Condition Sensitivity (Clean Boxplots + Subject Lines)
    %  ====================================================================
    fig1 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2.0, 2.5, width_cm, height_cm], ...
        'PaperUnits', 'centimeters', 'PaperSize', [width_cm, height_cm]);
    set(fig1, 'GraphicsSmoothing', 'on');
    t1 = tiledlayout(75, 20, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax1A = drawBoxPanel(t1, getTile, dPerCondA, groupLabels, condLabels, palette1, ...
        1 + vMargin, 35 - vMargin, 1 + hMargin, 20, 'within', false, 'Sensitivity ({\itd''})');
    panelTitle(ax1A, 'a');

    ax1B = drawBoxPanel(t1, getTile, dPerCondB, qLabels, condLabels, palette1, ...
        39 + vMargin, 73 - vMargin, 1 + hMargin, 20, 'across', false, 'Sensitivity ({\itd''})');
    panelTitle(ax1B, 'b');

    %% ====================================================================
    %  FIGURE 2: Condition Difference per Subject (Sacc - nSacc)
    %  ====================================================================
    dDiffA = dPerCondA(:, 1, :) - dPerCondA(:, 2, :); % 3 x 1 x nSubj
    dDiffB = dPerCondB(:, 1, :) - dPerCondB(:, 2, :); % 4 x 1 x nSubj

    fig2 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [11.5, 2.5, width_cm, height_cm], ...
        'PaperUnits', 'centimeters', 'PaperSize', [width_cm, height_cm]);
    set(fig2, 'GraphicsSmoothing', 'on');
    t2 = tiledlayout(75, 20, 'TileSpacing', 'compact', 'Padding', 'compact');

    paletteDiff = [0.25, 0.25, 0.25];
    diffLabel   = {[condLabels{1}, ' - ', condLabels{2}]};
    yDiffStr    = sprintf('\\Delta{\\itd''} (%s - %s)', condLabels{1}, condLabels{2});

    ax2A = drawBoxPanel(t2, getTile, dDiffA, groupLabels, diffLabel, paletteDiff, ...
        1 + vMargin, 35 - vMargin, 1 + hMargin, 20, 'across', false, yDiffStr);
    panelTitle(ax2A, 'a');

    ax2B = drawBoxPanel(t2, getTile, dDiffB, qLabels, diffLabel, paletteDiff, ...
        39 + vMargin, 73 - vMargin, 1 + hMargin, 20, 'across', false, yDiffStr);
    panelTitle(ax2B, 'b');

    %% ====================================================================
    %  FIGURE 3: Continuous-Time GLM Curves vs. Equal-Width Time-Bin d' (Per Subject)
    %  ====================================================================
    nCols3 = min(nSubj, 2);
    nRows3 = ceil(nSubj / nCols3);
    fig3W  = 4.8 * nCols3;
    fig3H  = 3.8 * nRows3 + 0.8;

    fig3 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [21.0, 2.5, fig3W, fig3H], ...
        'PaperUnits', 'centimeters', 'PaperSize', [fig3W, fig3H]);
    set(fig3, 'GraphicsSmoothing', 'on');
    t3 = tiledlayout(fig3, nRows3, nCols3, 'TileSpacing', 'compact', 'Padding', 'compact');

    axs3    = gobjects(1, nSubj);
    allY    = [];
    intEst  = nan(nSubj, 1);
    intSE   = nan(nSubj, 1);
    intStat = nan(nSubj, 1);
    intPVal = nan(nSubj, 1);

    for i = 1:nSubj
        ax = nexttile(t3);
        axs3(i) = ax;
        hold(ax, 'on');
        yline(ax, 0, '--', 'Color', [0.65, 0.65, 0.65], 'HandleVisibility', 'off');

        subTrl = trl([trl.subjNum] == allSubj(i));

        Y1 = [subTrl.probeResp]';
        Y2 = [subTrl.nSaccProbeResp]';
        Y  = [Y1; Y2];

        X1 = [subTrl.probeCat]'      - 0.5;
        X2 = [subTrl.nSaccProbeCat]' - 0.5;
        X  = [X1; X2];

        C  = [zeros(numel(X1), 1); ones(numel(X2), 1)] - 0.5;

        sOff  = arrayfun(@(s) s.phaseLimsTime(3,2), subTrl);
        fOff  = arrayfun(@(s) s.P3FixLimsTime(end,end), subTrl);
        L_raw = fOff(:) - sOff(:);
        L     = repmat(L_raw, [2, 1]);

        % Fit continuous probit GLM on L > 0
        T_sub = table(Y, X, C, L, 'VariableNames', {'Report', 'Cat', 'Cond', 'Lat'});
        T_pos = T_sub(T_sub.Lat > 0, :);
        latMean = mean(T_pos.Lat);
        T_pos.Lat_c = T_pos.Lat - latMean;

        mdl = fitglm(T_pos, 'Report ~ Cat * Cond * Lat_c', 'Distribution', 'Binomial', 'Link', 'probit');
        sdt = extractSDT(mdl, 'Cat', {'Cond'});

        % Extract 3-way interaction stats
        coefRow    = mdl.Coefficients('Cat:Cond:Lat_c', :);
        intEst(i)  = coefRow.Estimate;
        intSE(i)   = coefRow.SE;
        intStat(i) = coefRow.tStat;
        intPVal(i) = coefRow.pValue;

        % 1. Continuous GLM curves across this subject's L > 0 range
        posVals = L_raw(L_raw > 0);
        posTrl  = subTrl(L_raw > 0);
        tGrid   = linspace(min(posVals), max(posVals), 100);

        dSaccLine  = sdt.dprime(-0.5, tGrid - latMean);
        dNSaccLine = sdt.dprime(+0.5, tGrid - latMean);

        h1 = plot(ax, tGrid, dSaccLine,  '-', 'Color', palette1(1, :), 'LineWidth', 1.6);
        h2 = plot(ax, tGrid, dNSaccLine, '-', 'Color', palette1(2, :), 'LineWidth', 1.6);

        % 2. Empirical d' dots in equal-width time bins
        binEdges  = linspace(min(posVals), max(posVals), nTimeBins + 1);
        tBinMean  = nan(1, nTimeBins);
        dBinSacc  = nan(1, nTimeBins);
        dBinNSacc = nan(1, nTimeBins);

        for b = 1:nTimeBins
            if b == 1
                bIdx = posVals >= binEdges(b) & posVals <= binEdges(b+1);
            else
                bIdx = posVals >  binEdges(b) & posVals <= binEdges(b+1);
            end
            if any(bIdx)
                tBinMean(b) = mean(posVals(bIdx));
                [mb, ~] = getPSAeffect(posTrl(bIdx), 0);
                dBinSacc(b)  = mb.sacc.d;
                dBinNSacc(b) = mb.nSacc.d;
            end
        end

        scatter(ax, tBinMean, dBinSacc,  26, palette1(1, :), 'filled', ...
            'MarkerEdgeColor', 'w', 'LineWidth', 0.6, 'HandleVisibility', 'off');
        scatter(ax, tBinMean, dBinNSacc, 26, palette1(2, :), 'filled', ...
            'MarkerEdgeColor', 'w', 'LineWidth', 0.6, 'HandleVisibility', 'off');

        allY = [allY, dSaccLine, dNSaccLine, dBinSacc, dBinNSacc]; %#ok<AGROW>

        set(ax, ...
            'XLim', [min(posVals) - 0.03 * range(posVals), max(posVals) + 0.03 * range(posVals)], ...
            'FontName', 'Helvetica', ...
            'FontSize', 9, ...
            'TickDir', 'out', ...
            'Box', 'off', ...
            'LineWidth', 0.9);

%         if i == 1
%             legend(ax, [h1, h2], condLabels, 'Location', 'best', 'Box', 'off', 'FontSize', 8);
%         end
    end

    % Unify Y-limits across all subject panels and place 'S#' label inside top-left
    yMin  = min(allY, [], 'omitnan');
    yMax  = max(allY, [], 'omitnan');
    yPad  = 0.14 * (yMax - yMin + eps);
    yLims = [min(0, yMin) - yPad, yMax + yPad];

    for i = 1:nSubj
        ylim(axs3(i), yLims);
        text(axs3(i), 0.8, 0.95, sprintf('S%d', allSubj(i)), ...
            'Units', 'normalized', ...
            'FontSize', 10, ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'top');
    end

    xlabel(t3, 'Latency (s)', 'FontSize', 10.5, 'FontWeight', 'bold');
    ylabel(t3, 'Sensitivity ({\itd''})', 'FontSize', 10.5, 'FontWeight', 'bold');
%     legend(ax3, hLeg, condLabels, 'Location', 'best', 'Box', 'off', 'FontSize', 8.5);

    if saveFig
        exportgraphics(fig1, 'Fig4_Time.pdf', 'ContentType', 'vector');
        exportgraphics(fig2, 'Fig4_Time_Diff.pdf', 'ContentType', 'vector');
        exportgraphics(fig3, 'Fig4_Time_ModelFit.pdf', 'ContentType', 'vector');
    end

    statsTbl = table(allSubj(:), intEst, intSE, intStat, intPVal, intPVal < 0.05, ...
        'VariableNames', {'Subj', 'Estimate', 'SE', 'tStat', 'pValue', 'Significant'});
    disp('--- Three-way interaction (Cat:Cond:Lat_c) per subject (L > 0) ---');
    disp(statsTbl);
end

%% Helper to render a multi-group boxchart + left stripplot panel inside the master grid
function ax = drawBoxPanel(t, getTile, dPerCond, grpLabels, condLabels, palette, rStart, rEnd, cStart, cEnd, lineMode, showLegend, yLabelStr)
    if nargin < 13 || isempty(yLabelStr)
        yLabelStr = 'Sensitivity ({\itd''})';
    end
    [nGroups, nConds, nSubj] = size(dPerCond);

    rowSpan = rEnd - rStart + 1;
    colSpan = cEnd - cStart + 1;
    ax = nexttile(t, getTile(rStart, cStart), [rowSpan, colSpan]);
    hold(ax, 'on');

    yline(ax, 0, '--', 'Color', [0.65, 0.65, 0.65], 'HandleVisibility', 'off');

    if nConds == 1
        groupStep   = 1.6;
        condOffsets = 0;
        boxWidth    = 0.34;
    else
        groupStep   = 3.0;
        condOffsets = [-0.5, +0.5];
        boxWidth    = 0.26;
    end

    boxShift   = +0.16;
    stripShift = -0.16;
    rng(42);
    jitter     = (rand(1, nSubj) - 0.5) * 0.08;

    xStripAll = zeros(nGroups, nConds, nSubj);
    xBoxBase  = zeros(nGroups, nConds);
    grpCenter = zeros(1, nGroups);

    for g = 1:nGroups
        grpCenter(g) = (g - 1) * groupStep + 1.5;
        xConds = grpCenter(g) + condOffsets;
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
                'BoxWidth', boxWidth, ...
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
    if strcmp(lineMode, 'within') && nConds > 1
        for g = 1:nGroups
            xMat = squeeze(xStripAll(g, :, :));
            yMat = squeeze(dPerCond(g, :, :));
            plot(ax, xMat, yMat, '-', 'Color', [0.78, 0.78, 0.78, 0.7], ...
                'LineWidth', 0.8, 'HandleVisibility', 'off');
        end
    elseif strcmp(lineMode, 'across')
        for c = 1:nConds
            lineCol = [palette(c, :), 0.28];
            xMat = squeeze(xStripAll(:, c, :));
            yMat = squeeze(dPerCond(:, c, :));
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

    xHalfSpan = max(abs(condOffsets)) + 0.65;
    set(ax, ...
        'XLim', [grpCenter(1) - xHalfSpan, grpCenter(end) + xHalfSpan], ...
        'YLim', yLims, ...
        'FontName', 'Helvetica', ...
        'FontSize', 9.5, ...
        'TickDir', 'out', ...
        'Box', 'off', ...
        'LineWidth', 0.9);
    ax.XAxis.Visible = 'off';
    ylabel(ax, yLabelStr, 'FontSize', 10.5, 'FontWeight', 'bold');

    yLabelPos = yLims(1) - 0.02 * diff(yLims);
    for g = 1:nGroups
        text(ax, grpCenter(g), yLabelPos, grpLabels{g}, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 9.5);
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