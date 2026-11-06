function plotFixDurations(trl, drP, auxTrl)
    if nargin < 3, auxTrl = ''; end
    % PLOTFIXDURATIONS
    % Compares fixation durations across all observations and between
    % non-PSA and PSA fixations.
    %
    % Upper subplot: all fixation durations.
    % Lower subplot: overlapping distributions for non-PSA and PSA
    % fixations, normalized independently to percentages.
    %
    % Requires:
    %   trl - structure array containing forHistFixDur
    %   drP - structure containing white and paleBrown RGB colors

    %% Extract fixation durations

    % All fixation durations
    auxAllDurs = [auxTrl.forHistFixDur];
    auxAllDurs = auxAllDurs(:);

    allDurs = [trl.forHistFixDur];
    allDurs = allDurs(:);

    % Non-PSA fixation durations: all except the last in each trial
    nonPSADurs = arrayfun(@(s) s.forHistFixDur(1:end-1), ...
                          trl, 'UniformOutput', false);
    nonPSADurs = [nonPSADurs{:}];
    nonPSADurs = nonPSADurs(:);

    % PSA fixation durations: last fixation in each trial
    PSADurs = arrayfun(@(s) s.forHistFixDur(end), ...
                       trl, 'UniformOutput', false);
    PSADurs = [PSADurs{:}];
    PSADurs = PSADurs(:);

    %% Colors

    colorAux    = repmat(drP.grey, [1 3]);
    colorNonPSA = repmat(drP.white, [1 3]);
    colorPSA    = drP.paleBrown;

    % Intermediate color for the upper histogram
    colorAll = (colorNonPSA + colorPSA) / 2;

    %% Shared x-axis limits

    allData = [auxAllDurs; allDurs; nonPSADurs; PSADurs];
    allData = allData(isfinite(allData));

    if isempty(allData)
        warning('plotFixDurations:NoData', ...
                'No finite fixation durations available to plot.');
        return
    end

    minX = floor(min(allData) * 10) / 10;
    maxX = ceil(max(allData) * 10) / 10;

    % Ensure a nonzero range for constant-valued data
    if minX == maxX
        minX = minX - 0.05;
        maxX = maxX + 0.05;
    end

    xLims = [minX maxX];

    %% Bin edges
    % The upper and lower subplots may use different bin widths.
    % Within the lower subplot, both histograms use identical bin edges.

    binWidthAll = 0.05;
    binWidthGroups = 0.05;

    binEdgesAll = minX:binWidthAll:maxX;
    binEdgesGroups = minX:binWidthGroups:maxX;

    % Ensure the final edge covers the full x-axis range
    if binEdgesAll(end) < maxX
        binEdgesAll(end+1) = maxX;
    end

    if binEdgesGroups(end) < maxX
        binEdgesGroups(end+1) = maxX;
    end

    %% Figure

    figure('Name', 'Fixation Durations', ...
           'Color', 'w', ...
           'Position', [100 100 1100 650]);

    t = tiledlayout(2, 2, ...
                    'TileSpacing', 'loose', ...
                    'Padding', 'normal');

    %% Upper subplot: all fixation durations

    ax1 = nexttile(1, [1 2]);
    hold(ax1, 'on');

    histogram(ax1, auxAllDurs, binEdgesAll, ...
              'Normalization', 'probability', ...
              'FaceColor', colorAux, ...
              'EdgeColor', 'k', ...
              'FaceAlpha', 0.85);

    histogram(ax1, allDurs, binEdgesAll, ...
              'Normalization', 'probability', ...
              'FaceColor', colorAll, ...
              'EdgeColor', 'w', ...
              'FaceAlpha', 0.85);
    medDur = median(allDurs, 'omitnan');

    xline(ax1, medDur, '--', ...
          'Color', colorPSA, ...
          'LineWidth', 2);

    % Convert probability to percentage
%     ax1.YAxis.Exponent = 0;
%     ytickformat(ax1, 'percentage');

    % Alternatively, use percentage values explicitly:
    % histogram(ax1, allDurs, binEdgesAll, ...
    %           'Normalization', 'countdensity', ...)

    xlim(ax1, xLims);
    xlabel(ax1, 'Duração da fixação (s)');
    ylabel(ax1, 'Densidade');
    title(ax1, 'Todas as fixações');

     legend(ax1, {'Todos trials', 'Trials válidos'}, ...
           'Location', 'best');

    grid(ax1, 'on');
    fixAxisOffset(ax1);

    %% Lower subplot: non-PSA vs PSA fixation durations

    ax2 = nexttile(3, [1 2]);
    hold(ax2, 'on');

    % Non-PSA: normalized independently
    histogram(ax2, nonPSADurs, binEdgesGroups, ...
              'Normalization', 'probability', ...
              'FaceColor', colorNonPSA, ...
              'EdgeColor', 'k', ...
              'FaceAlpha', 0.65);

    % PSA: normalized independently
    histogram(ax2, PSADurs, binEdgesGroups, ...
              'Normalization', 'probability', ...
              'FaceColor', colorPSA, ...
              'EdgeColor', 'w', ...
              'FaceAlpha', 0.75);

    hold(ax2, 'off');

%     ax2.YAxis.Exponent = 0;
%     ytickformat(ax2, 'percentage');

    xlim(ax2, xLims);
    xlabel(ax2, 'Duração da fixação (s)');
    ylabel(ax2, 'Densidade');
    title(ax2, 'Fixações forrageamento vs pré-sacádico');

    legend(ax2, {'Forrageamento', 'Pré-sacádico'}, ...
           'Location', 'best');

    grid(ax2, 'on');
    fixAxisOffset(ax2);

    %% Link x-axes

    linkaxes([ax1, ax2], 'x');

    %% Global title

    title(t, 'Distribuição das durações de fixação ', ...
          'FontSize', 14, ...
          'FontWeight', 'bold');

end


function fixAxisOffset(ax)
    % Apply consistent axis formatting and a small vertical padding.

    set(ax, 'TickDir', 'out', 'Box', 'off');

    drawnow;

    yl = ylim(ax);
    ylim(ax, [-0.003 * diff(yl), yl(2)]);
end