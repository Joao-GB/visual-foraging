function h = BreakXAxisHist(x, start, stop, nbins)
% BreakXAxisHist Create a histogram with a broken x-axis.
%
% h = BreakXAxisHist(x, start, stop, nbins)
%
% x      : Input data
% start  : Start of the break
% stop   : End of the break
% nbins  : Number of histogram bins (optional)
%
% The histogram bins within the break are removed, and the
% remaining bins to the right are shifted to close the gap.

    if nargin < 4 || isempty(nbins)
        nbins = 50;
    end

    if start >= stop
        error('start must be smaller than stop.');
    end

    % Create the original histogram.
    [counts, edges] = histcounts(x, nbins);

    % Bin centers and widths.
    centers = edges(1:end-1) + diff(edges)/2;
    binwidths = diff(edges);

    % Keep bins completely outside the break.
    keep = edges(2:end) <= start | edges(1:end-1) >= stop;

    centers = centers(keep);
    counts = counts(keep);
    binwidths = binwidths(keep);

    % Compress the x-axis to the right of the break.
    centers(centers >= stop) = centers(centers >= stop) ...
                              - (stop - start);

    % Plot the histogram using the original bin widths.
    h = bar(centers, counts, 1, ...
        'FaceColor', [0.2 0.5 0.8], ...
        'EdgeColor', 'none');

    % Set the bar widths according to the original bins.
    h.BarWidth = 1;

    % Add break marks.
    ax = gca;
    hold(ax, 'on');

    ylimits = ylim(ax);

    xbreak = start;

    plot(ax, [xbreak-0.1 xbreak+0.1], ...
        [ylimits(1) ylimits(1)+0.04*diff(ylimits)], ...
        'k-', 'LineWidth', 1.5);

    plot(ax, [xbreak-0.1 xbreak+0.1], ...
        [ylimits(2)-0.04*diff(ylimits) ylimits(2)], ...
        'k-', 'LineWidth', 1.5);

    hold(ax, 'off');

    xlabel('x (with axis break)');
    ylabel('Count');

end
