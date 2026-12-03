function [mapX, breakCenters] = setupBrokenXAxisOLD(ax, xData, tol, margin)
% SETUPBROKENXAXIS Compresses gaps > tol down to exact 'margin' on a single axes,
% places break markers at margin/2, and remaps XTickLabels to true values.
%
% Inputs:
%   ax     - Target axes handle (e.g., axA or axInset)
%   xData  - 1D vector of all x-values to be plotted on this axes
%   tol    - Gap threshold above which an axis break is inserted (e.g., 10)
%   margin - Plotted distance left between the two points across the break (e.g., 2)
%
% Outputs:
%   mapX         - Function handle @(x) to transform raw X coordinates to plotted X
%   breakCenters - Plotted X positions where break slashes are drawn

    % 1. Sort unique finite points and find gaps > tol
    xData = xData(:);
    xSorted = unique(xData(isfinite(xData)));
    diffs   = diff(xSorted);
    gapIdx  = find(diffs > tol);

    % If no gaps exceed tolerance, return identity mapping
    if isempty(gapIdx)
        mapX = @(x) x;
        breakCenters = [];
        return;
    end

    % 2. Build piecewise linear mapping (raw X -> compressed plot X)
    segStartRaw = [xSorted(1); xSorted(gapIdx + 1)];
    segEndRaw   = [xSorted(gapIdx); xSorted(end)];
    nSegs       = numel(segStartRaw);

    segStartPlot = zeros(nSegs, 1);
    segEndPlot   = zeros(nSegs, 1);
    breakCenters = zeros(nSegs - 1, 1);

    segStartPlot(1) = segStartRaw(1);
    for s = 1:nSegs
        segLen = segEndRaw(s) - segStartRaw(s);
        segEndPlot(s) = segStartPlot(s) + segLen;
        if s < nSegs
            % Leave exact `margin` between end of segment s and start of s+1
            breakCenters(s)     = segEndPlot(s) + margin / 2;
            segStartPlot(s + 1) = segEndPlot(s) + margin;
        end
    end

    % Vectorized mapping function for any raw X array
    mapX = @(x) mapRawToPlot(x, segStartRaw, segEndRaw, segStartPlot);

    % 3. Configure X-ticks per segment using clean tick intervals
    % 3. Configure X-ticks per segment using clean integer / half-integer steps
    allTicksRaw  = [];
    allTicksPlot = [];
    for s = 1:nSegs
        rawSpan = segEndRaw(s) - segStartRaw(s);
        if rawSpan == 0
            % Single isolated point (e.g., T): place tick right on it
            ticksS = segStartRaw(s);
        else
            % Snap to clean intervals (0.5, 1, 2, 5, 10...)
            niceSteps = [0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 20, 25, 50, 100];
            targetStep = rawSpan / 3;
            [~, idx] = min(abs(niceSteps - targetStep));
            step = niceSteps(idx);
            
            ticksS = ceil(segStartRaw(s)/step)*step : step : floor(segEndRaw(s)/step)*step;
            if numel(ticksS) < 2
                ticksS = round([segStartRaw(s), segEndRaw(s)], 1);
            end
        end
        allTicksRaw  = [allTicksRaw, ticksS(:).']; %#ok<AGROW>
        allTicksPlot = [allTicksPlot, mapX(ticksS(:).')]; %#ok<AGROW>
    end

    % Ensure unique sorted ticks & format cleanly (%.2g or %.1f for clean numbers)
    [allTicksPlot, uIdx] = unique(allTicksPlot);
    allTicksRaw = allTicksRaw(uIdx);
    trueLabels  = arrayfun(@(v) sprintf('%.3g', v), allTicksRaw, 'UniformOutput', false);

    set(ax, 'XLim', [segStartPlot(1) - margin*0.3, segEndPlot(end) + margin*0.4], ...
            'XTickMode', 'manual', ...
            'XTickLabelMode', 'manual', ...
            'XTick', allTicksPlot, ...
            'XTickLabel', trueLabels, ...
            'TickDir', 'out', 'Box', 'off');
end

function xPlot = mapRawToPlot(xRaw, segStartRaw, segEndRaw, segStartPlot)
    xPlot = nan(size(xRaw));
    for s = 1:numel(segStartRaw)
        if s == 1
            mask = xRaw <= segEndRaw(s);
        elseif s == numel(segStartRaw)
            mask = xRaw >= segStartRaw(s);
        else
            mask = (xRaw >= segStartRaw(s)) & (xRaw <= segEndRaw(s));
        end
        xPlot(mask) = segStartPlot(s) + (xRaw(mask) - segStartRaw(s));
    end
end