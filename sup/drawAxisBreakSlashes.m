function drawAxisBreakSlashes(ax, breakCenters, slashWidth, slashHeightFrac, lineWidth)
if nargin < 5, lineWidth = 1; end
% DRAWAXISBREAKSLASHES Draws white mask + '//' markers on the X-axis spine.
%   slashWidth      - Horizontal width of the '//' gap in plotted X units (e.g., margin * 0.25)
%   slashHeightFrac - Height of slash relative to Y-span (e.g., 0.04)

    if isempty(breakCenters), return; end
    hold(ax, 'on');
    yl    = ylim(ax);
    yBase = yl(1);
    dy    = diff(yl) * slashHeightFrac;
    dx    = slashWidth / 2;

    for k = 1:numel(breakCenters)
        xc = breakCenters(k);
        % 1. White rectangle to erase the black X-axis spine behind the break
        patch(ax, [xc - dx, xc + dx, xc + dx, xc - dx], ...
                  [yBase - 1.5*dy, yBase - 1.5*dy, yBase + 1.5*dy, yBase + 1.5*dy], ...
                  'w', 'EdgeColor', 'none', 'Clipping', 'off');

        % 2. Two parallel diagonal slash lines ('//')
        plot(ax, [xc - dx*1.3, xc - dx*0.1], [yBase - dy, yBase + dy], ...
             'k', 'LineWidth', lineWidth, 'Clipping', 'off');
        plot(ax, [xc + dx*0.1, xc + dx*1.3], [yBase - dy, yBase + dy], ...
             'k', 'LineWidth', lineWidth, 'Clipping', 'off');
    end
end