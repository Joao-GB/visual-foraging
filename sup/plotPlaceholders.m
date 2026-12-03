function fig = plotPlaceholders(P, options)
% plotColoredTrajectory(st(i).eyeMovs.data.filt_lin', 1000, limsTotal, limsPlot, 'xlim', screenHalfDva(1)*[-1 1], 'ylim', screenHalfDva(2)*[-1 1])
    arguments
        P (:,2) double
        options.xlim = []
        options.ylim = []
        options.radius (1,1) double {mustBePositive} = 50
    end

    % Create figure
    fig = figure;
    set(gcf, 'Color', 'none');
    set(gca, 'Color', 'none');
    hold on;

    % Plot placeholders
    scatter(P(:,1), P(:,2), options.radius, ...
        'Marker', 'o', ...
        'MarkerFaceColor', [0.3 0.3 0.3], ...
        'MarkerEdgeColor', 'none');

    % Axis limits
    if isempty(options.xlim)
        xlim([min(P(:,1)), max(P(:,1))]);
    else
        xlim(options.xlim);
    end

    if isempty(options.ylim)
        ylim([min(P(:,2)), max(P(:,2))]);
    else
        ylim(options.ylim);
    end
    xl = xlim(gca);
    yl = ylim(gca);
    
    rectangle('Position', [xl(1), yl(1), diff(xl), diff(yl)], ...
    'EdgeColor', 'g', ...
    'LineWidth', 1, ...
    'FaceColor', 'none');

    % Figure formatting
    axis equal;
    axis off;

    hold off;

end