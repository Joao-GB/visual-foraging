function fig = plotColoredTrajectory(P, fs, limsTotal, limsPlot, options)
% Em vez de i, usar o output da função que gera a Fig2
% i=1412 (ou 1721 sem remover os good do meu); fs = mat.prm.fs
% screenHalfDva = pixel_to_dva(mat.dpP.winCenter, 'dist', mat.prm.screenDist, 'width', mat.dpP.monitorW_mm/10, 'res', mat.dpP.screenRes.width);
% limsTotal = [st(i).phaseLimsTime(1,1), st(i).phaseLimsTime(3,1)]; limsPlot = st(i).phaseLimsTime(1,1)+[0, 1.5];
% plotColoredTrajectory(st(i).eyeMovs.data.filt_lin', fs, limsTotal, limsPlot, 'xlim', screenHalfDva(1)*[-1 1], 'ylim', screenHalfDva(2)*[-1 1])

    arguments
        P (:,2) double
        fs (1,1) double {mustBePositive}
        limsTotal (1,2) double
        limsPlot (1,2) double
        options.xlim = []
        options.ylim = []
    end

    % Validate time limits
    assert(limsTotal(1) < limsTotal(2), ...
        'limsTotal must be increasing.');

    assert(limsPlot(1) < limsPlot(2), ...
        'limsPlot must be increasing.');

    assert(limsPlot(1) >= limsTotal(1) && ...
           limsPlot(2) <= limsTotal(2), ...
        'limsPlot must be contained within limsTotal.');

    % Generate time vector
    t = (0:size(P,1)-1)' / fs;

    % Select samples within plotting interval
    idxPlot = t >= limsPlot(1) & t <= limsPlot(2);

    Pplot = P(idxPlot,:);
    tPlot = t(idxPlot);

    assert(size(Pplot,1) >= 2, ...
        'At least two samples must be available in limsPlot.');

    % Normalize time using total limits
    c = (tPlot - limsTotal(1)) ./ ...
        (limsTotal(2) - limsTotal(1));

    % Create figure
    fig = figure;
    set(gcf, 'Color', [.5 .5 .5]);
    set(gca, 'Color', 'none');
    hold on;

    X = Pplot(:,1);
    Y = Pplot(:,2);
    
    % Calculate local tangent
    dx = gradient(X);
    dy = gradient(Y);
    
    % Calculate normalized perpendicular direction
    normT = hypot(dx, dy);
    
    nx = -dy ./ max(normT, eps);
    ny =  dx ./ max(normT, eps);
    
    % Small ribbon width
    ribbonWidth = 9e-2;
    
    % Construct ribbon boundaries
    X1 = X + ribbonWidth * nx;
    Y1 = Y + ribbonWidth * ny;
    
    X2 = X - ribbonWidth * nx;
    Y2 = Y - ribbonWidth * ny;

    % Plot trajectory with interpolated colors
    surface( ...
    [X1 X2], ...
    [Y1 Y2], ...
    zeros(length(tPlot),2), ...
    [c c], ...
    'FaceColor', 'interp', ...
    'EdgeColor', 'none');

    % Colormap and color limits
    colormap(slanCM('matter'));%bubblegum, thermal, matter, deep, eclipse, plasma, cividis, bone
%     colormap(turbo);
    clim([0 1]);

    % Axis limits
    if isempty(options.xlim)
        xlim([min(Pplot(:,1)), max(Pplot(:,1))]);
    else
        xlim(options.xlim);
    end

    if isempty(options.ylim)
        ylim([min(Pplot(:,2)), max(Pplot(:,2))]);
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
    axis off

    hold off;

end