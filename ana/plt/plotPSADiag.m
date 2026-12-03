function plotPSADiag(dPerCond, mat, ax, markerSize)
    if nargin<4, markerSize = 50; end 

        colDots = repmat(mat.drP.grey,  [1 3]);
        colMain = repmat(mat.drP.black, [1 3]);

        hold(ax, 'on')
        scatter(ax, dPerCond(:,1),dPerCond(:,2), markerSize, colDots, 'filled'); hold on;
        aSum = std(dPerCond(:,1)+dPerCond(:,2)); aMinus = std(dPerCond(:,1)-dPerCond(:,2));
        cx = mean(dPerCond(:,1)); cy = mean(dPerCond(:,2));

        theta = linspace(0, 2*pi, 300); x0 = aSum * cos(theta); y0 = aMinus * sin(theta);
        R = [cos(pi/4), -sin(pi/4); sin(pi/4),  cos(pi/4)]; ellipse = -R * [x0; y0];
        x = ellipse(1,:) + cx; y = ellipse(2,:) + cy;

        plot(ax, x, y, 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5);
        scatter(ax, cx, cy, markerSize*1.1, colMain, 'filled');
        
        L = ceil(max(dPerCond(:))); 
        axLims = [-.25 L]; axis equal; 
        ylim(axLims); 
        xlim(axLims); plot(axLims, axLims, 'Color', colMain);
        xlabel('Sacc. d'''); ylabel('Non-sacc. d'' '); 
        set(gca,'TickDir', 'out', 'Box', 'off','FontSize', 8);
end