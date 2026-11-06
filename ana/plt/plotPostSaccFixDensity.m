function plotPostSaccFixDensity(allProbes,mat)
%% Densidade das fixações (em relação ao centro do estímulo)
width_cm = 9; height_cm = 8;
xProbe = allProbes.sacc.posFix(:,1) - allProbes.sacc.pos(:,1);
yProbe = allProbes.sacc.posFix(:,2) - allProbes.sacc.pos(:,2);

xPreProbe = allProbes.pre.posFix(:,1) - allProbes.sacc.pos(:,1);
yPreProbe = allProbes.pre.posFix(:,2) - allProbes.sacc.pos(:,2);

xNSaccProbe = allProbes.nSacc.pos(:,1) - allProbes.sacc.pos(:,1);
yNSaccProbe = allProbes.nSacc.pos(:,2) - allProbes.sacc.pos(:,2);

gridSize = 200;
xGrid = linspace(min(xProbe)-2, max(xProbe)+2, gridSize);
yGrid = linspace(min(yProbe)-2, max(yProbe)+2, gridSize);
[X, Y] = meshgrid(xGrid, yGrid);

colorPreFix  = repmat(mat.drP.blackGrey, [1 3]);
colorNSacc   = mat.drP.orange;
alphaLevel = 0.5;

% Pro kernel
bandwidth = 0.5;
density = zeros(size(X));
for i = 1:numel(xProbe)
    density = density + exp(-((X - xProbe(i)).^2 + (Y - yProbe(i)).^2) / (2 * bandwidth^2));
end
density = density / (numel(xProbe) * 2 * pi * bandwidth^2);

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2.5 2.5, width_cm, height_cm], 'PaperUnits', 'centimeters', 'PaperSize', [width_cm, height_cm]);
set(fig, 'GraphicsSmoothing', 'on');
ax = gca;
hold on; 

%% Não parece ficar bom com essas linhas...
% x_lines = [xPreProbe'; xProbe'; NaN(1, numel(xProbe))];
% y_lines = [yPreProbe'; yProbe'; NaN(1, numel(yProbe))];
% plot(x_lines(:), y_lines(:), 'Color', [0.8 0.8 0.8, alphaLevel], 'LineWidth', 0.3, 'HandleVisibility', 'off');

hDensity = imagesc(ax, xGrid, yGrid, density);
set(ax, 'YDir', 'normal');
colormap(ax, copper);
clim(ax, [0, max(density(:))]);
alphaData = density / max(density(:)); % Scale alpha with density (0 to 1)
set(hDensity, 'AlphaData', alphaData * 0.85); % Max opacity 85%

%% Desenha os círuclos: ROI e tamanho do estímulo
theta = linspace(0, 2*pi, 500);
x_circle = @(r) r * cos(theta);
y_circle = @(r) r * sin(theta);

stmRadius = mat.prm.gaborSize_dva/2 ;
ROI = stmRadius + 2;

plot(x_circle(stmRadius), y_circle(stmRadius), 'k');
hold on; plot(x_circle(ROI), y_circle(ROI), 'k--');


% scatter(xPreProbe, yPreProbe, 5, colorPreFix, 'filled', 'MarkerFaceAlpha', alphaLevel);
scatter(xNSaccProbe, yNSaccProbe, 5, colorNSacc, 'filled', 'MarkerFaceAlpha', alphaLevel);

set(ax, 'TickDir', 'out', 'Box', 'off', 'FontSize', 8);
xlabel(ax, 'Horizontal position rel. to stimulus center (dva)');
ylabel(ax, 'Vertical position (dva)');
axis(ax, 'equal');
