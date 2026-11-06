axD = nexttile(t, getTile(44, 13+hMargin), [15, 8-hMargin]);


% Encontra os extremos de amplitude das sacadas

allSaccAmp = [trl.saccAmpDva];

xMin = min(allSaccAmp) - 1; xMax = max(allSaccAmp) + 1;

xGrid = linspace(xMin, xMax, 300);


% Curva cumulativa de densidade

yCumulative = zeros(size(xGrid));


hold(axD, 'on');

for j = 1:nSubj

i = allSubj(j);

subjSaccAmp = [trl([trl.subjNum] == i).saccAmpDva];


% Obtém o kernel da densidade

[f, ~] = ksdensity(subjSaccAmp, xGrid, 'Kernel', 'normal');


% Sobrepõe as curvas de densidade

yBaseline = yCumulative;

yCumulative = yBaseline + f;


% Polígono entre as curvas

xPoly = [xGrid, fliplr(xGrid)];

yPoly = [yBaseline, fliplr(yCumulative)];


fill(axD, xPoly, yPoly, colors(j, :), 'EdgeColor', colEdge, 'LineWidth', 0.5, 'FaceAlpha', 0.85);

end

set(axD, 'TickDir', 'out', 'Box', 'off', 'FontSize', 8);

xlabel(axD, 'Saccade amplitude (dva)');

ylabel(axD, 'Cumulative density');

xlim(axD, [xMin, xMax]);

panelTitle(axD, 'd') 




axG = nexttile(t, getTile(61+vMargin, 13+hMargin), [20-vMargin, 8-hMargin]);

    hold(axG, 'on');

    % Calcula as diferenças para todos os trials, independente dos sujeitos
    saccLims =  arrayfun(@(s) s.saccLims, trl, 'UniformOutput',false);
    saccMask = cellfun(@(s) ~isempty(s), saccLims);
    saccTime = arrayfun(@(s) s.saccLims(2), trl(saccMask));
    p3Time = arrayfun(@(s) round(s.phaseLimsTime(3,2)*fs), trl(saccMask));

    [timeDiff, rejected] = rmoutliers(saccTime - p3Time);
    idx = find(saccMask);
    saccMask(idx(rejected)) = false;
    
    xMin = min([0, timeDiff]); xMax = max(timeDiff);
    xGrid = linspace(xMin, xMax, 300);
    
    % Curva cumulativa de densidade
    yCumulative = zeros(size(xGrid));

    for j = 1:nSubj
        i = allSubj(j);

        subjMask = [trl(saccMask).subjNum] == i;
        subjTimeDiff = timeDiff(subjMask);
        
        % Obtém o kernel da densidade
        [f, ~] = ksdensity(subjTimeDiff, xGrid, 'Kernel', 'normal'); 
        
        % Sobrepõe as curvas de densidade
        yBaseline = yCumulative;
        yCumulative = yBaseline + f;
        
        % Polígono entre as curvas
        xPoly = [xGrid, fliplr(xGrid)];
        yPoly = [yBaseline, fliplr(yCumulative)];
        
        fill(axG, xPoly, yPoly, colors(j, :), 'EdgeColor', colEdge, 'LineWidth', 0.5, 'FaceAlpha', 0.85);
    end
    xlim(axG, [xMin, xMax]);
    xlabel(axG, 'Time rel. stim. offset (ms)');
    ylabel(axG, 'Cumulative density');
    set(axG,'TickDir', 'out', 'Box', 'off','FontSize', 8);
    panelTitle(axG, 'g')