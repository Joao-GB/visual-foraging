function trlIdx = plotForagingFig2Descriptive(trl, goodTrl, probes, mat, whichSubj, allSubj, saveFig, trlIdx)
    whichTrials = find([trl.subjNum] == whichSubj);
    whichTrials([trl(whichTrials).trlKeep] == 0) = [];
    if nargin < 7, saveFig = false; end
    if nargin < 8
        trlIdx = randsample(whichTrials, 1);
    else
        if ~ismember(trlIdx, whichTrials)
            error('O ínidice %d não diz respeito ao sujeito %d!', trlIdx, whichSubj)
        end
    end

    width_cm = 14; height_cm = 16;
    
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2.5 2.5, width_cm, height_cm], 'PaperUnits', 'centimeters', 'PaperSize', [width_cm, height_cm]);
    set(fig, 'GraphicsSmoothing', 'on');

    t = tiledlayout(80, 20, 'TileSpacing', 'compact', 'Padding', 'compact');

    getTile = @(r, c) (r - 1) * 20 + c;
%     makeInvisible = @(ax) set(ax, 'XColor','none', 'YColor','none', 'Color','none');
    panelTitle = @(ax, txt) text(ax, ax.XLim(1) - 1 * (diff(ax.XLim) / getcm(ax, 'Width')), ...
    ax.YLim(2) + 0.2 * (diff(ax.YLim) / getcm(ax, 'Height')), ...
    txt, 'FontSize', 12, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    panelTitle1 = @(ax, txt) text(ax, ax.XLim(1) - .3 * (diff(ax.XLim) / getcm(ax, 'Width')), ...
    ax.YLim(2) - 0.3 * (diff(ax.YLim) / getcm(ax, 'Height')), ...
    txt, 'FontSize', 12, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

    hMargin = 1; vMargin = 2;
    %% Painel A: exemplo de trajetória
%     axLetterA = nexttile(t, getTile(1, 1), [20 1]);
%     text(axLetterA, 0, 1, 'a', 'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold');
    axA = nexttile(t, getTile(1+vMargin, 1+hMargin), [20-vMargin, 20-hMargin]);
    phase5Dur = .3;
    
    % -- Variáveis comuns a todas as partes do painel --
    fs = trl(1).eyeMovs.exp_setup.frequency;
    trlPlotEnd = round((trl(trlIdx).phaseLimsTime(4,2) + phase5Dur)*fs);
    trlIdxEyeData = trl(trlIdx).eyeMovs.data.filt_lin(:, 1:trlPlotEnd);
    

    time = (0:1:(size(trlIdxEyeData, 2)-1))/fs;

    allData = [trlIdxEyeData(1,:), trlIdxEyeData(2,:)];
    yMinData = floor(min(allData) / 5) * 5;
    yMaxData = ceil(max(allData) / 5) * 5;

    scarfHeight = 0.08 * (yMaxData - yMinData); % ~8% of data span height
    yScarfTop   = yMinData - scarfHeight;
    yScarfBot   = yMinData - 2 * scarfHeight;

    yLims = [yScarfBot - scarfHeight, yMaxData + 4*scarfHeight];

    % -- Plota chaves em cima (ou manchas atrás) dos intervalos relevantes --
    hold on;
    for phase = 1:5
        if phase == 5
            phaseLims = trl(trlIdx).phaseLimsTime(4,2) + [0 phase5Dur];
        else
            phaseLims = trl(trlIdx).phaseLimsTime(phase,:);
        end


        if mod(phase, 2) == 1
            hFill = fill(axA, [phaseLims(1), phaseLims(2), phaseLims(2), phaseLims(1)], ...
                              [yMinData, yMinData, yMaxData, yMaxData], ...
                              repmat(.9, [1 3]), 'EdgeColor', 'none');
            uistack(hFill, 'bottom');
        end
%         [bracketTimes, bracketCurve] = roundBracket(phaseLims, 2*fs, .012);
%         bracketCurve = bracketCurve + 1.05*yMaxData;
%         plot(ax1, bracketTimes, bracketCurve, 'Color', [.3 .3 .3], 'LineStyle', '-', 'LineWidth', .8);

        xCenter = mean(phaseLims);
        yPos    = yMaxData + 0.02 * (yMaxData - yMinData);
%         yPos    = max(bracketCurve) + 0.02 * (yMaxData - yMinData);

        text(axA, xCenter, yPos, num2str(phase), 'Color', repmat(.6, [1 3]), 'FontSize', 7, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end

    % -- Plota o traço da amplitude de um trial --
    yTicks = yMinData : 5 : yMaxData;
    plot(time, trlIdxEyeData(1,:), 'k', 'LineWidth', 1.2); hold on;
    plot(time, trlIdxEyeData(2,:), 'Color', repmat(.5, [1,3]), 'LineWidth', 1.2); hold on;
    ylabel(axA, 'Gaze position (dva)');
    xlabel(axA, 'Time (s)');
    set(axA,'TickDir', 'out', 'Box', 'off','FontSize', 8,'YTick', yTicks);

    % -- Plota o scarf plot --
    ylim(axA, yLims);
    xlim(axA, [0, time(end)]);
    xticks(axA, 0:0.5:time(end));

    colFix   = mat.drP.paleBrown;
    colSacc  = mat.drP.green;
    colPSO   = mat.drP.orange;
    colBlk   = repmat(mat.drP.black, [1 3]);

    fixLims = trl(trlIdx).eyeMovs.fixations.lims;
    sacLims = trl(trlIdx).eyeMovs.saccades.lims;
    psoLims = trl(trlIdx).eyeMovs.psos.lims;
    blkLims = trl(trlIdx).eyeMovs.blinks.lims;

    colors = {colFix, colSacc, colPSO, colBlk};
    lims = {fixLims, sacLims, psoLims, blkLims};
    
    for c = 1:4
        lim = lims{c};
        if isempty(lim), continue; end
        
        for k = 1:size(lim,2)
            % Uma condição de reachedMax mas que nem precisa começar a
            % plotar
            if lim(1,k) >= trlPlotEnd, break; end
            tStart = time(lim(1,k));
            reachedMax = lim(2,k) >= trlPlotEnd;
            tEnd   = time(min(lim(2,k), trlPlotEnd));
            
            fill(axA, [tStart, tEnd, tEnd, tStart], ...
                 [yScarfBot, yScarfBot, yScarfTop, yScarfTop], ...
                 colors{c}, 'EdgeColor', 'none');
            hold on;
            % Linhas verticais de início e fim até a curva mais alta
            if c == 2
                maxHeight = [max(trlIdxEyeData(:,lim(1,k))) max(trlIdxEyeData(:,lim(2,k)))];
                maxHeight = repmat(max(maxHeight), [1,2]) + .5;
                line([tStart tStart], [yScarfBot, maxHeight(1)], 'Color', colSacc, 'LineStyle', '--', 'LineWidth', 1)
                line([tEnd tEnd], [yScarfBot, maxHeight(2)], 'Color', colSacc, 'LineStyle', '--', 'LineWidth', 1)

%                 xline([tStart tEnd], 'Color', colSacc, 'LineStyle', '-', 'LineWidth', 1)
            end
            if reachedMax, break; end
        end
    end

    % Adiciona um retângulo translúcido para indicar que o trial
    % continua

    totalWidth = 0.15;
    fadeWidth = 0.125;
    xEnd = time(end);
    xStartFade = max(0, xEnd - totalWidth);
    nonFadeWidth = round((totalWidth-fadeWidth)/totalWidth*100);
    fadeWidth = 100 - nonFadeWidth;
    
    % Usa gradiente
    fadeCols = ones(1, 100, 3);
    alphaGrad = repmat([linspace(0, 1, fadeWidth) ones(1, nonFadeWidth)], [1, 1]);
    
    hFade = image(axA, [xStartFade, xEnd], yLims, fadeCols,'AlphaData', alphaGrad, 'AlphaDataMapping', 'none');
    uistack(hFade, 'top');
    
    % Adiciona reticências sobre o desenho
%     text(axA, xEnd - 0.01, mean(yLims), '...', ...
%         'Color', [0.3 0.3 0.3], ...
%         'FontSize', 10, ...
%         'FontWeight', 'bold', ...
%         'HorizontalAlignment', 'right', ...
%         'VerticalAlignment', 'middle');

    panelTitle(axA, 'a')

    clearvars -except trl probes mat whichSubj allSubj trlIdx time colPSO colSacc colBlk colFix t getTile panelTitle panelTitle1 hMargin vMargin ROI M goodTrl saveFig fig
    
    %% Painel B: fixações pré-sacádicas em relação às pós-sacádicas
    axB = nexttile(t, getTile(21+vMargin, 1+hMargin), [30-vMargin, 12-hMargin]);
    hold(axB, 'on');

    nSubj = numel(allSubj);

    % -- Histograma polar --
    subjIdx = find(allSubj == whichSubj);
    numBins = 20;
    binEdges = getCardinalCenteredEdges(numBins);
    bwCircHist = .15;

    % Encontra o máximo dos bins para normalizar tudo com ele
    M = -Inf;
    for j = 1:nSubj
        xPreProbe = probes(j).pre.posFix(:,1) - probes(j).sacc.pos(:,1);
        yPreProbe = probes(j).pre.posFix(:,2) - probes(j).sacc.pos(:,2);
        actualSaccAngle = angle(complex(xPreProbe, yPreProbe));
        actualSaccAngle = mod(actualSaccAngle - binEdges(1), 2*pi) + binEdges(1);

        anglesExt = [actualSaccAngle - 2*pi; actualSaccAngle; actualSaccAngle + 2*pi];
        thetaGrid = linspace(-pi, pi, 501);

        [fExt, ~] = ksdensity(anglesExt, thetaGrid, 'Kernel', 'normal', 'Bandwidth', bwCircHist);
        m = max(fExt); 
        if m > M
            M = m; 
        end
    end

    % Define as cores como interpolação entre os extremos
%     colFirst = mat.drP.darkRed; colLast = mat.drP.darkBlue; 
    colEdge = repmat(.2, [1 3]);
    colors = slanCM('bold', nSubj);%[linspace(colFirst(1), colLast(1), nSubj)', linspace(colFirst(2), colLast(2), nSubj)', linspace(colFirst(3), colLast(3), nSubj)']; 

    stmRadius = mat.prm.gaborSize_dva/2 ;
    ROI = stmRadius + 2;
    
    polarCenter = [0 0]; %12*ones(1,2);
    maxHistRadius = 2.5*ROI;      %ROI - .1;

    xProbe = probes(subjIdx).sacc.posFix(:,1) - probes(subjIdx).sacc.pos(:,1);
    yProbe = probes(subjIdx).sacc.posFix(:,2) - probes(subjIdx).sacc.pos(:,2);
    
    xPreProbe = probes(subjIdx).pre.posFix(:,1) - probes(subjIdx).sacc.pos(:,1);
    yPreProbe = probes(subjIdx).pre.posFix(:,2) - probes(subjIdx).sacc.pos(:,2);
    actualSaccAngle = angle(complex(xPreProbe, yPreProbe)); actualSaccAngle = mod(actualSaccAngle - binEdges(1), 2*pi) + binEdges(1);

    anglesExt = [actualSaccAngle - 2*pi; actualSaccAngle; actualSaccAngle + 2*pi];
    thetaGrid = linspace(-pi, pi, 501);

    [fExt, ~] = ksdensity(anglesExt, thetaGrid, 'Kernel', 'normal', 'Bandwidth', bwCircHist);

    rho = (fExt / M) * maxHistRadius;

    xOutline = polarCenter(1) + rho .* cos(thetaGrid);
    yOutline = polarCenter(2) + rho .* sin(thetaGrid);
    
    plot(axB, xOutline, yOutline, 'Color', colors(subjIdx, :), 'LineWidth', 1.5);    

    % Versão antiga, em que desenha as cunhas
%     histFill = colors(subjIdx, :);
%     histEdge = 'none'; %'w';
%     counts = histcounts(actualSaccAngle, binEdges);
%     normCounts = (counts / max(counts)) * maxHistRadius;
%     
%     for b = 1:numBins
%         if normCounts(b) == 0, continue; end
%         
%         th1 = binEdges(b);
%         th2 = binEdges(b+1);
%         r   = normCounts(b);
%         
%         thArc = linspace(th1, th2, 20);
%         
%         % Vértices para as cunhas do histograma circular
%         xWedge = polarCenter(1) + [0, r * cos(thArc), 0];
%         yWedge = polarCenter(2) + [0, r * sin(thArc), 0];
%         
%         fill(axB, xWedge, yWedge, histFill, 'EdgeColor', histEdge, 'LineWidth', 0.5, 'FaceAlpha', 0.6); hold on;
%     end

    gridSize = 200;
    xGrid = linspace(min(xProbe)-2, max(xProbe)+2, gridSize);
    yGrid = linspace(min(yProbe)-2, max(yProbe)+2, gridSize);
    [X, Y] = meshgrid(xGrid, yGrid);
    
    colorPreFix  = repmat(mat.drP.blackGrey, [1 3]); alphaLevel = 0.5;
    colorCircles = repmat(mat.drP.black, [1 3]);

    % -- Desenha os círculos: ROI e tamanho do estímulo --
    theta = linspace(0, 2*pi, 500);
    x_circle = @(r) r * cos(theta);
    y_circle = @(r) r * sin(theta);

    plot(x_circle(stmRadius), y_circle(stmRadius),'LineWidth', 1, 'Color', colorCircles);
    hold on; plot(x_circle(ROI), y_circle(ROI), '--', 'LineWidth', 1, 'Color', colorCircles);
    
    % -- Pro kernel de densidade --
    bandwidth = 0.5;
    density = zeros(size(X));
    for i = 1:numel(xProbe)
        density = density + exp(-((X - xProbe(i)).^2 + (Y - yProbe(i)).^2) / (2 * bandwidth^2));
    end
    density = density / (numel(xProbe) * 2 * pi * bandwidth^2);
    
    hold on; 
    
    hDensity = imagesc(axB, xGrid, yGrid, density);
    set(axB, 'YDir', 'normal');
    colormap(axB, copper);
    clim(axB, [0, max(density(:))]);
    alphaData = density / max(density(:));
    set(hDensity, 'AlphaData', alphaData * 0.85);
    
    scatter(xPreProbe, yPreProbe, 5, colorPreFix, 'filled', 'MarkerFaceAlpha', alphaLevel);
    
    set(axB, 'TickDir', 'out', 'Box', 'off', 'FontSize', 8);
    xlabel(axB, 'Horizontal position (dva)');
    ylabel(axB, 'Vertical position (dva)');
    axis(axB, 'equal');

    panelTitle(axB, 'b')

    clearvars -except trl probes mat whichSubj allSubj trlIdx time colPSO colSacc colBlk colFix t getTile panelTitle panelTitle1 hMargin vMargin ...
                      colors colEdge actualSaccAngle nSubj maxHistRadius binEdges M subjIdx bwCircHist goodTrl saveFig fig

    %% Painel C: Histogramas polares para todos sujeitos
    axC = nexttile(t, getTile(21, 13), [23, 8]);
    axis(axC, 'off'); hold(axC, 'on');
    
    polarCenter = [0, 0];

    numCircles = 2;
    rStep = maxHistRadius / numCircles;
    thetaCircle = linspace(0, 2*pi, 300);

    xBar = maxHistRadius * 1.1;

    cAxisColor = [0.75 0.75 0.75];
    plot(axC, [xBar xBar], [0 maxHistRadius], 'Color', cAxisColor, 'LineWidth', .8);

    for i = 0:numCircles
        y = i * rStep;
        %xBar-0.03*maxHistRadius
        plot(axC, [0 xBar+0.03*maxHistRadius], [y y], 'Color', cAxisColor, 'LineStyle','--','LineWidth', .6);
        text(axC, xBar+0.05*maxHistRadius, y, sprintf('%.1f', i/numCircles), 'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left', 'Color', 'k', 'FontSize',7);
    end
    
    for r = rStep : rStep : maxHistRadius
        xCircle = polarCenter(1) + r * cos(thetaCircle);
        yCircle = polarCenter(2) + r * sin(thetaCircle);
        
        plot(axC, xCircle, yCircle, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
    end
    % Tentativa com kernel circular
%     thetaDeg = rad2deg(actualSaccAngle(:));
%     thetaGridDeg = linspace(-180, 180, 500);
%     
%     % Kernel circular
%     [fCirc, ~] = circ_ksdensity(thetaDeg, thetaGridDeg, 'msni');
% 
%     rho = (fCirc / max(fCirc)) * maxRadius;
%     thetaGrid = deg2rad(thetaGridDeg);


    for j = 1:nSubj
        xPreProbe = probes(j).pre.posFix(:,1) - probes(j).sacc.pos(:,1);
        yPreProbe = probes(j).pre.posFix(:,2) - probes(j).sacc.pos(:,2);
        actualSaccAngle = angle(complex(xPreProbe, yPreProbe));
        actualSaccAngle = mod(actualSaccAngle - binEdges(1), 2*pi) + binEdges(1);

        % Três voltas de dados para garantir continuidade da curva
        anglesExt = [actualSaccAngle - 2*pi; actualSaccAngle; actualSaccAngle + 2*pi];
        thetaGrid = linspace(-pi, pi, 501);

        [fExt, ~] = ksdensity(anglesExt, thetaGrid, 'Kernel', 'normal', 'Bandwidth', bwCircHist);

        rho = (fExt / M) * maxHistRadius;
    
        xOutline = polarCenter(1) + rho .* cos(thetaGrid);
        yOutline = polarCenter(2) + rho .* sin(thetaGrid);

        xFill = [polarCenter(1), xOutline, polarCenter(1)];
        yFill = [polarCenter(2), yOutline, polarCenter(2)];
        
        patch(axC, xFill, yFill, colors(j,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        
        plot(axC, xOutline, yOutline, 'Color', colors(j,:), 'LineWidth', 1.5);    
    end
    axis(axC, 'equal');
    panelTitle1(axC, 'c')

    clearvars -except trl probes mat whichSubj allSubj trlIdx time colPSO colSacc colBlk colFix t getTile panelTitle panelTitle1 hMargin vMargin ...
                      colors colEdge nSubj subjIdx M goodTrl saveFig fig
    
    %% Painel D: amplitude das sacadas para todos sujeitos
    axD = nexttile(t, getTile(44, 13+hMargin), [15, 8-hMargin]);
    axDBW = .4;
    
    % Encontra os extremos de amplitude das sacadas
    allSaccAmp = [trl.saccAmpDva];
    xMin = min(min(allSaccAmp) - 1,0); xMax = max(allSaccAmp) + 1;
    xGrid = linspace(xMin, xMax, 300);


    fCellD = cell(nSubj, 1);
    for j = 1:nSubj
        subjSaccAmp = [trl([trl.subjNum] == allSubj(j)).saccAmpDva];
        if ~isempty(subjSaccAmp) && numel(subjSaccAmp) > 1
            fCellD{j} = ksdensity(subjSaccAmp, xGrid, 'Kernel', 'normal', 'Bandwidth', axDBW);
        else
            fCellD{j} = zeros(size(xGrid));
        end
    end
    maxDensityD = max(cellfun(@max, fCellD));
    yOffsetStep = 0.05;
    auxScaleFactor = 1.5;
    scaleFactor = (auxScaleFactor * yOffsetStep) / maxDensityD;
    
    hold(axD, 'on');
    for j = nSubj:-1:1
        i = allSubj(j);
        subjSaccAmp = [trl([trl.subjNum] == i).saccAmpDva];
        
        % Obtém o kernel da densidade
        [f, ~] = ksdensity(subjSaccAmp, xGrid, 'Kernel', 'normal', 'Bandwidth', axDBW); 

        yBaseline = (j - 1) * yOffsetStep;
        fScaled   = yBaseline + (f * scaleFactor);
        
        % Polígono entre as curvas
        xPoly = [xGrid, fliplr(xGrid)];
        yPoly = [repmat(yBaseline, size(xGrid)), fliplr(fScaled)];
        
        fill(axD, xPoly, yPoly, colors(j, :), 'EdgeColor', colEdge, 'LineWidth', 1, 'FaceAlpha', 0.85);
    end

    yticks(axD, (0:nSubj-1) * yOffsetStep);
    yticklabels(axD, arrayfun(@(s) sprintf('S%d', s), allSubj, 'UniformOutput', false));

    set(axD, 'TickDir', 'out', 'Box', 'off', 'FontSize', 8);

    axD.TickLength = [0 0];
    axD.YAxis.Color = 'none';
    axD.YAxis.TickLabelColor = [0 0 0];

    xlim(axD, [0, 20]);
    ylim(axD, [0, (nSubj * yOffsetStep) + (0.8 * yOffsetStep)]);

    xlabel(axD, 'Saccade amplitude (dva)');

    panelTitle(axD, 'd')

    clearvars -except trl probes mat whichSubj allSubj trlIdx time colPSO colSacc colBlk colFix t getTile panelTitle panelTitle1 hMargin vMargin ...
                      colors colEdge nSubj subjIdx M goodTrl saveFig fig yOffsetStep auxScaleFactor

    %% Painel E: offsets de sacadas alinhados (todos trials)
    % Removi o -hMargin do E e do F para ficarem mais largos
    axE = nexttile(t, getTile(51+vMargin, 1+hMargin), [30-vMargin, 6]);
    hold(axE, 'on');
    % Extrai todas as sacadas do estímulo pré-sacádico do sujeito, em 
    % epochs de igual tamanho
    subjMask = [trl.subjNum] == whichSubj;
    trlSubj = trl(subjMask);
    subjSaccLims = arrayfun(@(s) s.saccLims, trlSubj, 'UniformOutput',false);
    subjEyeData  = arrayfun(@(s) s.eyeMovs.data.filt_lin, trlSubj, 'UniformOutput',false);
    subjVelData  = arrayfun(@(s) s.eyeMovs.vel, trlSubj, 'UniformOutput', false);
    saccMask = cellfun(@(s) ~isempty(s), subjSaccLims);
    subjSaccLims(~saccMask) = []; subjEyeData(~saccMask) = []; subjVelData(~saccMask)  = [];
    saccs = cellfun(@(s, t) sqrt(sum((s(:, (t(2)-100):(t(2)+50)) - s(:, t(2)-100)).^2, 1)) ...
                            - sqrt(sum((s(:, t(2)) - s(:, t(2)-100)).^2, 1)), ...
                            subjEyeData, subjSaccLims, 'UniformOutput', false);
    saccs = vertcat(saccs{:});

    time = -100:50;
    offsetIdx = 101;
    lineAlpha = 0.2;
    cmap = copper(10);
    nColors = size(cmap, 1);

    saccsNorm = saccs - saccs(:, offsetIdx);
    preSaccAmp = abs(min(saccsNorm(:, 1:offsetIdx), [], 2));
    preSaccAmp(preSaccAmp == 0) = 1;
    saccsNorm = saccsNorm ./ preSaccAmp;

    amplitude = cellfun(@(s,t) sqrt(sum((s(:,t(2)) - s(:,t(2)-100)).^2)), subjEyeData, subjSaccLims);
    amplitude = amplitude(:);
    ampMin = min(amplitude); ampMax = max(amplitude);
    
    if ampMax > ampMin, ampNorm = (amplitude - ampMin) ./ (ampMax - ampMin);
    else,               ampNorm = zeros(size(amplitude));
    end
    
    colorIdx = round(ampNorm * (nColors - 1)) + 1; rowColors = cmap(colorIdx, :);

    for j = 1:size(saccs, 1)
        plot(axE, time, saccsNorm(j,:), 'Color', [rowColors(j,:) lineAlpha], 'LineWidth', 0.8);
    end
    
    colormap(axE, cmap); clim(axE, [ampMin ampMax]);
    % ----
    
    xlabel(axE, 'Time rel. sacc. offset (ms)');
    ylabel(axE, 'Norm. displacement (a.u.)');
    set(axE,'TickDir', 'out', 'Box', 'off','FontSize', 7.5);
    panelTitle(axE, 'e')
    

    %% Painel F: sacadas do estímulo pré-sacádico alinhadas pelo offset do estímulo
    axF = nexttile(t, getTile(51+vMargin, 7+hMargin), [30-vMargin, 5]);
    fs = trl(1).eyeMovs.exp_setup.frequency;
    hold(axF, 'on');

    subjPhaseLims = arrayfun(@(s) round(s.phaseLimsTime*fs), trlSubj, 'UniformOutput',false);
    subjPhaseLims(~saccMask) = []; 

    time = -50:250;

    saccs = cellfun(@(s, t, r) sqrt(sum((s(:, (r(3,2)+time(1)):(r(3,2)+time(end))) - s(:, r(3,2)+time(1))).^2, 1)) ...
                            - sqrt(sum((s(:, t(2)) - s(:, t(2)+time(1))).^2, 1)), ...
                            subjEyeData, subjSaccLims, subjPhaseLims, 'UniformOutput', false);

    saccs = vertcat(saccs{:});

    saccTime = cellfun(@(x) x(2), subjSaccLims);
    p3Time   = cellfun(@(x) x(3,2), subjPhaseLims);
    
    timeDiff = saccTime - p3Time;
    [~, sortIdx] = sort(timeDiff, 'ascend');
    
    saccsSorted = saccs(sortIdx, :);
    saccTimeSorted = saccTime(sortIdx) - p3Time(sortIdx);

    rMin = min(saccsSorted, [], 2);
    rMax = max(saccsSorted, [], 2);
    rRange = rMax - rMin;
    rRange(rRange == 0) = 1;

    saccsNorm = (saccsSorted - rMin) ./ rRange;
    
    imagesc(axF, time, 1:size(saccsSorted, 1), saccsNorm);
    colormap(axF, copper);
    clim(axF, [0, 1]);

    set(axF,'TickDir', 'out', 'Box', 'off','FontSize', 7.5, 'YDir', 'normal');
    
    % Linha vertical no offset do estímulo
    xline(0, 'w--', 'LineWidth', 1.5);
    
    plot(axF, saccTimeSorted, 1:size(saccsSorted, 1), 'w-', 'LineWidth', 1.5);
    
    xlabel('Time rel. stim. offset (ms)');
    ylabel('Trials by sacc. latency');
    xlim([time(1) time(end)])
    panelTitle(axF, 'f')

    %% Painel G: distribuição das latências entre fim de estímulo e da fixação
    axG = nexttile(t, getTile(61+vMargin, 13+hMargin), [20-vMargin, 8-hMargin]);

    hold(axG, 'on');

    % Calcula as diferenças para todos os trials, independente dos sujeitos
    saccLims =  arrayfun(@(s) s.saccLims, trl, 'UniformOutput',false);
    saccMask = cellfun(@(s) ~isempty(s), saccLims);
    
    validTrl  = trl(saccMask);
    saccTime  = arrayfun(@(s) s.saccLims(2), validTrl);
    p3Time    = arrayfun(@(s) round(s.phaseLimsTime(3,2)*fs), validTrl);
    rawDiff   = saccTime - p3Time;

    [timeDiff, rejected] = rmoutliers(rawDiff);
    subjNums = [validTrl(~rejected).subjNum];
    
    xMin = min(timeDiff); xMax = max(timeDiff);
    axGBW = round(.02*(xMax - xMin));
    xGrid = linspace(xMin, xMax, 300);

    fCell = cell(nSubj, 1);
    for j = 1:nSubj
        i = allSubj(j);
        subjTimeDiff = timeDiff(subjNums == i);
        if ~isempty(subjTimeDiff) && numel(subjTimeDiff) > 1
            fCell{j} = ksdensity(subjTimeDiff, xGrid, 'Kernel', 'normal', 'Bandwidth', axGBW, 'BoundaryCorrection', 'reflection');
        else
            fCell{j} = zeros(size(xGrid));
        end
    end

    maxDensity = max(cellfun(@max, fCell));
    if maxDensity > 0
        scaleFactor = (auxScaleFactor * yOffsetStep) / maxDensity;
    else
        scaleFactor = 1;
    end

    for j = nSubj:-1:1
        yBaseline = (j - 1) * yOffsetStep;
        fScaled   = yBaseline + (fCell{j} * scaleFactor);
        
        xPoly = [xGrid, fliplr(xGrid)];
        yPoly = [repmat(yBaseline, size(xGrid)), fliplr(fScaled)];
        
        fill(axG, xPoly, yPoly, colors(j, :), 'EdgeColor', colEdge, 'LineWidth', 1, 'FaceAlpha', 0.85);
    end
    yticks(axG, (0:nSubj-1) * yOffsetStep);
    yticklabels(axG, arrayfun(@(s) sprintf('S%d', s), allSubj, 'UniformOutput', false));

    xlim(axG, [xMin, xMax]);
    ylim(axG, [0, (nSubj * yOffsetStep) + (0.8 * yOffsetStep)]);

    xlabel(axG, 'Time rel. stim. offset (ms)');
    set(axG,'TickDir', 'out', 'Box', 'off','FontSize', 8);

    axG.TickLength = [0 0];
    axG.YAxis.Color = 'none';
    axG.YAxis.TickLabelColor = [0 0 0];

    panelTitle(axG, 'g')

    %% Salvar
    if saveFig
        exportgraphics(fig, 'foragingFig2.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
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


function edges = getCardinalCenteredEdges(numBins)
    % Number of bins must be a multiple of 4
    assert(mod(numBins, 4) == 0, 'numBins must be a multiple of 4.');

    binWidthDeg = 360 / numBins;
    halfBinDeg  = binWidthDeg / 2;

    % Cardinal-centered bins spanning one full revolution
    edgesDeg = (-180 + halfBinDeg) : binWidthDeg : (180 + halfBinDeg);

    edges = deg2rad(edgesDeg);
end