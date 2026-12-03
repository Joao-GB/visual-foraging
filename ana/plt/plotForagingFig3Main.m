function [pPSA, TPSA, permTPSA, pPSA1, TPSA1, permTPSA1] = plotForagingFig3Main(trl, goodTrl, probes, mat, allSubj, nPerm, saveFig)
    %% Preâmbulo
    if nargin < 6, nPerm   = 1000;  end
    if nargin < 7, saveFig = false; end
    params = foragingParams;
    width_cm = 9; height_cm = 12;
    
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2.5 2.5, width_cm, height_cm], 'PaperUnits', 'centimeters', 'PaperSize', [width_cm, height_cm]);
    set(fig, 'GraphicsSmoothing', 'on'); t = tiledlayout(75, 20, 'TileSpacing', 'compact', 'Padding', 'compact');
    getTile = @(r, c) (r - 1) * 20 + c;

    % Como na fig. 2 com 14 de largura estava usando -1*(diff(ax.XLim)...), agora preciso
    % usar -8/14 para manter a distância
    panelTitle = @(ax, txt) text(ax, ax.XLim(1) - (width_cm/14) * (diff(ax.XLim) / getcm(ax, 'Width')), ...
    ax.YLim(2) + 0.2 * (diff(ax.YLim) / getcm(ax, 'Height')), ...
    txt, 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    panelTitle1 = @(ax, txt) text(ax, ax.XLim(1) - 1.2*(width_cm/14) * (diff(ax.XLim) / getcm(ax, 'Width')), ...
    ax.YLim(2) + 0.2 * (diff(ax.YLim) / getcm(ax, 'Height')), ...
    txt, 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

    hMargin = 1; vMargin = 2;

    trl = trl(goodTrl);
    dvaLim = 2.5;
    markerSize = 25;
    lineWidth = .8;

    %% Painel A: efeito principal
    axA = nexttile(t, getTile(1+vMargin, 1+hMargin), [24-vMargin, 11-hMargin]);
    [pPSA, TPSA, permTPSA, dPerCond, ~] = permAnalysisPSA(trl, allSubj, nPerm);
    plotPSADiag(dPerCond, mat, axA, markerSize);
    panelTitle(axA, 'a');
    
    %% Painel B: estatística do efeito principal
    axB = nexttile(t, getTile(1+vMargin, 12+hMargin), [24-vMargin, 8-hMargin]);
    plotPSAPermTest(TPSA, permTPSA, pPSA, params, axB,  [], [], [], lineWidth)
    panelTitle(axB, 'b');

    %% Painel C: controle do efeito principal
    axC = nexttile(t, getTile(26+vMargin, 1+hMargin), [24-vMargin, 11-hMargin]);
    distSacc  = [trl.preProbeProbeDistDva]; distNSacc = [trl.preProbeNSaccProbeDistDva];
    distMask = abs(distSacc - distNSacc) <= dvaLim;
    [pPSA1, TPSA1, permTPSA1, dPerCond1, permDPerCond1] = permAnalysisPSA(trl(distMask), allSubj, nPerm);
    plotPSADiag(dPerCond1, mat, axC, markerSize);
    panelTitle(axC, 'c');

    %% Painel D: estatística do controle do efeito principal
    axD = nexttile(t, getTile(26+vMargin, 12+hMargin), [24-vMargin, 8-hMargin]);
    plotPSAPermTest(TPSA1, permTPSA1, pPSA1, params, axD, [], [], [], lineWidth)
    panelTitle(axD, 'd');

    %% Painel E: trials selecionados para o controle
    axE = nexttile(t, getTile(51+vMargin, 3+hMargin), [24-vMargin, 15-hMargin]);
    scatterHistDiag(distSacc, distNSacc, 'mat', mat, 'ax', axE, 'binsOrKernel', 15, ...
        'histScale', .4, 'histLineWidthScale', lineWidth, 'histTickLabelRotation', 45, 'histTicksSpacing', 4, 'histShadeAlpha', .8, ...
        'tickDist', 2.5, 'xlabel', 'Sacc. probe dist.', 'ylabel', 'Non-sacc. probe dist.', 'fontSize1', 8, 'fontSize2', 5.5, ...
        'showProjectionShade', dvaLim*[-1 1], 'showProjectionLines', dvaLim*[-1 1]);
    panelTitle1(axE, 'e');

    
    % Tentativa anterior de fazer um inset
%     drawnow; 
%     insetPosNorm = [0.52, 0.52, 0.42, 0.42]; 
%     
%     axC_pos = axC.Position;
%     insetRect = [axC_pos(1) + insetPosNorm(1)*axC_pos(3), ...
%                  axC_pos(2) + insetPosNorm(2)*axC_pos(4), ...
%                  insetPosNorm(3)*axC_pos(3), ...
%                  insetPosNorm(4)*axC_pos(4)];
%     
%     axInset = axes('Position', insetRect);
%     
%     % Style and Plot Inset Data
%     hold(axInset, 'on');
%     scatterHistDiag(distSacc, distNSacc, 'mat', mat, 'ax', axInset, 'xlabel', 'Sacc. probe dist.', ...
%         'ylabel', 'Non-sacc. probe dist.', 'fontSize1', 6, 'fontSize2', 5, 'showProjectionShade', dvaLim*[-1 1]);
%     set(axInset, 'FontSize', 5, 'TickDir', 'out', 'Box', 'on', 'Color', [0.98 0.98 0.98]);
    


    %% Salvar
    if saveFig
        exportgraphics(fig, 'foragingFig3.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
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