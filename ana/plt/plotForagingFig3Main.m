function plotForagingFig3Main(trl, goodTrl, probes, mat, allSubj, saveFig)

    if nargin < 6, saveFig = false; end
    width_cm = 14; height_cm = 16;
    
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2.5 2.5, width_cm, height_cm], 'PaperUnits', 'centimeters', 'PaperSize', [width_cm, height_cm]);
    set(fig, 'GraphicsSmoothing', 'on');

    t = tiledlayout(80, 20, 'TileSpacing', 'compact', 'Padding', 'compact');

    %% Painel A: efeito principal
    
    %% Painel B: estatística do efeito principal
    %% Painel C: controle do efeito principal
    %% Painel D: estatística do controle do efeito principal
    %% Painel E: trials selecionados para o controle



    %% Salvar
    if saveFig
        exportgraphics(fig, 'foragingFig3.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
    end
end