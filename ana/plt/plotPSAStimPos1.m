function [rotProbePos, rotProbeFix, rotNSaccPos] = plotPSAStimPos1(preProbePos, preProbePosFix, probePos, probePosFix, nSaccProbePos, drP, plotMode)
    % plotPSAStimPos para vizualizar a geometria dos estímulos relevantes
    % para PSA
    % Inputs devem ser matrizes Nx2 em dva
    
    % 1. Todas posições são realinhadas de acordo com o novo (0,0), o centro
    %    do estímulo probe
    vPreProbePos    = preProbePos - probePos;        % Posição do pré-sacádico
    vNSaccPos    = nSaccProbePos - probePos;   % Posição do probe não-sacádico
    vPreProbeFix = preProbePosFix - probePos;       % Fixação do olho em pré-probe
    vProbeFix    = probePosFix - probePos;     % Fixação do olho em probe
    
    % 2. Representação complexa dos vetores relevantes
    zPreProbePos = complex(vPreProbePos(:,1), vPreProbePos(:,2));
    zNSaccPos = complex(vNSaccPos(:,1), vNSaccPos(:,2));
    zProbeFix = complex(vProbeFix(:,1), vProbeFix(:,2));
    
    % Rotação sem alterar a amplitude (distância em dva)
    % Dividimos apenas pela "direção" (vetor unitário) do probe sacádico
    uProbePos  = -exp(1i * angle(zPreProbePos)); 
    rotNSacc   = zNSaccPos ./ uProbePos;
    rotLanding = zProbeFix ./ uProbePos;
    rotPreProbe   = zPreProbePos ./ uProbePos; % Fica sempre no eixo x, mas mantém a distância original
    
    
    % 3. Figura em si
    if plotMode
        figure('Name', 'PSA Stim Pos', 'Color','w','Position', [100 200 1200 400]);
        tiledlayout(1,2);
        alphaLevel = 0.5;
        
        colorPreFix  = repmat(drP.blackGrey, [1 3]);
        colorPostFix = drP.darkGreen;
        colorProbe   = drP.blue;
        colorNSacc   = drP.orange; 
        
        %% Subplot 1: espaço inteiro em dva
        nexttile; hold on;
        
        % Linhas conectando probePos a probeFix (para ter noção do erro da
        % sacada à probe)
        x_lines = [vPreProbePos(:,1)'; vNSaccPos(:,1)'; NaN(1, size(vPreProbePos,1))];
        y_lines = [vPreProbePos(:,2)'; vNSaccPos(:,2)'; NaN(1, size(vPreProbePos,1))];
        plot(x_lines(:), y_lines(:), 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    
        % Posição dos estímulos
        h2 = scatter(vPreProbePos(:,1), vPreProbePos(:,2), 35, colorProbe, 'filled', 'MarkerFaceAlpha', alphaLevel, 'MarkerEdgeColor', 'flat', 'LineWidth', 1);
        h3 = scatter(vNSaccPos(:,1), vNSaccPos(:,2), 35, colorNSacc, 'filled', 'MarkerFaceAlpha', alphaLevel, 'MarkerEdgeColor', 'flat', 'LineWidth', 1);
        
        % Posição ocular
        h4 = scatter(vPreProbeFix(:,1), vPreProbeFix(:,2), 25, colorPreFix, 'filled', 'MarkerFaceAlpha', alphaLevel);
        h5 = scatter(vProbeFix(:,1), vProbeFix(:,2), 25, colorPostFix, 'filled', 'MarkerFaceAlpha', alphaLevel);
    
        % Origem
        plot(0, 0, 'w+', 'MarkerSize', 15, 'LineWidth', 4, 'HandleVisibility', 'off');
        h1 = plot(0, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 2);
        theLim = ceil(max(abs(single([vProbeFix(:); vPreProbeFix(:); vNSaccPos(:); vPreProbePos(:)]))))+.5;
        axis equal;
        xlim([-theLim theLim]); ylim([-theLim theLim]);
        drawnow;
        xticks(yticks())
        
        grid on; set(gca, 'TickDir', 'out', 'Box', 'off');
    
        xlabel('Horizontal (dva)'); ylabel('Vertical (dva)');
        title({'Posição de estímulos e fixações', 'em relação à pré-probe'});
        
        %% Subplot 2: posição relativa do probe não sacádico
        nexttile; hold on;
    
        % Linhas entre rotNSacc e rotLanding no espaço rotacionado
        x_lines3 = [real(rotNSacc)'; real(rotPreProbe)'; NaN(1, length(rotNSacc))];
        y_lines3 = [imag(rotNSacc)'; imag(rotPreProbe)'; NaN(1, length(rotNSacc))];
        plot(x_lines3(:), y_lines3(:), 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    
    
        plot(0, 0, 'w+', 'MarkerSize', 15, 'LineWidth', 4, 'HandleVisibility', 'off');
        plot(0, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 2);
        scatter(real(rotPreProbe), imag(rotPreProbe), 35, colorProbe, 'filled', 'MarkerFaceAlpha', alphaLevel, 'MarkerEdgeColor', 'flat', 'LineWidth', 1);
        scatter(real(rotNSacc), imag(rotNSacc), 35, colorNSacc, 'filled', 'MarkerFaceAlpha', alphaLevel, 'MarkerEdgeColor', 'flat', 'LineWidth', 1);
        scatter(real(rotLanding), imag(rotLanding), 25, colorPostFix, 'filled', 'MarkerFaceAlpha', alphaLevel);
        
        axis equal;
        xlim([-theLim theLim]); ylim([-theLim theLim]);
        drawnow;
        xticks(yticks())
        
        grid on; set(gca, 'TickDir', 'out', 'Box', 'off');
        xlabel('Horizontal transformado (dva)'); 
        ylabel('Horizontal transformado (dva)');
        title({'Posição de probes não-sacádicos', 'em relação à direção das sacadas'});
    
        lgd = legend([h1 h2 h3 h4 h5], {'probe pos', 'pré-probe pos', 'nSacc probe pos', 'pré-probe fix', 'probe fix'});
        lgd.Layout.Tile = 'south'; 
        lgd.Orientation = 'horizontal';
    end

    rotProbePos = [real(rotPreProbe), imag(rotPreProbe)];
    rotProbeFix = [real(rotLanding), imag(rotLanding)];
    rotNSaccPos = [real(rotNSacc), imag(rotNSacc)];
end