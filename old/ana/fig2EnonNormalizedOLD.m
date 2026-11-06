axE = nexttile(t, getTile(51+vMargin, 1+hMargin), [30-vMargin, 6]);
    hold(axE, 'on');
    % Extrai todas as sacadas do estímulo pré-sacádico do sujeito, em 
    % epochs de igual tamanho
    subjMask = [trl.subjNum] == whichSubj;
    trlSubj = trl(subjMask);
    subjSaccLims = arrayfun(@(s) s.saccLims, trlSubj, 'UniformOutput',false);
    subjEyeData  = arrayfun(@(s) s.eyeMovs.data.filt_lin, trlSubj, 'UniformOutput',false);
    saccMask = cellfun(@(s) ~isempty(s), subjSaccLims);
    subjSaccLims(~saccMask) = []; subjEyeData(~saccMask) = [];
    saccs = cellfun(@(s, t) sqrt(sum((s(:, (t(2)-100):(t(2)+50)) - s(:, t(2)-100)).^2, 1)) ...
                            - sqrt(sum((s(:, t(2)) - s(:, t(2)-100)).^2, 1)), ...
                            subjEyeData, subjSaccLims, 'UniformOutput', false);
    saccs = vertcat(saccs{:});

    % --- Versão em que cor muda com posição (bizarra) ---
    %     cmap = copper(256);
    %     colormap(axE, cmap);
    % 
    %     dispMin = min(saccs(:));
    %     dispMax = max(saccs(:));
    %     clim(axE, [dispMin, dispMax]);
    %     colormap(axE, copper(256));
    % 
    %     time = -100:50;
    % 
    %     for j = 1:size(saccs, 1)
    %         y = saccs(j, :);
    %         surface(axE, [time; time], [y; y], zeros(2, numel(time)), [y; y], ...
    %                 'FaceColor', 'none', ...
    %                 'EdgeColor', 'interp', ...
    %                 'LineWidth', 0.8);
    %     end
    % ---

    % --- Versão em que cada curva tem cor conforme amplitude ---
    time = -100:50;
    lineAlpha = 0.5;
    cmap = flipud(copper(256));
    nColors = size(cmap, 1);

    amplitude = cellfun(@(s,t) sqrt(sum((s(:,t(2)) - s(:,t(2)-100)).^2)), subjEyeData, subjSaccLims);
    amplitude = amplitude(:);
    ampMin = min(amplitude); ampMax = max(amplitude);
    
    if ampMax > ampMin, ampNorm = (amplitude - ampMin) ./ (ampMax - ampMin);
    else,               ampNorm = zeros(size(amplitude));
    end
    
    colorIdx = round(ampNorm * (nColors - 1)) + 1; rowColors = cmap(colorIdx, :);

    for j = 1:size(saccs, 1)
        plot(axE, time, saccs(j,:), 'Color', [rowColors(j,:) lineAlpha], 'LineWidth', 0.8);
    end
    
    colormap(axE, cmap); clim(axE, [ampMin ampMax]);
    % ----
    
    xlabel(axE, 'Time rel. sacc. offset (ms)');
    ylabel(axE, 'Displacement (dva)');
    set(axE,'TickDir', 'out', 'Box', 'off','FontSize', 7.5);
    panelTitle(axE, 'e')