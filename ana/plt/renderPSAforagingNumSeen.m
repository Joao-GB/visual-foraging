function renderPSAforagingNumSeen(barMatrix, ~, uniqueSeen, ylabelStr, figName, plotTitle, drP, isSens)
    if iscell(barMatrix)
        % Layout de 2 linhas (Forrageamento Correto vs Incorreto)
        nRows = length(barMatrix);
        figure('Name', figName, 'Color', 'w', 'Position', [100 100 800 700]);
        
        subTitles = {'Forrageamento Correto', 'Forrageamento Incorreto'};
        
        % Alinha a escala do eixo Y entre as duas subfiguras se for d'
        if isSens
            globalMax = max(cellfun(@(x) max(x(:)), barMatrix));
        end

        for k = 1:nRows
            subplot(nRows, 1, k);
            cBarMatrix = barMatrix{k};

            if isSens
                b = bar(cBarMatrix, 0.3, 'grouped', 'EdgeColor', [0 0 0], 'LineWidth', 1.5);
            else
                b = bar(cBarMatrix, 'grouped', 'EdgeColor', [0 0 0]);
            end

            b(1).FaceColor = drP.darkBlue;   % Sacádico
            b(2).FaceColor = drP.paleBrown;  % Não-sacádico

            set(gca, 'TickDir', 'out', 'Box', 'off');
            grid on;

            set(gca, 'XTick', 1:length(uniqueSeen));
            xticklabels(string(uniqueSeen));

            xlabel('Número de estímulos vistos');
            ylabel(ylabelStr);
            title([plotTitle, ' - ', subTitles{k}], 'FontSize', 11, 'FontWeight', 'bold');
            legend({'Sacádico', 'Não-sacádico'}, 'Location', 'northeast', 'Box', 'off');

            if isSens
                if globalMax > 0
                    ylim([0 globalMax * 1.2]);
                else
                    ylim([0 1]);
                end
            else
                ylim([0 100]);
            end
        end
    else
        % Layout padrão de 1 linha (comportamento original)
        figure('Name', figName, 'Color', 'w', 'Position', [100 200 800 500]);

        if isSens
            b = bar(barMatrix, 0.3, 'grouped', 'EdgeColor', [0 0 0], 'LineWidth', 1.5);
        else
            b = bar(barMatrix, 'grouped', 'EdgeColor', [0 0 0]);
        end

        b(1).FaceColor = drP.darkBlue;   % Sacádico
        b(2).FaceColor = drP.paleBrown;  % Não-sacádico

        set(gca, 'TickDir', 'out', 'Box', 'off');
        grid on;

        set(gca, 'XTick', 1:length(uniqueSeen));
        xticklabels(string(uniqueSeen));

        xlabel('Número de estímulos vistos');
        ylabel(ylabelStr);
        title(plotTitle, 'FontSize', 12, 'FontWeight', 'bold');
        legend({'Sacádico', 'Não-sacádico'}, 'Location', 'northeast', 'Box', 'off');

        if isSens
            localMax = max(barMatrix(:));
            if localMax > 0
                ylim([0 localMax * 1.2]);
            else
                ylim([0 1]);
            end
        else
            ylim([0 100]);
        end
    end
end