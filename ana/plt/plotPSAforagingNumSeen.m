function plotPSAforagingNumSeen(trl, drP, correctFor)
    if nargin < 3
        correctFor = [];
    end

    uniqueSeen1 = 2:6; % Valores inteiros esperados de 2 a 6
    uniqueSeen = uniqueSeen1 + 1;
    calcDPrime = @(hit, total) norminv(min(max(hit./total, 0.001), 0.999)) * sqrt(2);

    % Se 'correctFor' for fornecido e não-vazio, divide em 2 linhas (Correto vs Incorreto)
    if ~isempty(correctFor)
        correctFor = logical(correctFor);
        trlCorr = trl(correctFor);
        trlInc  = trl(~correctFor);
        
        % Cálculo para trials corretos (Linha Superior)
        [accCorr, sensCorr, cntCorr] = computeNumSeenStats(trlCorr, uniqueSeen, calcDPrime);
        
        % Cálculo para trials incorretos (Linha Inferior)
        [accInc, sensInc, cntInc]   = computeNumSeenStats(trlInc, uniqueSeen, calcDPrime);
        
        plotDataAcc  = {accCorr, accInc};
        plotDataSens = {sensCorr, sensInc};
        countMatrix  = {cntCorr, cntInc};
    else
        % Comportamento padrão (1 linha)
        [plotDataAcc, plotDataSens, countMatrix] = computeNumSeenStats(trl, uniqueSeen, calcDPrime);
    end

    titleBase = 'Efeito pré-sacádico por quantidade de estímulos vistos';

    % 1. Renderiza figura de Acurácia
    renderPSAforagingNumSeen(plotDataAcc, countMatrix, uniqueSeen1, 'Acertos (%)', ...
        'PSA num seen effect - Accuracy', [titleBase, ' (Acurácia)'], drP, false);

    % 2. Renderiza figura de Sensibilidade
    renderPSAforagingNumSeen(plotDataSens, countMatrix, uniqueSeen1, 'Sensibilidade (d'')', ...
        'PSA num seen effect - Sensitivity', [titleBase, ' (Sensibilidade)'], drP, true);
end

% Função auxiliar local para evitar duplicação de código nos cálculos estatísticos
function [barAcc, barSens, cntMat] = computeNumSeenStats(trlData, uniqueSeen, calcDPrime)
    barAcc  = zeros(length(uniqueSeen), 2);
    barSens = zeros(length(uniqueSeen), 2);
    cntMat  = zeros(length(uniqueSeen), 2);

    if isempty(trlData)
        return;
    end

    numSeen = [trlData.probeForHistIdx];

    for i = 1:length(uniqueSeen)
        currentVal = uniqueSeen(i);
        mask = (numSeen == currentVal);

        if any(mask)
            subTrl = trlData(mask);
            [~, subCounts] = getPSAeffect(subTrl);

            cntMat(i, :) = [subCounts(2,2), subCounts(2,3)];

            pct_s = (subCounts(1,2) / subCounts(2,2)) * 100;
            pct_n = (subCounts(1,3) / subCounts(2,3)) * 100;
            barAcc(i, :) = [pct_s, pct_n];

            d_s = calcDPrime(subCounts(1,2), subCounts(2,2));
            d_n = calcDPrime(subCounts(1,3), subCounts(2,3));
            barSens(i, :) = [d_s, d_n];
        end
    end
end