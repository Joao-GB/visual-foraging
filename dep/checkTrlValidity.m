function [validMatrix, p3StimMap, saiuMap] = checkTrialValidity(logFilePath, numBlocks, numTrials)
% Rejeita APENAS se houve 'Saiu do currIdx X' com X ~= P3.
% Trials com inércia ('Permaneceu no alvo') são mantidos pois a fila está íntegra
% Entradas:
%   logFilePath - Caminho para o arquivo .txt de log.
%   numBlocks   - Número total de blocos (ex: 13).
%   numTrials   - Número total de trials por bloco (ex: 20).
%
% Saídas:
%   validMatrix - Matriz (numBlocks x numTrials) contendo 1 (válido) ou 0 (rejeitar).
%   p3StimMap   - Matriz com o último estímulo de P3 registrado na versão final de cada (b, i).
%   saiuMap     - Cell array com os índices de 'Saiu do currIdx' da versão final de cada (b, i).

    if ~exist(logFilePath, 'file')
        error('Arquivo de log não encontrado: %s', logFilePath);
    end

    % 1. Lê todo o arquivo para a memória de uma só vez
    lines = readlines(logFilePath);

    % Dicionários/Matrizes para armazenar APENAS a última ocorrência de cada (b, i)
    p3StimMap = nan(numBlocks, numTrials);
    saiuMap   = cell(numBlocks, numTrials);

    currB = [];
    currI = [];

    % 2. Varredura linear em passagem única (O(N_linhas))
    for k = 1:length(lines)
        lineStr = strtrim(char(lines(k)));
        if isempty(lineStr), continue; end

        % Captura atualização de Bloco
        if contains(lineStr, 'Idx Bloco:')
            val = sscanf(lineStr, 'Idx Bloco: %d');
            if ~isempty(val), currB = val(1); end
        end

        % Captura início/reinicio de um Trial
        if contains(lineStr, '# Trial:')
            val = sscanf(lineStr, '# Trial: %d');
            if ~isempty(val)
                currI = val(1);
                
                % Ao encontrar um cabeçalho '# Trial:', reseta o histórico desse (b, i)
                % para garantir que repetições anteriores sejam descartadas
                if ~isempty(currB) && currB >= 1 && currB <= numBlocks && ...
                   currI >= 1 && currI <= numTrials
                    p3StimMap(currB, currI) = NaN;
                    saiuMap{currB, currI}   = [];
                end
            end
        end

        % Acumula dados se estiver dentro de um bloco e trial válidos
        if ~isempty(currB) && currB >= 1 && currB <= numBlocks && ...
           ~isempty(currI) && currI >= 1 && currI <= numTrials

            % Captura o alvo do final de P3
            if contains(lineStr, 'currStim último fixado (agora em P3) =')
                val = sscanf(lineStr, 'currStim último fixado (agora em P3) = %d');
                if ~isempty(val)
                    p3StimMap(currB, currI) = val(1);
                end
            end

            % Captura descartes "Saiu do currIdx X"
            if contains(lineStr, 'Saiu do currIdx')
                val = sscanf(lineStr, 'Saiu do currIdx %d');
                if ~isempty(val)
                    saiuMap{currB, currI}(end+1) = val(1); 
                end
            end
        end
    end

    % 3. Avalia a regra de integridade para cada (b, i)
    validMatrix = ones(numBlocks, numTrials);

    for b = 1:numBlocks
        for i = 1:numTrials
            p3 = p3StimMap(b, i);
            saiuList = saiuMap{b, i};

            % Se houve evento 'Saiu do currIdx' e o valor difere de P3, o trial foi corrompido
            if ~isnan(p3) && ~isempty(saiuList)
                if any(saiuList ~= p3)
                    validMatrix(b, i) = 0;
                end
            end
        end
    end
end