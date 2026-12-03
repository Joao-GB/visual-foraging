function [pPSA, TPSA, permTPSA, dPerCond, permDPerCond] = permAnalysisPSA(allTrlProps, allSubj, nPerm)
    % ----
    %    d-primes reais por sujeito -> 
    % -> diferenças de d-primes por sujeito ->
    % -> média da diferença
    % ----

    nSubj = numel(allSubj);
    dPerCond = zeros(nSubj, 2);

    %% Obtém a estatística para os dados
    for i = 1:nSubj
        subj = allSubj(i);
        subjTrlProps = allTrlProps([allTrlProps.subjNum] == subj);
        [main, ~] = getPSAeffect(subjTrlProps, 0);
        dPerCond(i,:) = [main.sacc.d, main.nSacc.d];
    end
%     TPSA = sum(sum(dPerCond, 1).^2);
    % Calcula a estatística t^2 pareada em vez do que o Edignton sugere
    %  (imune a variações na soma dos d')
    diffD = dPerCond(:,1) - dPerCond(:,2);
    TPSA  = (mean(diffD) / (std(diffD) / sqrt(nSubj)))^2;

    %% Realiza permutações e obtém a estatística para cada uma delas
    permTPSA = zeros(1,nPerm);
    for b = 1:nPerm
        permDPerCond = zeros(nSubj, 2);
        permAllTrlProps = foragingPSApermute(allTrlProps);
        for i = 1:nSubj
            subj = allSubj(i);
            subjTrlProps = permAllTrlProps([permAllTrlProps.subjNum] == subj);
            [main, ~] = getPSAeffect(subjTrlProps, 0);
            permDPerCond(i,:) = [main.sacc.d, main.nSacc.d];
        end
%         permTPSA(b) = sum(sum(permDPerCond, 1).^2);
        permDiffD   = permDPerCond(:,1) - permDPerCond(:,2);
        permTPSA(b) = (mean(permDiffD) / (std(permDiffD) / sqrt(nSubj)))^2;
    end
    pPSA = (1 + sum(abs(permTPSA) >= abs(TPSA))) / (numel(permTPSA) + 1);
end