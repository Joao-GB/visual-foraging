function [pPSA, TPSA, permTPSA] = permAnalysisPSA(allTrlProps, allSubj, nPerm, mat, params, doPlot)
    if nargin < 6, doPlot = 0; end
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
    TPSA = sum(sum(dPerCond, 1).^2);

    colDots = repmat(mat.drP.grey,  [1 3]);
    colMain = repmat(mat.drP.black, [1 3]);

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
        permTPSA(b) = sum(sum(permDPerCond, 1).^2);
    end

    if doPlot
        figure('Name', 'PSA permutation test', 'Color', 'w', 'Position', [100 100 1400 600]);
        subplot(1,2,1);
        scatter(dPerCond(:,1),dPerCond(:,2), 50, colDots, 'filled'); hold on;
        aSum = std(dPerCond(:,1)+dPerCond(:,2)); aMinus = std(dPerCond(:,1)-dPerCond(:,2));
        cx = mean(dPerCond(:,1)); cy = mean(dPerCond(:,2));

        theta = linspace(0, 2*pi, 300); x0 = aSum * cos(theta); y0 = aMinus * sin(theta);
        R = [cos(pi/4), -sin(pi/4); sin(pi/4),  cos(pi/4)]; ellipse = -R * [x0; y0];
        x = ellipse(1,:) + cx; y = ellipse(2,:) + cy;

        plot(x, y, 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5);
        scatter(cx, cy, 50, colMain, 'filled');
        L = ceil(max(dPerCond(:))); axis equal; ylim([0 L]); xlim([0 L]); plot([0,L], [0,L], 'Color', colMain);
        xlabel('d'' sacádico'); ylabel('d'' não-sacádico'); set(gca,'TickDir', 'out', 'Box', 'off','FontSize', 12);
    end
    pPSA = plotPSAPermTest(TPSA, permTPSA, params, doPlot);
end