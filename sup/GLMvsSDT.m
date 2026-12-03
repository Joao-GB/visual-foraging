function GLMvsSDT
    cd 'C:\Users\joaog\OneDrive\Área de Trabalho\USP\Mestrado\Projeto\scripts\foraging\vis-aux'
    load('s00_all.mat')
    
    D1 = [[st.probeCat]; [st.preProbeCat]]'-.5; y = [st.probeResp]';

    %% Opção 1:
    [b, d, s] = glmfit(D1, y, 'binomial', 'link', 'probit'); %#ok<*ASGLU> 


    %% Opção 2: tabela com colunas nomeadas
    T = table(D1(:,1), D1(:,2), y, 'VariableNames', {'probeCat', 'preProbeCat', 'probeResp'});
    mdl_int = fitglm(T, 'probeResp ~ probeCat * preProbeCat', 'Distribution', 'binomial', 'Link', 'probit');
    coeff = mdl_int.Coefficients.Estimate;
    ci = coefCI(mdl_int); % Se intervalos de confiança incluírem 0, não são signifcativamente diferentes
    [~, I, d, c] = contTable([st.probeCat], [st.probeResp], 1);

    disp('OBS: GLM (1) e (2) podem ser diferentes pois (2) inclui interação')
    fprintf('GLM (1): d''= %.2f, c= - (%.2f)\n',b(2), b(1))
    fprintf('GLM (2): d''= %.2f, c= - (%.2f)\n',coeff(2), coeff(1))
    fprintf('    SDT: d''= %.2f, c= %.2f\n',d, c)
end