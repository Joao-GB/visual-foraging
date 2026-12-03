trl = allTrlProps(allGoodTrl);

distSacc  = [trl.preProbeProbeDistDva]'; 
distNSacc = [trl.preProbeNSaccProbeDistDva]';

% Respostas
Y1 = [trl.probeResp]';
Y2 = [trl.nSaccProbeResp]';
Y  = [Y1; Y2];

% 
X1 = [trl.probeCat]'      - .5;
X2 = [trl.nSaccProbeCat]' - .5;
X  = [X1; X2];

C  = [zeros(numel(X1), 1); ones(numel(X2), 1)] - .5;
S  = categorical([trl.subjNum]'); S = repmat(S, [2,1]);

TrlID = repmat((1:numel(X1))', [2, 1]); ID = (categorical(TrlID));

D = abs(distSacc - distNSacc); D = D - mean(D); D = repmat(D, [2,1]);

T = table(Y, X, C, D, ID, S, 'VariableNames', {'Report', 'Cat', 'Cond', 'Dist', 'TrlId', 'Subj'});


%% 0: Apenas efeito da categoria d' e c de grande média
f0 = 'Report ~ Cat + (1 + Cat + Cond | Subj)';
glme0 = fitglme(T, f0, 'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace');

%% 1: se c  difere entre condições (sacc e não sacc)
f1 = 'Report ~ Cat + Cond + (1 + Cat + Cond | Subj)';
glme1 = fitglme(T, f1, 'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace');

%% 2: se d' difere entre condições (sacc e não sacc)
f2 = 'Report ~ Cat * Cond + (1 + Cat + Cond | Subj)';
glme2 = fitglme(T, f2, 'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace');

%% --> 3: bootstrap paramétrico e alternativas (Variação compartilhada a nível de trial?)
% Como são poucos participantes, a estrutura da covariância das random
% slopes não será corretamente estimada
% Se adicionar o efeito aleatório não melhorar o modelo, podemos não incluir 
% TrlID como fator na análise, masas isso isso não permite inferir que as duas 
% respostas são estatisticamente independentes: pois os efeitos fixos de
% participante etc. explicam a resposta suficientemente.
%
% Rodar GLM com e sem TrlID (como descrito abaixo). Prova que não é a
% varição compartilhada a nível within-trial que explica os resultados
% principais, apesar de não provar independência entre respostas de mesmo
% trial
%% Talvez f0 = 'Report ~ Cat*Cond*Subj + Dist' já que espero sensibilidade dependente por sujeito

f0 = 'Report ~ Cat*Cond + Dist + Subj';
f1 = 'Report ~ Cat*Cond + Dist + Subj + (1|Subj:TrlId)';
opts = {'Distribution','Binomial', 'Link','probit', 'FitMethod','Laplace'};

m0 = fitglme(T, f0, opts{:});
m1 = fitglme(T, f1, opts{:});

% LRT
LRobs = 2*(m1.LogLikelihood - m0.LogLikelihood);

% Bootstrap paramétrico sob H0
rng(1);
nBoot = 500;
LRboot = nan(nBoot,1);

for b = 1:nBoot
    Tsim = T;
    Tsim.Report = random(m0);  % Simulates new responses under the null

    try
        m0b = fitglme(Tsim, f0, opts{:});
        m1b = fitglme(Tsim, f1, opts{:});

        LRboot(b) = 2*(m1b.LogLikelihood - m0b.LogLikelihood);
    catch
        % Failed fits remain NaN
    end
end

LRboot = LRboot(isfinite(LRboot));

pBoot = (1 + sum(LRboot >= LRobs)) / (numel(LRboot) + 1);

fprintf('Observed LR = %.3f\n', LRobs);
fprintf('Bootstrap p = %.4f\n', pBoot);
fprintf('Successful bootstrap fits = %d/%d\n', numel(LRboot), nBoot);














%% Para um único sujeito
sIdx = [trl.subjNum] == allSubj(1);
subTrl = trl(sIdx);

Y1 = [subTrl.probeResp]';
Y2 = [subTrl.nSaccProbeResp]';
Y  = [Y1; Y2];

X1 = [subTrl.probeCat]'      - 0.5;
X2 = [subTrl.nSaccProbeCat]' - 0.5;
X  = [X1; X2];

C  = [zeros(numel(X1), 1); ones(numel(X2), 1)] - 0.5;

L  = -[subTrl.saccInterval]'; L = repmat(L, [2,1]);


TrlID = repmat((1:numel(X1))', [2, 1]); ID = (categorical(TrlID));

D_c = abs(distSacc(sIdx) - distNSacc(sIdx)); D_c = D_c - mean(D_c); D = repmat(D_c, [2,1]);
D1 = [distSacc(sIdx) ; distNSacc(sIdx)];

T_sub = table(Y, X, C, ID, D, D1, L, 'VariableNames', {'Report', 'Cat', 'Cond', 'TrlID', 'Dist', 'Dist1', 'Lat'});

T_pos = T_sub(L > 0, :);
T_pos.Lat_c = T_pos.Lat - mean(T_pos.Lat);
%% Ajusta Nested fixed-effects probit GLMs até condição apenas
% Lembre: 
% b(1) dá o critério médio (negativo)
% b(2) dá o efeito médio da categoria na resposta 
%      (que em princípio seria o mais importante eu separasse por condição
%      desde o início)
% b(3) modifica o critério por conta da condição (sacc e n-sacc)
% b(4) modifica a sensitividade por conta da condição
%      (é o termo de interação)
glm0 = fitglm(T_sub, 'Report ~ Cat',        'Distribution', 'Binomial', 'Link', 'probit');
glm1 = fitglm(T_sub, 'Report ~ Cat + Cond', 'Distribution', 'Binomial', 'Link', 'probit');
glm2 = fitglm(T_sub, 'Report ~ Cat * Cond * Dist', 'Distribution', 'Binomial', 'Link', 'probit');
glm3 = fitglm(T_sub, 'Report ~ Cat * Cond * Lat', 'Distribution', 'Binomial', 'Link', 'probit');
glm4 = fitglm(T_pos, 'Report ~ Cat * Cond * Lat_c', 'Distribution', 'Binomial', 'Link', 'probit');
disp(glm2.Coefficients)

b = glm2.Coefficients.Estimate;

d_sacc  = b(2) - 0.5 * b(4);   % Cond = -0.5
d_nSacc = b(2) + 0.5 * b(4);   % Cond = +0.5

c_sacc  = -b(1) + 0.5 * b(3);  % Cond = -0.5
c_nSacc = -b(1) - 0.5 * b(3);  % Cond = +0.5

fprintf('Sacc:  d'' = %.3f, c = %.3f\n', d_sacc,  c_sacc);
fprintf('nSacc: d'' = %.3f, c = %.3f\n', d_nSacc, c_nSacc);

%% Efeito da distância
glm3 = fitglm(T_sub, 'Report ~ Cat * Cond * Dist1', 'Distribution', 'Binomial', 'Link', 'probit');

%% Evitando pseudorreplicação:
%% O LRT não é suficiente, pois H0 definida na fronteira do espaço de parâmetros
% Em caso afirmativo, manter (1 | TrlID) em algo como
% f3 = 'Report ~ Cat * Cond + (1 + Cat + Cond | Subj) + (1 | TrlID)';
%% (1) Efeito do TrlID
%         (requer glme para não ter dummy variable com um nível por
% trial)
% Mas pode comparar que o resultado do glm2_ref é IDÊNTICO ao glm2 apesar
% de um usar fitglme e outro fitglm
    % Para comparar múltiplos sujeitos, usar
    % Report ~ Cat * Cond + (1 + Cat + Cond | Subj) vs.
    % Report ~ Cat * Cond + (1 + Cat + Cond | Subj) + (1 | TrlID)
    %     (ou seja manter como efeitos separados o TrlID e o Subj
glm2_ref = fitglme(T_sub, 'Report ~ Cat * Cond', ...
    'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace');

glme_trl = fitglme(T_sub, 'Report ~ Cat * Cond + (1 | TrlID)', ...
    'Distribution', 'Binomial', 'Link', 'probit', 'FitMethod', 'Laplace', 'CheckHessian', true);

compareSafe(glm2_ref, glme_trl)


%% (2) Correlação entre respostas
T_sub_big = table(Y1, Y2, X1, X2, D_c, 'VariableNames', {'Y1', 'Y2', 'X1', 'X2', 'D_c',});
glm_sacc  = fitglm(T_sub_big, 'Y1 ~ X1 * D_c', 'Distribution', 'Binomial', 'Link', 'probit');
glm_nSacc = fitglm(T_sub_big, 'Y2 ~ X2 * D_c', 'Distribution', 'Binomial', 'Link', 'probit');

r1 = glm_sacc.Residuals.Pearson;
r2 = glm_nSacc.Residuals.Pearson;

[rho, p_rho] = corr(r1, r2, 'rows', 'complete');
fprintf('Within-trial residual correlation: r = %.4f, p = %.4g\n', rho, p_rho);


