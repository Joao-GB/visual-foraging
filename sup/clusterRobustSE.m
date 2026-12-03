function clusterRobustSE(glm, T) 

% Given fitted glm2 on stacked data T_sub (with cluster vector TrlID):
Xmat = [ones(height(T), 1), T.Cat, T.Cond, T.Cat .* T.Cond];
y    = T.Report;
mu   = glm.Fitted.Response;
eta  = glm.Fitted.LinearPredictor;

% Probit link derivatives: d(mu)/d(eta) = normpdf(eta), Var(y) = mu*(1-mu)
dmu  = normpdf(eta);
v    = max(mu .* (1 - mu), 1e-10);
w    = (dmu.^2) ./ v;

% Bread: (X' W X)^(-1)
bread = inv(Xmat' * (Xmat .* w));

% Score residuals per row: u_i = ((y - mu) .* dmu ./ v) .* X_i
score = ((y - mu) .* dmu ./ v) .* Xmat;

% Sum scores within each physical trial (TrlID)
[~, ~, clusIdx] = unique(T.TrlID);
clusScores = splitapply(@(x) sum(x, 1), score, clusIdx);

% Meat & Clustered Sandwich Covariance
meat     = clusScores' * clusScores;
covClus  = bread * meat * bread;
seClus   = sqrt(diag(covClus));

b    = glm.Coefficients.Estimate;
zVal = b ./ seClus;
pVal = 2 * normcdf(-abs(zVal));

table(glm.CoefficientNames', b, glm.Coefficients.SE, seClus, zVal, pVal, ...
    'VariableNames', {'Term', 'Estimate', 'Naive_SE', 'Cluster_SE', 'z', 'pValue'})