function splinesForGLM(Y, X, C, D)
% Assumindo que eu tenho 3 preditores para
% Um

% Ensure column vectors
Y = Y(:);
X = X(:);
C = C(:);
D = D(:);

% Effect coding
X = X - 0.5;
C = C - 0.5;

% Standardize D
Dmean = mean(D, 'omitnan');
Dstd  = std(D, 'omitnan');
D     = (D - Dmean) / Dstd;

% Five knot locations
knotProb = [0.05 0.275 0.50 0.725 0.95];
knots = quantile(D, knotProb);

% Check for duplicated knots
if numel(unique(knots)) < 5
    error('Some knots are duplicated. Check the distribution of D.');
end

K = numel(knots);

% Construct restricted cubic spline basis
S = zeros(length(D), K-1);

% First basis column: linear component
S(:,1) = D;

% Remaining columns: nonlinear components
for j = 1:(K-2)

    S(:,j+1) = ( ...
        max(D-knots(j),0).^3 ...
        - max(D-knots(K-1),0).^3 .* ...
          (knots(K)-knots(j))/(knots(K)-knots(K-1)) ...
        + max(D-knots(K),0).^3 .* ...
          (knots(K-1)-knots(j))/(knots(K)-knots(K-1)) ...
        ) / (knots(K)-knots(1))^2;

end

% Construct table
T = table(Y, X, C, D);

% Condition interaction
T.XC = X .* C;

% Stimulus-class-by-spline interactions
for k = 1:size(S,2)
    T.(['XS' num2str(k)]) = X .* S(:,k);
end

% Construct model formula
formula = 'Y ~ X + C + D + XC';

for k = 1:size(S,2)
    formula = [formula ' + XS' num2str(k)];
end

% Fit probit GLM
mdl = fitglm(T, formula, ...
    'Distribution', 'binomial', ...
    'Link', 'probit');

% Display results
disp(mdl);

% Grid of D values for plotting
Dgrid = linspace(min(D), max(D), 200)';

% Construct spline basis for the grid
Sgrid = zeros(length(Dgrid), K-1);

Sgrid(:,1) = Dgrid;

for j = 1:(K-2)

    Sgrid(:,j+1) = ( ...
        max(Dgrid-knots(j),0).^3 ...
        - max(Dgrid-knots(K-1),0).^3 .* ...
          (knots(K)-knots(j))/(knots(K)-knots(K-1)) ...
        + max(Dgrid-knots(K),0).^3 .* ...
          (knots(K-1)-knots(j))/(knots(K)-knots(K-1)) ...
        ) / (knots(K)-knots(1));

end

% Coefficients and covariance matrix
beta = mdl.Coefficients.Estimate;
V = mdl.CoefficientCovariance;

coefNames = mdl.CoefficientNames;

% Condition values
Clevels = [-0.5 0.5];

figure;
hold on;

for c = 1:2

    % Linear predictor contrast defining d'(D,C)
    L = zeros(length(Dgrid), length(beta));

    % X coefficient
    idx = strcmp(coefNames, 'X');
    L(:,idx) = 1;

    % X:C interaction
    idx = strcmp(coefNames, 'XC');
    L(:,idx) = Clevels(c);

    % X-by-spline interactions
    for k = 1:size(Sgrid,2)
        idx = strcmp(coefNames, ['XS' num2str(k)]);
        L(:,idx) = Sgrid(:,k);
    end

    % Estimated d'
    dprime = L * beta;

    % Standard errors
    se = sqrt(sum((L * V) .* L, 2));

    % 95% confidence intervals (pointwise Wald intervals?)
    lower = dprime - 1.96 * se;
    upper = dprime + 1.96 * se;

    % Plot
    plot(Dgrid, dprime, 'LineWidth', 2);

    plot(Dgrid, lower, '--');
    plot(Dgrid, upper, '--');

end

xlabel('D (standardized)');
ylabel('d''');
legend('Condition 1', '95% CI', '', ...
       'Condition 2', '95% CI', '');
title('Sensitivity as a function of D');
grid on;
hold off;