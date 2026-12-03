function res = compareSafe(m1, m2)
    % Safe LRT comparison between nested fitglme models (handles zero-boundary variance)
    dLL = max(0, m2.LogLikelihood - m1.LogLikelihood);
    LRStat = 2 * dLL;
    dDF = m2.NumEstimatedCoefficients - m1.NumEstimatedCoefficients;
    pVal = chi2cdf(LRStat, dDF, 'upper');
    dAIC = m2.ModelCriterion.AIC - m1.ModelCriterion.AIC; % Negative = m2 is better

    res = table(LRStat, dDF, pVal, dAIC, ...
        'VariableNames', {'LRStat', 'deltaDF', 'pValue', 'deltaAIC'});
end