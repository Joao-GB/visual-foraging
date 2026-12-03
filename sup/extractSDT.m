function sdt = extractSDT(mdl, stimVar, catVars)
% EXTRACTSDT Builds callable d'(Z) and c(Z) functions from a probit GLM/GLMM.
%
% Usage:
%   sdt = extractSDT(glm2, 'Cat', {'Cond'});
%   sdt.ranges.Cond  -> [-0.5; 0.5]   (all unique values, since categorical)
%   sdt.ranges.Dist  -> [-2.1, 3.4]   ([min, max], since continuous)

    if nargin < 2 || isempty(stimVar), stimVar = 'Cat'; end
    if nargin < 3 || isempty(catVars), catVars = {}; end
    if ischar(catVars) || isstring(catVars), catVars = cellstr(catVars); end

    % 1. Identify active predictors Z_j (excluding stimVar)
    predVars = mdl.PredictorNames;
    zVars    = predVars(~strcmp(predVars, stimVar));

    % 2. Extract ranges (all unique values if categorical, [min, max] otherwise)
    T_data = mdl.Variables;
    nZ     = numel(zVars);
    ranges = struct();
    isCat  = struct();

    for j = 1:nZ
        name = zVars{j};
        v    = T_data.(name);
        flag = ismember(name, catVars) || iscategorical(v) || islogical(v) || isstring(v) || iscellstr(v);
        isCat.(name) = flag;

        if flag
            if isnumeric(v)
                ranges.(name) = unique(v(~isnan(v)))'; % Row vector of all distinct levels
            else
                ranges.(name) = categories(categorical(v))';
            end
        else
            ranges.(name) = [min(v, [], 'omitnan'), max(v, [], 'omitnan')];
        end
    end

    T_base = T_data(1, :);

    % 3. Vectorized evaluator on the probit link scale
    function [d_out, c_out] = evalSDT(varargin)
        if numel(varargin) ~= nZ
            error('Expected %d input(s) matching sdt.vars: %s', nZ, strjoin(zVars, ', '));
        end
        if nZ == 0
            outSize = [1, 1];
            nEval   = 1;
        else
            szList      = cellfun(@size, varargin, 'UniformOutput', false);
            [~, idxMax] = max(cellfun(@prod, szList));
            outSize     = szList{idxMax};
            nEval       = prod(outSize);
        end

        T_sig = repmat(T_base, nEval, 1);
        T_noi = T_sig;
        T_sig.(stimVar)(:) = +0.5;
        T_noi.(stimVar)(:) = -0.5;

        for k = 1:nZ
            val = varargin{k};
            if isscalar(val), val = repmat(val, nEval, 1); else, val = val(:); end
            T_sig.(zVars{k}) = val;
            T_noi.(zVars{k}) = val;
        end

        if isa(mdl, 'GeneralizedLinearMixedModel')
            eta_sig = predict(mdl, T_sig, 'Link', 'probit', 'Conditional', false);
            eta_noi = predict(mdl, T_noi, 'Link', 'probit', 'Conditional', false);
        else
            eta_sig = norminv(predict(mdl, T_sig));
            eta_noi = norminv(predict(mdl, T_noi));
        end

        d_out = reshape(eta_sig - eta_noi, outSize);
        c_out = reshape(-0.5 * (eta_sig + eta_noi), outSize);
    end

    function d_out = evalD(varargin), [d_out, ~] = evalSDT(varargin{:}); end
    function c_out = evalC(varargin), [~, c_out] = evalSDT(varargin{:}); end

    sdt.vars          = zVars;
    sdt.isCategorical = isCat;
    sdt.ranges        = ranges;
    sdt.dprime        = @evalD;
    sdt.c             = @evalC;
end