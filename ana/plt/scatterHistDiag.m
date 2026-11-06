function scatterHistDiag(x, y, options)
    % Scatter plot com uma linha diagonal em y=x e um histograma ortogonal a ela
    % mostrando a distribuição das diferenças y - x no canto superior direito
    arguments
        x; y;
        options.histOrDensity        {mustBeText}    = 'hist';
        options.binsOrKernel         {mustBeNumeric} = 25;
        options.xlabel               {mustBeText}    = 'Variable X';
        options.ylabel               {mustBeText}    = 'Variable Y';
        options.title                {mustBeText}    = '';
        options.histScale            {mustBeNumeric} = 0.25;  % Altura do histograma em relação ao pedaço do eixo
                                                                % por conta do scatter 
        options.showProjectionLines                  = false; % Desenha linhas paralelas partindo do histograma, 
                                                                % para ver se os bins e pontos estão alinhados
    end
    x = x(:); y = y(:);
    figure('Color', 'w');
    ax = axes;
    hold(ax, 'on');
    % 1. Main Scatter Plot
    scatter(ax, x, y, 25, 'filled', ...
        'MarkerFaceColor', [0.1, 0.2, 0.5], ...
        'MarkerFaceAlpha', 0.5, ...
        'MarkerEdgeColor', 'none');
    % Axis boundaries & Equality Line (y = x)
    allVals  = [x; y];
    minVal   = min(allVals);
    maxVal   = max(allVals);
    valRange = maxVal - minVal;
    % Enforce 1:1 Aspect Ratio so 45-degree rotation is geometrically true
    axis(ax, 'square');
    plotLims = [minVal - 0.05*valRange, maxVal*(1+options.histScale)];
    xlim(ax, plotLims);
    ylim(ax, plotLims);
    % Draw y = x reference line
    plot(ax, plotLims, plotLims, 'k--', 'LineWidth', 1.2);
    % 2. Compute Differences (Y - X) in data units
    diffs = y - x;
    
    maxHistHeight = valRange * options.histScale;
    
    % Unit vectors along diagonal (h) and orthogonal to diagonal (d)
    u_diag  = [1; 1] / sqrt(2);   % Direction of histogram bar height
    u_ortho = [-1; 1] / sqrt(2);  % Direction of histogram baseline (perpendicular to y=x)
    % Base origin of the baseline (where Y - X = 0 intersects the top-right corner)
    cornerOrigin = [maxVal; maxVal];
    
    isDensity = any(strcmpi(options.histOrDensity, {'density', 'kernel', 'kde'}));

    if ~isDensity
        % --- HISTOGRAM MODE ---
        nbins = options.binsOrKernel;
        [counts, binEdges] = histcounts(diffs, nbins);
        maxValDist = max(counts);
        if maxValDist == 0, maxValDist = 1; end
        
        d_min = binEdges(1) / sqrt(2);
        d_max = binEdges(end) / sqrt(2);
        
        % 3. Construct Histogram Bars aligned geometrically with scatter plot
        for i = 1:length(counts)
            % Bin edges in data difference units (delta = Y - X)
            delta_left  = binEdges(i);
            delta_right = binEdges(i+1);
            
            % Convert delta (Y - X) into orthogonal spatial distance: d = delta / sqrt(2)
            d_left  = delta_left / sqrt(2);
            d_right = delta_right / sqrt(2);
            
            % Height of current bar scaled geometrically
            h = (counts(i) / maxValDist) * maxHistHeight;
            % 4 Corner points of the patch in 2D plot coordinates
            p1 = cornerOrigin + d_left*u_ortho;                  % Baseline left
            p2 = cornerOrigin + d_right*u_ortho;                 % Baseline right
            p3 = cornerOrigin + d_right*u_ortho + h*u_diag;      % Top right
            p4 = cornerOrigin + d_left*u_ortho  + h*u_diag;      % Top left
            if counts(i) > 0
                patch(ax, [p1(1) p2(1) p3(1) p4(1)], [p1(2) p2(2) p3(2) p4(2)], ...
                    [0.5, 0.5, 0.5], 'FaceAlpha', 0.7, 'EdgeColor', [0.2 0.2 0.2]);
            end
            % Optional: Draw guide lines parallel to y = x from bin boundaries into scatter plot
            if options.showProjectionLines
                lineStart = p1 - maxHistHeight * 20 * u_diag;
                plot(ax, [p1(1), lineStart(1)], [p1(2), lineStart(2)], '-', 'Color', [0.7 0.7 0], 'LineWidth', 1);
                plot(ax, [p2(1), lineStart(1)], [p2(2), lineStart(2)], '-', 'Color', [0 0.7 0.7]);
            end
        end
        diffMin = binEdges(1);
        diffMax = binEdges(end);
    else
        % --- DENSITY (KDE) MODE ---
        bw = options.binsOrKernel;
        diffMin = min(diffs);
        diffMax = max(diffs);
        gridSpan = diffMax - diffMin;
        if gridSpan == 0, gridSpan = 1; end
        
        % Generate KDE grid
        xGrid = linspace(diffMin - 0.1*gridSpan, diffMax + 0.1*gridSpan, 300);
        [f, ~] = ksdensity(diffs, xGrid, 'Kernel', 'normal', 'Bandwidth', bw, ...
            'BoundaryCorrection', 'reflection');
            
        maxValDist = max(f);
        if maxValDist == 0, maxValDist = 1; end
        
        % Project density polygon along orthogonal and diagonal vectors
        dGrid = xGrid / sqrt(2);
        fScaled = (f / maxValDist) * maxHistHeight;
        
        % Generate 2D spatial points for baseline and curve
        basePts = cornerOrigin + dGrid .* u_ortho;                  % 2xN
        curvePts = basePts + fScaled .* u_diag;                     % 2xN
        
        polyX = [basePts(1, :), fliplr(curvePts(1, :))];
        polyY = [basePts(2, :), fliplr(curvePts(2, :))];
        
        patch(ax, polyX, polyY, [0.5, 0.5, 0.5], 'FaceAlpha', 0.7, ...
            'EdgeColor', [0.2, 0.2, 0.2], 'LineWidth', 1);
            
        d_min = dGrid(1);
        d_max = dGrid(end);
        diffMin = xGrid(1);
        diffMax = xGrid(end);
    end

    % 4. Add Baseline Axis Line
    baseStart = cornerOrigin + d_min*u_ortho;
    baseEnd   = cornerOrigin + d_max*u_ortho;
    plot(ax, [baseStart(1), baseEnd(1)], [baseStart(2), baseEnd(2)], 'k-', 'LineWidth', 1.2);

    % --- 5. Adaptive Ticks and Tick Labels along Orthogonal Baseline ---
    % Adaptive tick spacing targeting 5 to 8 clean tick intervals
    rawRange = diffMax - diffMin;
    if rawRange > 0
        rawStep = rawRange / 6;
        magnitude = 10^floor(log10(rawStep));
        residual  = rawStep / magnitude;
        if residual < 1.5
            niceStep = 1 * magnitude;
        elseif residual < 3.5
            niceStep = 2 * magnitude;
        elseif residual < 7.5
            niceStep = 5 * magnitude;
        else
            niceStep = 10 * magnitude;
        end
        
        firstTick = ceil(diffMin / niceStep) * niceStep;
        lastTick  = floor(diffMax / niceStep) * niceStep;
        tickVals  = firstTick : niceStep : lastTick;
        
        tickLen = valRange * 0.012; % Tick mark length in spatial units
        
        for k = 1:length(tickVals)
            tVal = tickVals(k);
            dT = tVal / sqrt(2);
            pBase = cornerOrigin + dT * u_ortho;
            
            % Draw outward tick line (pointing away from diagonal)
            pTickEnd = pBase - tickLen * u_diag;
            plot(ax, [pBase(1), pTickEnd(1)], [pBase(2), pTickEnd(2)], 'k-', 'LineWidth', 1);
            
            % Position tick text label slightly beyond tick mark
            pText = pBase - (tickLen * 2.2) * u_diag;
            text(ax, pText(1), pText(2), sprintf('%g', tVal), ...
                'FontSize', 7.5, ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle');
        end
    end

    % Formatting
    xlabel(ax, options.xlabel);
    ylabel(ax, options.ylabel);
    if ~isempty(options.title), title(ax, options.title); end
    set(ax, 'TickDir', 'out', 'Box', 'off', 'FontSize', 9);
    grid(ax, 'on');
    hold(ax, 'off');
end