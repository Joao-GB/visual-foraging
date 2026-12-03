function plotSaveStimuliScreen(mat, trl, trlIdx, auxPath)
    if nargin < 4 || isempty(auxPath)
        auxPath = pwd; % Default to current working directory if omitted
    end
    % SAVESTIMULISCREEN Generates a 4 x nStims stimuli grid using Psychtoolbox
    % and exports a lossless image file directly from the framebuffer.

    %% 1. Standard Psychtoolbox Preamble & Window Initialization
    PsychDefaultSetup(2);
    Screen('Preference', 'TextAlphaBlending', 1);
    Screen('Preference', 'SuppressAllWarnings', 1);
    Screen('Preference', 'SkipSyncTests', 1);
    Screen('Preference', 'SyncTestSettings', [], [], 0.2, 10);
    
    PsychImaging('PrepareConfiguration');
    PsychImaging('AddTask', 'General', 'UseFastOffscreenWindows');
    PsychImaging('AddTask', 'General', 'FloatingPoint32BitIfPossible');
    
    screenNumber = max(Screen('Screens'));
    
    % Background setup (Grey background, e.g., 0.5 for 0-1 float or 128 for 8-bit)
    bgColor = mat.drP.grey; 
    [win, winRect] = PsychImaging('OpenWindow', screenNumber, bgColor, [], 32, 2, [], [], kPsychNeed32BPCFloat);
    
    % Set proper Alpha Blending for texture drawing
    Screen('BlendFunction', win, GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);

    %% 2. Parameter Extraction & Grid Geometry Setup (with 1-stmSize spacing)
    aSigma = 10; gaborCpd = 7;
    params = mat.prm; params.gaborFreq_cpd = gaborCpd;
    stmSize = mat.txP.gabor.size_px;
    nStims  = mat.tkP.nStims;
    nRows   = 1;
    [oriFilter, ~] = MakeOriFilter1(stmSize, aSigma, mat.prm.rSigma2);
    [gabor, gaborMatrix] = foragingGabor(mat.dpP.screenRes, 1, params, mat.dpP.monitorW_mm);
    mat.txP.gabor    = gabor;
    mat.txP.gabor.matrix  = gaborMatrix;

    % Spacing equal to 1 stimulus size (1 * stmSize)
    gapSize = stmSize; 
    stepX   = stmSize + gapSize;
    stepY   = stmSize + gapSize;

    % Total width and height including the gaps between patches
    gridWidth  = nStims * stmSize + (nStims - 1) * gapSize;
    gridHeight = nRows * stmSize + (nRows - 1) * gapSize;

    % Center the entire grid block on the screen
    [screenCenterX, screenCenterY] = RectCenter(winRect);
    gridRect = CenterRectOnPointd([0 0 gridWidth gridHeight], screenCenterX, screenCenterY);

    % Base single stimulus rect
    baseRect = [0 0 stmSize stmSize];

    % Pre-allocate dstRects matrices (4 x nStims each)
    dstRects1 = zeros(4, nStims);
    dstRects2 = zeros(4, nStims);
    dstRects3 = zeros(4, nStims);
    dstRects4 = zeros(4, nStims);

    % Top-left starting positions for first row and first column
    xStart = gridRect(1) + stmSize / 2;
    yStart = gridRect(2) + stmSize / 2;

    % Calculate exact center locations for each patch across 4 rows
    for j = 1:nStims
        xPos = xStart + (j - 1) * stepX;
        
        dstRects1(:, j) = CenterRectOnPointd(baseRect, xPos, yStart + 0 * stepY)';
        dstRects2(:, j) = CenterRectOnPointd(baseRect, xPos, yStart + 1 * stepY)';
        dstRects3(:, j) = CenterRectOnPointd(baseRect, xPos, yStart + 2 * stepY)';
        dstRects4(:, j) = CenterRectOnPointd(baseRect, xPos, yStart + 3 * stepY)';
    end

    % Source rects mapping individual patches out of the continuous noise strip
    noiseCenters = [0:stmSize:(nStims-1)*stmSize; zeros(1, nStims)] + stmSize/2;
    srcRects = CenterRectOnPointd(repmat(baseRect, [nStims, 1])', noiseCenters(1, :), noiseCenters(2, :));

    %% 3. Generate Noise & Texture Matrices
    orientation = trl(trlIdx).stmOri;

    noiseMatrix   = zeros(stmSize, nStims * stmSize);
    oriPinkMatrix = zeros(stmSize, nStims * stmSize);
    auxNoiseMatrix = pinkNoise(nRows * stmSize, nStims * stmSize);

    for j = 1:nStims
        colRange = ((j-1)*stmSize + 1) : (j*stmSize);
        aux = auxNoiseMatrix(:, colRange);
        aux1 = butterFilter(aux, mat.txP.noiseLoCutFreq, mat.txP.noiseHiCutFreq);
        noiseMatrix(:, colRange) = (aux1 - mean(aux1(:))) / std(aux1(:));
        oriPinkMatrix(:, colRange) = ApplyOriFilter1(oriFilter, mat.txP.OFsize{1}, aux);
    end

    %% 4. Create PTB Textures
    noiseTex   = Screen('MakeTexture', win, mat.prm.noiseSTDmult   * noiseMatrix,      [], [], 1);
    gaborTex   = Screen('MakeTexture', win, mat.prm.gaborSTDmult   * mat.txP.gabor.matrix, [], [], 1);
    oriPinkTex = Screen('MakeTexture', win, mat.prm.stimSTDmult    * oriPinkMatrix,    [], [], 1);

    %% 5. Render Stimuli Grid to Framebuffer
    Screen('BlendFunction', win, GL_ONE, GL_ONE);
    
    % Row 1: Gabor + Noise
    Screen('DrawTextures', win, gaborTex, [], dstRects1, orientation);
    Screen('DrawTextures', win, noiseTex, srcRects, dstRects1, orientation);
    
    % Row 2: Noise
    Screen('DrawTextures', win, noiseTex, srcRects, dstRects2, orientation);
    
    % Row 3: Oriented Pink Noise
    Screen('DrawTextures', win, oriPinkTex, srcRects, dstRects3, orientation);
    
    % Row 4: Shifted Noise & Shifted Orientation
    dstRects4 = circshift(dstRects4, -1, 2);
    orientationShifted = circshift(orientation, 1, 2);
    Screen('DrawTextures', win, noiseTex, srcRects, dstRects4, orientationShifted);

    % Flip to screen
    Screen('Flip', win);

    %% 6. Save Framebuffer directly to disk
    allLeft   = min(dstRects1(1, :));
    allTop    = min(dstRects1(2, :)); % Top edge of Row 1
    allRight  = max(dstRects4(3, :));
    allBottom = max(dstRects4(4, :));
    marginPx = stmSize;
    cropRect = [allLeft - marginPx, allTop - marginPx, allRight + marginPx, allBottom + marginPx];
    cropRect = [max(0, cropRect(1)), max(0, cropRect(2)), ...
                min(winRect(3), cropRect(3)), min(winRect(4), cropRect(4))];
    imgArray = Screen('GetImage', win, cropRect); 
    
    % Ensure directory exists and build path
    if ~exist(auxPath, 'dir')
        mkdir(auxPath);
    end
    fileName = fullfile(auxPath, 'fig1Stms.png');
    
    imwrite(imgArray, fileName);
    fprintf('Successfully saved stimuli grid to: %s\n', fileName);

    %% 7. Wait for ESC key press before closing
    fprintf('Press ESC on keyboard to close PTB window...\n');
    kbNameEsc = KbName('Escape');
    
    while true
        [keyIsDown, ~, keyCode] = KbCheck;
        if keyIsDown && keyCode(kbNameEsc)
            break;
        end
        WaitSecs(0.01); % Yield CPU cycles
    end

    %% 8. Clean up PTB textures and close window
    Screen('Close', [noiseTex, gaborTex, oriPinkTex]);
    sca;
end