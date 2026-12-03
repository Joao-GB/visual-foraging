%% -- FIG 1 --
% Gerar tajetória e placholders (para referência de posição apenas)
load('C:\Users\joaog\OneDrive\Área de Trabalho\USP\Mestrado\Projeto\scripts\foraging\vis-aux\s0and2_all.mat')
i=1412; goodIdx = find(allGoodTrl); fs = mat.prm.fs;
screenHalfDva = pixel_to_dva(mat.dpP.winCenter, 'dist', mat.prm.screenDist, 'width', mat.dpP.monitorW_mm/10, 'res', mat.dpP.screenRes.width);
limsTotal = [allTrlProps(goodIdx(i)).phaseLimsTime(1,1), allTrlProps(goodIdx(i)).phaseLimsTime(4,2)];
limsPlot1 = [allTrlProps(goodIdx(i)).ROILimsTime(1,1) allTrlProps(goodIdx(i)).phaseLimsTime(1,2)];
limsPlot2 = [allTrlProps(goodIdx(i)).ROILimsTime(1,1) allTrlProps(goodIdx(i)).P3FixLimsTime(1)];
limsPlot3 = [allTrlProps(goodIdx(i)).ROILimsTime(1,1) allTrlProps(goodIdx(i)).phaseLimsTime(4,2)];
auxPath = 'C:\Users\joaog\OneDrive\Área de Trabalho\USP\Mestrado\Projeto\scripts\foraging\vis-aux';
fig = plotColoredTrajectory(allTrlProps(goodIdx(i)).eyeMovs.data.filt_lin', fs, limsTotal, limsPlot3, 'xlim', screenHalfDva(1)*[-1 1], 'ylim', screenHalfDva(2)*[-1 1]);
fig2 = plotPlaceholders(allTrlProps(goodIdx(i)).stmPosDva', 'xlim', screenHalfDva(1)*[-1 1], 'ylim', screenHalfDva(2)*[-1 1]);
print(fig,fullfile(auxPath, 'fig1Traj3.pdf'),'-dpdf','-r1200','-vector')
print(fig2,fullfile(auxPath, 'fig1Placeholders.pdf'),'-dpdf','-r1200','-vector')

% Gera todos os estímulos
oriFilt = 10;
stmSize = mat.txP.gabor.size_px; nStims = mat.tkP.nStims; nRows = 4;

noiseCenters = [0:mat.txP.gabor.size_px:(nStims-1)*mat.txP.gabor.size_px; zeros(1, nStims)] + mat.txP.gabor.size_px/2;
baseRect = [0 0 mat.txP.gabor.size_px mat.txP.gabor.size_px];
srcRects = CenterRectOnPointd(repmat(baseRect, [nStims,1])', noiseCenters(1,:), noiseCenters(2,:));
alphas = ones(nStims, 1);
orientation = allTrlProps(i).stmOri;

noiseMatrix = zeros(mat.txP.gabor.size_px, (nStims)*mat.txP.gabor.size_px);
oriPinkMatrix = zeros(mat.txP.gabor.size_px, (nStims)*mat.txP.gabor.size_px);
auxNoiseMatrix = pinkNoise((nRows)*mat.txP.gabor.size_px, (nStims)*mat.txP.gabor.size_px);
for j=1:(nStims)
    colRange = ((j-1)*mat.txP.gabor.size_px+1):(j*mat.txP.gabor.size_px);
    aux = auxNoiseMatrix(:,colRange);
    aux1 = butterFilter(aux, mat.txP.noiseLoCutFreq, mat.txP.noiseHiCutFreq);
    noiseMatrix(:, colRange) = (aux1 - mean(aux1(:)))/std(aux1(:));
    oriPinkMatrix(:,colRange) = ApplyOriFilter1(oriFilt, mat.txP.OFsize{1}, aux);
end
noiseTex   = Screen('MakeTexture', auxWin,  mat.prm.noiseSTDmult*noiseMatrix,      [], [], 1);
gaborTex   = Screen('MakeTexture', auxWin,  mat.prm.gaborSTDmult*mat.txP.gabor.matrix, [], [], 1);
oriPinkTex = Screen('MakeTexture', auxWin,  mat.prm.stimSTDmult *oriPinkMatrix,    [], [], 1);

Screen('BlendFunction', auxWin, GL_ONE, GL_ONE);
Screen('DrawTextures', auxWin, gaborTex, [], dstRects1, orientation, [], [], alphas);
Screen('DrawTextures', auxWin, noiseTex, srcRects, dstRects1, orientation);

Screen('DrawTextures', auxWin, noiseTex, srcRects, dstRects2, orientation);

Screen('DrawTextures', auxWin, oriPinkTex, srcRects, dstRects3, orientation, [], [], [], []);


dstRects4 = circshift(dstRects4, -1, 2);
orientation = circshift(orientation, 1, 2);

Screen('DrawTextures', auxWin, noiseTex, srcRects, dstRects4, orientation);


%% -- DEBUG --
% foragingTrlProps
figure; scatter(trl(i).stmPosDva(1,:), trl(i).stmPosDva(2,:))
hold on; plot(eyeMovs.data.filt_lin(1,:), eyeMovs.data.filt_lin(2,:))
figure; scatter(trl(i).stmPosPix(1,:), trl(i).stmPosPix(2,:))
hold on; plot(trlEyeData.coord(1,:), trlEyeData.coord(2,:))