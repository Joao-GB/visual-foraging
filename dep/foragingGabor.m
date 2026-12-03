function [gabor, matrices] = foragingGabor(screenRes, nStims, params, monitorW_mm, gaborAngle)
    if nargin < 5
        gaborAngle = zeros(1, nStims);
    end      

    % (a) Tamanho dos gabores, distância entre eles, em px, e cor do fundo
    gaborSize_px = floor(dva2pix(params.screenDist, monitorW_mm/10, screenRes.width, params.gaborSize_dva)/2)*2;

    % (b) Propriedades do Gabor
    gaborPPD = gaborSize_px/params.gaborSize_dva;
    gaborFreq = params.gaborFreq_cpd/gaborPPD;    % Frequência, ciclos por pixel (cpp)
    gaborSigma = gaborSize_px / 6;

    % (c) Cria a 'textura' em si
    matrices = zeros(gaborSize_px, nStims*gaborSize_px);
    for i = 1:nStims
        colRange = ((i-1)*gaborSize_px+1):(i*gaborSize_px);
        maux = CreateGrating(gaborSize_px,gaborFreq,gaborAngle(i),rand,1); % matrices(:, colRange) = CreateGrating(gaborSize_px,gaborFreq,gaborAngle(i),rand,1);
        matrices(:, colRange) = (maux - mean(maux(:)))/std(maux(:));
    end

    gabor.size_px = gaborSize_px;
    gabor.ppd     = gaborPPD;
    gabor.sigma   = gaborSigma;
end