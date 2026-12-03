function [allGoodTrl, fixDurTrl, keepIdx] =  getGoodTrl(trl, mat, trlName)
    % O próprio foragingTrlProps já rejeita os trials em que o probe sacádico 
    % é já visto por meio da linha:
    % trl(i).trlKeep = trlKeep && ~trl(i).probeSeen && hasProbeResp(i);
    keepIdx = logical([trl.trlKeep]);
    fixDurTrl = arrayfun(@(s) ~isempty(s.nROIsBeforeUpdate) && numel(s.forHistFixDur) >= s.nROIsBeforeUpdate, trl);
    
    allGoodTrl = false(size(trl));
    
    %% 1. Calcula o limite de latência apenas para os trials mantidos:
    % (i)  a diferença entre o início da sacada e o fim do estímulo não pode
    %     ser muito grande
    % (ii) a diferença entre o fim da sacada (início da próxima fixação) e
    %     o fim da fase 3 tem que ser maior que um mínimo (uns 10 ou 15 ms)
    % (ii) o sujeito deve ver um mínimo do estímulo
    maxSubjDelay = -mat.prm.maxDelayFixOffP3;
    minSeen  = - .020;mat.prm.minP3Dur;
    PCdelay = .01;
%     P3SaccLatencyLims = [mat.prm.maxDelayFixOffP3, mat.prm.minP3Dur];
    P3SaccInterval1= [trl(keepIdx).saccInterval1]/ 1000;
    P3SaccInterval = [trl(keepIdx).saccInterval] / 1000;
    P3SaccLatency = [trl(keepIdx).saccLatency] / 1000;
    
    % 
    if contains(trlName, 'TREINO')
        % Para o treino não tem requisito de tempo mínimo visto, apenas que
        % não pode ser tarde demais nem fovear
        latencyMask = P3SaccInterval >= maxSubjDelay & P3SaccInterval1 > PCdelay; 
    else
        latencyMask = P3SaccInterval >= maxSubjDelay & P3SaccLatency <= minSeen & P3SaccInterval1 > PCdelay; % & P3SaccInterval < 0
    end
    %% 2. Identifica as distâncias entre fixação e probe, bem como a amplitude do PSO
    maxDist = mat.prm.gaborSize_dva/2 + 1.5;
    PSOmax = 1.5;

    probePos      = pixel_to_dva([trl(keepIdx).probePosPix], 'dist', mat.prm.screenDist, 'width', mat.dpP.monitorW_mm/10, 'res', mat.dpP.screenRes.width)';
    probePosFix   = pixel_to_dva([trl(keepIdx).probePosFixPix], 'dist', mat.prm.screenDist, 'width', mat.dpP.monitorW_mm/10, 'res', mat.dpP.screenRes.width)';

    P3SaccIdx    = arrayfun(@(s) find(s.eyeMovs.saccades.lims(1,:) >= s.eyeMovs.fixations.lims(2, find(s.fixPerPhase(3,:), 1, 'last')), 1, 'first'), trl(keepIdx));
    PSOamp = arrayfun(@(s, t)getPSOamp(s, s.eyeMovs.psos.lims, t), trl(keepIdx), P3SaccIdx);


    distanceMask = vecnorm(probePos'-probePosFix') <= maxDist & PSOamp <= PSOmax;
    
    % Atribui verdadeiro apenas onde AMBOS os critérios passaram
    allGoodTrl(keepIdx) = latencyMask & distanceMask;
    
    fprintf('\n----------------------------------\n%s\nNúmero de trials pré-selecionados: %d\n', trlName, sum(keepIdx))
    fprintf('Número de trials válidos final: %d\n', sum(allGoodTrl))
    end

function amp = getPSOamp(s, lims, t)
    if isempty(lims)
        amp = 0;
    else
        idx = find(s.eyeMovs.psos.lims(1,:) == s.eyeMovs.saccades.lims(2,t)+1);
        if isempty(idx), amp = 0;
        else,            amp = s.eyeMovs.psos.amp(idx);
        end
    end
end