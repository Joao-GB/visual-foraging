function auxS = saccPSOdetector(s)
auxS = s;
fs = s.F;
for i = 1:size(s.eyeraw,1)
    shortS = squeeze(s.eyeraw(i,1:2,:));
    S = [shortS' [0:1:(size(shortS,2)-1)]'/1000];
    [SacStructOut] = HcTask_SaccadeProcessing(S,0,0,fs);
    [on, off] = get_start_stop(SacStructOut.Saccade);
    if ~isempty(on) && ~isnan(s.macrosacvec(i, 1))
        auxS.macrosacvec(i, [1:5]) = [on(1) off(1) SacStructOut.PeakVelocity(1) SacStructOut.EndPointX(1) SacStructOut.EndPointY(1)];
        auxS.macrosacvec(i, 8) = SacStructOut.Amplitude(1);
    end
end