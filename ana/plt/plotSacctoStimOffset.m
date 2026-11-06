function plotSacctoStimOffset(st, mat)

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2.5 2.5, width_cm, height_cm], 'PaperUnits', 'centimeters', 'PaperSize', [width_cm, height_cm]);
    set(fig, 'GraphicsSmoothing', 'on');
    
    arrayfun(@(s) s.eyeMovs.data.filt_lin(s.saccLims(1):s.saccLims(2)), st, 'UniformOutput',false);
end

