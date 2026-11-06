function [time, bracket] = roundBracket(lims, fs, margin, rampDuration)
    if nargin < 3, margin = 0; end
    if nargin < 4, rampDuration = 0.008; end
    
    lims(1) = lims(1) + margin; 
    lims(2) = lims(2) - margin;
    width = lims(2) - lims(1);
    
    % Ensure width is at least twice the ramp duration
    rampDuration = min(rampDuration, width / 2);
    
    time = 0:(1/fs):width;
    
    % 1. Left Ramp (0 to rampDuration)
    % Logistic curve centered at rampDuration / 2
    k = 10 / rampDuration; % Steepness scaled to ramp duration
    t_mid1 = rampDuration / 2;
    rampUp = min(max(time / rampDuration, 0), 1);
    
    % 2. Right Ramp (width - rampDuration to width)
    t_mid2 = width - (rampDuration / 2);
    rampDown = min(max((width - time) / rampDuration, 0), 1);
    
    % Combine: Product of two sigmoids creates fixed rounded ends + flat top
    bracket = rampUp .* rampDown;
    
    % Shift time to absolute trial limits
    time = time + lims(1);
end