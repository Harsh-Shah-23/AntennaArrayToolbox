function [dB, mag] = pattern_dB(w, d_lambda, element, theta_deg, usetotal)
% PATTERN_DB  Normalised pattern in dB (0 dB = own peak), floored at -240 dB to avoid log(0).
%   usetotal = false (default): ARRAY FACTOR only;  true: element pattern x array factor.
    if nargin < 5, usetotal = false; end
    mag = abs(array_factor(w, d_lambda, theta_deg));
    if usetotal, mag = mag .* element_pattern(element, theta_deg); end
    mag = mag / max(mag);
    dB = 20*log10(max(mag, 1e-12));
end
