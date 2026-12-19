function g = grating_lobe_check(d_lambda, steer_deg)
% True when a grating lobe enters visible space: sin(theta_m) = sin(theta0) + m/d is visible for some m ~= 0
% when d*(1+|sin(theta0)|) >= 1. For non-uniform arrays the largest spacing is used (conservative).
    d = max(d_lambda(:));
    if numel(d_lambda) > 1, d = max(diff(sort(d_lambda(:)))); end
    g = d * (1 + abs(sind(steer_deg))) >= 1 - 1e-9;
end
