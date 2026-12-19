function AF = array_factor(w, d_lambda, theta_deg)
% ARRAY_FACTOR  Complex array factor of a uniform linear array of isotropic sources.
%
%   AF(theta) = sum_n w_n * exp( j*2*pi * x_n * sin(theta) ),   x_n in wavelengths
%
%   w          complex excitations (N elements)
%   d_lambda   spacing in wavelengths (at the EVALUATION frequency)
%   theta_deg  angle(s) from broadside [deg]
%
% This is ONLY the array factor.  The total radiation pattern of real elements is
%   E_total(theta) = E_element(theta) * AF(theta)   (see element_pattern / total_pattern).
    w = w(:);
    N = numel(w);
    x = element_positions(N, d_lambda);          % N x 1 [wavelengths]
    u = sind(theta_deg(:)).';                    % 1 x M, direction cosine
    AF = (w.') * exp(1j * 2*pi * (x * u));       % 1 x M  (plain transpose: no conjugation)
    AF = reshape(AF, size(theta_deg));
end
