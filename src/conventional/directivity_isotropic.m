function [D_lin, D_dBi] = directivity_isotropic(w, d_lambda)
% DIRECTIVITY_ISOTROPIC  Exact directivity of a ULA of ISOTROPIC elements (closed form).
%
%   The array is axially symmetric about its own axis, with u = sin(theta) = cos(psi), so
%       D = 4*pi*|AF|_max^2 / int |AF|^2 dOmega = 2*|AF|_max^2 / int_{-1}^{1} |AF(u)|^2 du .
%   Expanding |AF|^2 and integrating term by term:
%       int_{-1}^{1} |AF|^2 du = 2 * w' * G * w,   G_mn = sin(z)/z,  z = 2*pi*d*(m-n)  (G_nn = 1)
%   hence   D = |AF|_max^2 / (w' G w).     (Uniform, d = lambda/2: D = N.)
%   Valid for any spacing, steering and complex excitation, for a lossless, perfectly matched
%   array of isotropic radiators in free space (the mutual-coupling-free element model).
    w = w(:);
    N = numel(w);
    xp = element_positions(N, d_lambda);
    z = 2*pi * (xp - xp.');                            % N x N
    G = ones(N);
    nz = z ~= 0;
    G(nz) = sin(z(nz)) ./ z(nz);
    P = real(w' * G * w);                              % total radiated power (up to a constant)
    if ~(P > 0)
        error('directivity_isotropic:zero', 'Excitation radiates no power (all-zero weights).');
    end
    u = linspace(-1, 1, 20001);
    amax = peak_refined(abs(array_factor(w, d_lambda, asind(u))));
    D_lin = amax^2 / P;
    D_dBi = 10*log10(D_lin);
end

function pk = peak_refined(y)
% Parabolic refinement of the maximum of a densely sampled smooth positive curve.
    [pk, i] = max(y);
    if i > 1 && i < numel(y)
        y1 = y(i-1); y2 = y(i); y3 = y(i+1);
        den = y1 - 2*y2 + y3;
        if den ~= 0
            pk = y2 - 0.125*(y3 - y1)^2 / den;
        end
    end
end
