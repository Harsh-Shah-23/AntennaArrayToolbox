function [D_lin, D_dBi] = directivity_numeric(w, d_lambda, element)
% DIRECTIVITY_NUMERIC  Directivity of (element pattern x array factor) by numerical integration.
%   Axially symmetric patterns only (isotropic or collinear dipole elements), u = cos(psi):
%       D = 2*|E|_max^2 / int_{-1}^{1} |E(u)|^2 du      (trapezoidal rule, 40001 points)
%   Mutual coupling is ignored.
    u = linspace(-1, 1, 40001);
    th = asind(u);
    E = abs(element_pattern(element, th) .* array_factor(w, d_lambda, th));
    [pk, i] = max(E);
    if i > 1 && i < numel(E)
        den = E(i-1) - 2*E(i) + E(i+1);
        if den ~= 0, pk = E(i) - 0.125*(E(i+1) - E(i-1))^2 / den; end
    end
    I = trapz(u, E.^2);
    if ~(I > 0), error('directivity_numeric:zero', 'Pattern has zero radiated power.'); end
    D_lin = 2 * pk^2 / I;
    D_dBi = 10*log10(D_lin);
end
