function [w, pos] = x_to_design(x, P)
% Decode an optimiser vector into the complex excitations w (N x 1) and the element positions pos (N x 1, wavelengths).
% The steering phase is computed for the decoded positions: w_n = a_n exp(j(phi_n - 2 pi pos_n sin(theta0))).
    x = x(:);
    ah = x(1:P.nAmp);
    if P.symAmp, a = ah(P.symIdx); else, a = ah; end
    phi = zeros(P.N, 1);
    if P.optimizePhase, phi = x(P.nAmp + (1:P.N)); end
    switch P.spacingMode
        case 'uniform',    pos = element_positions(P.N, x(end));
        case 'nonuniform', s = x(end-P.nSpace+1:end);  pos = cumsum([0; s]);  pos = pos - mean(pos);
        otherwise,         pos = element_positions(P.N, P.d);
    end
    w = a .* exp(1j*(phi - 2*pi*pos*sind(P.theta0)));
end
