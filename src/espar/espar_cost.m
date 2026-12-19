function J = espar_cost(x, P)
% Cost of a reactance vector (see espar_build_problem).
    X = espar_decode_reactance(x, P);
    d = zeros(P.nPorts, 1);
    if isfinite(P.loadQ), d(2:end) = abs(X) / P.loadQ; end
    d(2:end) = d(2:end) + 1j*X;
    I = (P.A0 + diag(d)) \ P.V;
    Prad = real(I' * P.Q * I);
    if ~(Prad > 0), J = 1e3; return; end
    Pacc = 0.5*real(conj(I(1)) * (1 - P.Zs*I(1)));
    U = P.cP * abs(P.Gaz * I).^2;
    [Umax, ip] = max(U);
    w = P.w;  J = 0;
    if w.wG ~= 0
        U0 = P.cP * abs(P.G0 * I)^2;
        Pref = Pacc;
        if P.realized, Pref = 1 / (8*P.Zs); end                    % available source power: realised gain
        if ~P.energyConsistent, Pref = Prad; end                   % imported matrix: use directivity
        J = J - w.wG * 10*log10(max(4*pi*U0 / max(Pref, eps), 1e-6));
    end
    if w.wS ~= 0
        J = J + w.wS * 10*log10(max(max(U(~P.sector)) / Umax, 1e-10));
    end
    if w.wU ~= 0
        J = J + w.wU * 10*log10(max(sum(U(~P.sector)) / sum(U), 1e-10));
    end
    if w.wN ~= 0 && ~isempty(P.nullDeg)
        nd = 10*log10(max(P.cP * abs(P.Gn * I).^2 / Umax, 1e-10));
        J = J + w.wN * sum(max(0, nd - P.nullTarget));
    end
    if w.wP ~= 0
        err = abs(mod(P.phi(ip) - P.phi0 + 180, 360) - 180);
        J = J + w.wP * max(0, err - P.tol);
    end
    if w.wB ~= 0 && isfinite(P.maxHPBW)
        J = J + w.wB * max(0, periodic_hpbw(U / Umax, ip, P.dphi) - P.maxHPBW);
    end
end

function h = periodic_hpbw(U, ip, dphi)
% Width of the contiguous region around the peak with U >= 1/2 (linear interpolation at both ends).
    n = numel(U);  left = 0;  right = 0;
    while left < n-1 && U(mod(ip - 1 - (left+1), n) + 1) >= 0.5, left = left + 1; end
    while right < n-1 && U(mod(ip - 1 + (right+1), n) + 1) >= 0.5, right = right + 1; end
    if left + right >= n - 1, h = 360; return; end
    uL = U(mod(ip - 1 - left, n) + 1);  uL2 = U(mod(ip - 1 - (left+1), n) + 1);
    uR = U(mod(ip - 1 + right, n) + 1);  uR2 = U(mod(ip - 1 + (right+1), n) + 1);
    h = (left + (uL - 0.5)/(uL - uL2) + right + (uR - 0.5)/(uR - uR2)) * dphi;
end
