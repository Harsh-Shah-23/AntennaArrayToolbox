function [J, info] = cost_function(x, P)
% COST_FUNCTION  Penalised PSLL objective (dB) for the evolutionary optimisers. See build_problem.
    [w, pos] = x_to_design(x, P);
    if P.varSpacing
        E = exp(1j*2*pi*(P.u * pos.'));
        En = exp(1j*2*pi*(sind(P.nullDeg(:)) * pos.'));
    else
        E = P.E;  En = P.En;
    end
    af = abs(E * w);
    amax = max(af);
    if ~(amax > 1e-9)
        J = 1e3; info = struct(); return;                 % degenerate (all-zero) excitation
    end
    afn = af / amax;
    [~, ip] = max(afn);

    psll = 20*log10(max(max(afn(P.slMask)), 1e-10));
    if ~isempty(P.targetPSLL)                              % reaching the target counts fully, further gain only weakly
        psll = max(psll, P.targetPSLL) + 0.02*min(psll - P.targetPSLL, 0);
    end

    nullPen = 0; nullDB = [];
    if ~isempty(P.nullDeg)
        nullDB = 20*log10(max(abs(En * w) / amax, 1e-10));
        nullPen = sum(max(0, nullDB - P.nullTarget));
    end

    hp = hpbw_fast(afn, ip, P.theta);
    if isnan(hp), hp = 180; end                           % beam cut by visible edge: treat as very wide
    bwPen = max(0, hp - P.maxHPBW);

    ptPen = max(0, abs(P.theta(ip) - P.theta0) - P.pointTol);

    J = psll + P.wNull*nullPen + P.wBW*bwPen + P.wPoint*ptPen;
    if nargout > 1
        info.psll = psll; info.hpbw = hp; info.nullDB = nullDB; info.peak = P.theta(ip);
        info.nullPen = nullPen; info.bwPen = bwPen; info.ptPen = ptPen;
    end
end

function hp = hpbw_fast(A, ip, theta)
% Half-power beamwidth on the optimisation grid (linear interpolation of the -3 dB crossings).
    thr = 1/sqrt(2);  M = numel(A);
    j = ip;  while j > 1 && A(j-1) >= thr, j = j - 1; end
    k = ip;  while k < M && A(k+1) >= thr, k = k + 1; end
    if j == 1 || k == M, hp = NaN; return; end
    tl = theta(j-1) + (thr - A(j-1))/(A(j) - A(j-1))*(theta(j) - theta(j-1));
    tr = theta(k)   + (A(k) - thr)/(A(k) - A(k+1))*(theta(k+1) - theta(k));
    hp = tr - tl;
end
