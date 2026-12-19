function m = pattern_metrics(theta_deg, mag)
% PATTERN_METRICS  Beam metrics from a sampled magnitude pattern (angles from broadside, degrees).
%
%   peak_deg   main-beam direction (global maximum, parabolic refinement)
%   HPBW_deg   half-power (-3 dB) beamwidth by linear interpolation of the crossings (NaN if the
%              beam is cut by the visible-space edge)
%   nullL_deg, nullR_deg   first nulls on each side of the main beam (parabolic fit of |.|^2);
%              an edge sample counts as a null only if it is below -80 dB; otherwise NaN
%   FNBW_deg   first-null beamwidth = nullR - nullL (NaN if a null does not exist)
%   PSLL_dB    highest sidelobe relative to the main beam, searching OUTSIDE the first nulls
%              (-Inf when the pattern has no sidelobes, e.g. binomial array with d = lambda/2)
%   peak_mag   un-normalised maximum of the input
    theta = theta_deg(:);
    A = mag(:);
    M = numel(A);
    if M < 5 || any(~isfinite(A))
        error('pattern_metrics:input', 'Pattern must contain at least 5 finite samples.');
    end
    A = abs(A);
    amax = max(A);
    if ~(amax > 0)
        error('pattern_metrics:zero', 'Pattern is identically zero.');
    end
    m.peak_mag = amax;
    A = A / amax;
    [~, ip] = max(A);

    % ---- peak direction (parabolic refinement) ----
    m.peak_deg = theta(ip);
    if ip > 1 && ip < M
        den = A(ip-1) - 2*A(ip) + A(ip+1);
        if den < 0
            m.peak_deg = theta(ip) + 0.5*(A(ip-1) - A(ip+1))/den * (theta(ip+1) - theta(ip));
        end
    end

    % ---- first nulls: walk downhill from the peak ----
    % (A step upwards smaller than tol = 1e-9, i.e. -180 dB, is rounding noise, not a sidelobe.)
    tol = 1e-9;
    iL = ip;  while iL > 1 && A(iL-1) <= A(iL) + tol, iL = iL - 1; end
    iR = ip;  while iR < M && A(iR+1) <= A(iR) + tol, iR = iR + 1; end
    [m.nullL_deg, okL] = locate_null(theta, A, iL, M);
    [m.nullR_deg, okR] = locate_null(theta, A, iR, M);
    if okL && okR, m.FNBW_deg = m.nullR_deg - m.nullL_deg; else, m.FNBW_deg = NaN; end

    % ---- sidelobes ----
    sidx = [1:iL-1, iR+1:M];
    if isempty(sidx)
        m.PSLL_dB = -Inf; m.PSLL_deg = NaN; m.hasSidelobes = false;
    else
        [sv, k] = max(A(sidx));
        m.PSLL_dB = 20*log10(max(sv, 1e-12));
        m.PSLL_deg = theta(sidx(k));
        m.hasSidelobes = true;
    end

    % ---- half-power beamwidth ----
    thr = 1/sqrt(2);
    j = ip;  while j > 1 && A(j-1) >= thr, j = j - 1; end
    k = ip;  while k < M && A(k+1) >= thr, k = k + 1; end
    if j == 1 || k == M
        m.HPBW_deg = NaN;
    else
        tl = theta(j-1) + (thr - A(j-1)) / (A(j) - A(j-1)) * (theta(j) - theta(j-1));
        tr = theta(k)   + (A(k) - thr)   / (A(k) - A(k+1)) * (theta(k+1) - theta(k));
        m.HPBW_deg = tr - tl;
    end
end

function [t, ok] = locate_null(theta, A, i, M)
    ok = true;
    if i == 1 || i == M
        if A(i) < 1e-4, t = theta(i); else, t = NaN; ok = false; end
        return;
    end
    y1 = A(i-1)^2; y2 = A(i)^2; y3 = A(i+1)^2;
    den = y1 - 2*y2 + y3;
    t = theta(i);
    if den > 0
        t = theta(i) + 0.5*(y1 - y3)/den * (theta(i+1) - theta(i));
    end
end
