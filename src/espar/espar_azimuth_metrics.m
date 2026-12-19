function m = espar_azimuth_metrics(phi_deg, U, null_deg)
% Beam metrics of a power pattern U(phi) sampled uniformly over 360 degrees (periodic in azimuth).
% The pattern is rotated so the main beam sits at the centre and the linear-array routine pattern_metrics is
% reused; nulls are reported in absolute azimuth.
    phi = phi_deg(:);  U = U(:);  n = numel(U);
    dphi = phi(2) - phi(1);
    [~, ip] = max(U);
    mid = floor(n/2) + 1;
    A = sqrt(circshift(U, mid - ip));
    A(mid) = A(mid) * (1 + 1e-9);                        % resolve ties between equal beams in favour of the centre
    rel = ((1:n).' - mid) * dphi;
    m0 = pattern_metrics(rel, A);
    m.peak_deg = wrap180(phi(ip) + m0.peak_deg);
    m.HPBW_deg = m0.HPBW_deg;  m.FNBW_deg = m0.FNBW_deg;
    m.PSLL_dB = m0.PSLL_dB;
    m.nullL_deg = wrap180(m.peak_deg + m0.nullL_deg);  m.nullR_deg = wrap180(m.peak_deg + m0.nullR_deg);
    back = mod(ip - 1 + round(180/dphi), n) + 1;
    m.FB_dB = 10*log10(U(ip) / max(U(back), eps*U(ip)));
    m.null_deg = null_deg(:).';
end

function a = wrap180(a)
    a = mod(a + 180, 360) - 180;
end
