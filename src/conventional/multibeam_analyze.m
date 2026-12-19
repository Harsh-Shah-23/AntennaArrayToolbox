function r = multibeam_analyze(w, d_lambda, angles_deg, theta_deg, FNBW_deg)
% Metrics of every beam of a multi-beam pattern (angles from broadside, degrees).
%   For beam b the search window is +-min(FNBW/2, half the distance to the nearest other beam) around its angle:
%   peak direction, level relative to the strongest beam [dB], local HPBW (-3 dB below the beam's own peak, NaN when the
%   window is cut), and the crossover level to the next beam (deepest valley between the two peaks, relative to the lower peak).
%   r.PSLL_dB is the highest lobe outside +-FNBW/2 of all beam peaks, relative to the strongest beam.
    A = abs(array_factor(w, d_lambda, theta_deg));  A = A / max(A);
    th = theta_deg(:).';  nb = numel(angles_deg);
    [ang, ord] = sort(angles_deg(:).');
    r.angles = ang;  r.peak_deg = zeros(1, nb);  r.level_dB = zeros(1, nb);  r.HPBW_deg = nan(1, nb);  r.crossover_dB = nan(1, max(nb-1, 0));
    for b = 1:nb
        gap = inf;
        if nb > 1, gap = min(abs(ang(b) - ang([1:b-1, b+1:nb]))); end
        hw = min(FNBW_deg/2, gap/2);
        idx = find(abs(th - ang(b)) <= hw);
        [pk, k] = max(A(idx));  ip = idx(k);
        r.peak_deg(b) = th(ip);  r.level_dB(b) = 20*log10(pk);
        thr = pk/sqrt(2);  j = ip;  q = ip;
        while j > idx(1) && A(j-1) >= thr, j = j - 1; end
        while q < idx(end) && A(q+1) >= thr, q = q + 1; end
        if j > idx(1) && q < idx(end)
            tl = th(j-1) + (thr - A(j-1))/(A(j) - A(j-1))*(th(j) - th(j-1));
            tr = th(q) + (A(q) - thr)/(A(q) - A(q+1))*(th(q+1) - th(q));
            r.HPBW_deg(b) = tr - tl;
        end
    end
    for b = 1:nb-1
        i1 = find(th >= r.peak_deg(b), 1);  i2 = find(th >= r.peak_deg(b+1), 1);
        valley = min(A(i1:i2));  lower = min(A(i1), A(i2));
        r.crossover_dB(b) = 20*log10(valley/lower);
    end
    mask = true(size(th));
    for b = 1:nb, mask = mask & abs(th - r.peak_deg(b)) > FNBW_deg/2; end
    if any(mask), r.PSLL_dB = 20*log10(max(A(mask))); else, r.PSLL_dB = -Inf; end
    r.order = ord;
end
