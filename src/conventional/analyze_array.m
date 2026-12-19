function m = analyze_array(w, d_lambda, element, theta_deg, null_deg)
% ANALYZE_ARRAY  Full performance report for an excitation vector.
%   Metrics of the normalised ARRAY FACTOR (m.PSLL_dB, m.HPBW_deg, m.FNBW_deg, m.peak_deg, ...),
%   metrics of the TOTAL pattern (element x AF) in m.total (same fields),
%   directivity D_dBi of the total pattern (exact closed form for isotropic elements,
%   numerical integration otherwise), and null depths [dB below the main-beam peak] at the
%   requested directions, evaluated EXACTLY (not interpolated from the grid).
    if nargin < 5, null_deg = []; end
    w = w(:);
    AF = array_factor(w, d_lambda, theta_deg);
    m = pattern_metrics(theta_deg, abs(AF));
    Ee = element_pattern(element, theta_deg);
    if strcmpi(element, 'isotropic')
        m.total = m;
        [m.D_lin, m.D_dBi] = directivity_isotropic(w, d_lambda);
    else
        m.total = pattern_metrics(theta_deg, abs(AF) .* Ee);
        [m.D_lin, m.D_dBi] = directivity_numeric(w, d_lambda, element);
    end
    m.null_deg = null_deg(:).';
    if isempty(null_deg)
        m.null_dB = [];
    else
        v = abs(array_factor(w, d_lambda, null_deg(:).')) / m.peak_mag;
        m.null_dB = 20*log10(max(v, 1e-12));          % floor at -240 dB
    end
    m.grating = grating_lobe_check(d_lambda, m.peak_deg);
end
