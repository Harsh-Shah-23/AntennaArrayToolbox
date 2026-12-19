function ev = array_evaluate(design, cfg, theta_deg)
% Pattern and metrics of a design (array-factor metrics, total-pattern metrics for non-isotropic elements, directivity,
% null depths at cfg.null.angles_deg). ev.dB is the normalised array factor in dB, ev.dB_total the total pattern.
% For multi-beam designs peak, HPBW and PSLL refer to the first beam and to the region outside all beams (ev.multibeam has all beams).
    if nargin < 3, theta_deg = -90:cfg.grid.dtheta_deg:90; end
    a = cfg.array;
    ev.theta = theta_deg;
    ev.metrics = analyze_array(design.w, design.pos, a.element, theta_deg, cfg.null.angles_deg);
    if strcmp(design.technique, 'multibeam')
        % peak / HPBW / PSLL of a multi-beam pattern refer to the individual beams, not to the global maximum
        mb = cfg.multibeam;
        single = analyze_array(synthesize_weights(mb.taper, cfg, mb.angles_deg(1)), design.pos, a.element, theta_deg, []);
        rb = multibeam_analyze(design.w, design.pos, mb.angles_deg, theta_deg, single.FNBW_deg);
        ev.multibeam = rb;
        ev.metrics.peak_deg = rb.peak_deg(1);  ev.metrics.HPBW_deg = rb.HPBW_deg(1);  ev.metrics.PSLL_dB = rb.PSLL_dB;
        ev.metrics.FNBW_deg = single.FNBW_deg;
    end
    ev.dB = pattern_dB(design.w, design.pos, a.element, theta_deg, false);
    ev.dB_total = pattern_dB(design.w, design.pos, a.element, theta_deg, true);
end
