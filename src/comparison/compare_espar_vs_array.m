function C = compare_espar_vs_array(model, X, phi0_deg, array_cfg)
% Optional comparison of an ESPAR design with a conventional uniformly spaced linear array of the same number of
% elements and the same frequency. The two models stay separate:
%   * ESPAR: currents follow from the coupled impedance matrix, one RF port, N reactive loads.
%   * ULA  : independent complex excitations (conventional-array code of this project), ideal half-wave vertical
%            dipoles (sinusoidal current, no mutual coupling), N RF channels.
% The ULA lies along the y axis (broadside = +x); its azimuth pattern is AF(sin(phi)), so a beam steered to phi0 also
% appears at 180 - phi0 (front/back ambiguity). Directivity of both is the maximum of the 3-D pattern.
    if nargin < 4, array_cfg = validate_config(struct()); end
    N = model.geom.nPorts;
    array_cfg.array.N = N;
    d = array_cfg.array.d_lambda;
    phi = model.phi_deg;
    % --- ESPAR ---
    ra = espar_analyze(model, X, []);
    C.espar.pattern_dB = ra.pattern_dB.';  C.espar.analysis = ra;
    % --- conventional ULA, beam to phi0 mapped to broadside angle ---
    t0 = asind(sind(phi0_deg));
    w = synthesize_weights('uniform', array_cfg, t0);
    C.ula.uniform = ula_result(w, d, phi, t0, phi0_deg);
    w2 = synthesize_weights('chebyshev', array_cfg, t0);
    C.ula.chebyshev = ula_result(w2, d, phi, t0, phi0_deg);
    C.phi = phi;  C.N = N;
    C.table = {
        'RF channels / phase shifters',  '1 / 0 (6 tunable reactances)', sprintf('%d / %d', N, N-1);
        'Control variables',             sprintf('%d reactances', N-1),    sprintf('%d amplitudes + %d phases', N, N);
        'Aperture (largest dimension)',  sprintf('%.2f wavelengths', 2*model.geom.r/model.geom.lambda), sprintf('%.2f wavelengths', (N-1)*d);
        'Steering coverage (azimuth)',   '360 deg, single beam',           '+-90 deg, mirrored beam';
        'Excitation of elements',        'induced (mutual coupling)',      'independent'};
end

function r = ula_result(w, d, phi, t0, phi0)
    theta_b = asind(sind(phi));                                   % broadside angle seen by the array factor
    af = abs(array_factor(w, d, theta_b));
    r.pattern_dB = 20*log10(max(af / max(af), 1e-12)).';
    front = abs(mod(phi - phi0 + 180, 360) - 180) <= 90;         % the mirrored beam is excluded from beam metrics
    mt = espar_azimuth_metrics(phi, af.^2 .* front + 1e-24, []);
    r.peak_deg = mt.peak_deg;  r.HPBW_deg = mt.HPBW_deg;  r.PSLL_dB = mt.PSLL_dB;  r.FB_dB = NaN;
    r.w = w;  r.t0 = t0;
    % 3-D directivity of N parallel vertical half-wave dipoles on a line along y (no mutual coupling)
    [xq, wq] = gauss_legendre_nodes(60);  xq = 2*xq - 1;  wq = 2*wq;
    nph = 180;  ph = (0:nph-1)*2*pi/nph;
    [XQ, PH] = ndgrid(xq, ph);
    st = sqrt(1 - XQ.^2);
    Ed = cos(pi/2*XQ) ./ max(st, 1e-9);                           % half-wave dipole, cos(theta) = XQ
    N = numel(w);  pos = ((0:N-1).' - (N-1)/2) * d;
    AF = reshape(exp(1j*2*pi*(st(:) .* sin(PH(:))) * pos.') * w(:), size(XQ));
    U = abs(Ed .* AF).^2;
    P = sum(sum(U .* repmat(wq(:), 1, nph))) * (2*pi/nph);
    r.D_dBi = 10*log10(4*pi*max(U(:)) / P);
end
