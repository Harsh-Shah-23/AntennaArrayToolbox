function ok = run_validation_tests(quick)
% RUN_VALIDATION_TESTS  Self-checking validation suite for the ULA project.
%   ok = run_validation_tests()        full suite (about 1 minute)
%   ok = run_validation_tests(true)    skips the evolutionary-optimiser tests
%   Every test compares the code against an INDEPENDENT analytical result (closed-form array
%   factor, exact first-null formula, Pascal triangle, 3-element Dolph-Chebyshev, ...).
    if nargin < 1, quick = false; end
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here, '..'));  setup_paths('conventional');
    warning('off', 'run_project:grating');
    T = struct('n', 0, 'fail', 0);
    fprintf('\n=============== VALIDATION TESTS ===============\n');
    T = test_uniform_af(T);
    T = test_uniform_metrics(T);
    T = test_binomial(T);
    T = test_chebyshev(T);
    T = test_taylor(T);
    T = test_steering(T);
    T = test_nulls(T);
    T = test_directivity(T);
    T = test_elements(T);
    T = test_edge_cases(T);
    T = test_input_validation(T);
    T = test_custom_excitation(T);
    T = test_multibeam(T);
    T = test_nonuniform_geometry(T);
    T = test_design_tools(T);
    if ~quick, T = test_optimisers(T);  T = test_spacing_optimisation(T); end
    fprintf('================================================\n');
    fprintf('%d checks, %d failed -> %s\n\n', T.n, T.fail, ternary(T.fail == 0, 'ALL PASSED', 'FAILURES PRESENT'));
    ok = (T.fail == 0);
end

% ---------------------------------------------------------------------------------------------
function T = chk(T, name, cond, detail)
    T.n = T.n + 1;
    if ~cond, T.fail = T.fail + 1; end
    fprintf('[%s] %-62s %s\n', ternary(cond, 'PASS', 'FAIL'), name, detail);
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end

function cfg = cfgN(N, d)
    cfg = validate_config(struct('array', struct('N', N, 'd_lambda', d), 'synth', struct('taylor_nbar', min(6, N-1))));
end

% ---------------------------------------------------------------------------------------------
function T = test_uniform_af(T)
    th = -90:0.05:90;
    cases = [16 0.5 0; 7 0.7 25; 10 0.4 -50; 5 0.5 10];
    err = 0;
    for c = 1:size(cases, 1)
        N = cases(c, 1); d = cases(c, 2); t0 = cases(c, 3);
        cfg = cfgN(N, d);
        w = synthesize_weights('uniform', cfg, t0);
        AF = array_factor(w, d, th);
        psi = 2*pi*d*(sind(th) - sind(t0));
        an = sin(N*psi/2) ./ sin(psi/2);                       % closed form, real for a centred array
        sing = abs(sin(psi/2)) < 1e-9;
        an(sing) = N * round(cos(psi(sing)/2));                % limit value at psi = 2*pi*k
        err = max(err, max(abs(AF - an)) / N);
    end
    T = chk(T, 'Uniform AF equals sin(N psi/2)/sin(psi/2) (4 configurations)', err < 1e-10, sprintf('max err %.1e', err));
end

function T = test_uniform_metrics(T)
    N = 16; d = 0.5; th = -90:0.01:90;
    cfg = cfgN(N, d);  w = synthesize_weights('uniform', cfg, 0);
    m = analyze_array(w, d, 'isotropic', th, []);
    fn_exact = 2*asind(1/(N*d));
    T = chk(T, 'Uniform FNBW = 2 asin(lambda/(N d))', abs(m.FNBW_deg - fn_exact) < 0.01, sprintf('%.4f vs %.4f deg', m.FNBW_deg, fn_exact));
    f = @(t) abs(sin(N*pi*d*sind(t)) ./ (N*sin(pi*d*sind(t)))) - 1/sqrt(2);
    hp_exact = 2 * fzero(f, [0.1 5]);
    T = chk(T, 'Uniform HPBW equals root of |AF|=1/sqrt(2)', abs(m.HPBW_deg - hp_exact) < 0.005, sprintf('%.4f vs %.4f deg', m.HPBW_deg, hp_exact));
    psi = linspace(2*pi/N*1.0001, 4*pi/N, 200001);
    sl_exact = 20*log10(max(abs(sin(N*psi/2) ./ (N*sin(psi/2)))));
    T = chk(T, 'Uniform PSLL equals first-sidelobe maximum (about -13.15 dB)', abs(m.PSLL_dB - sl_exact) < 0.01, sprintf('%.3f vs %.3f dB', m.PSLL_dB, sl_exact));
    T = chk(T, 'Main-beam direction at broadside', abs(m.peak_deg) < 1e-6, sprintf('%.2e deg', m.peak_deg));
end

function T = test_binomial(T)
    th = -90:0.05:90;  N = 8;  d = 0.5;
    a = weights_binomial(N);
    T = chk(T, 'Binomial weights are Pascal row C(7,n)', max(abs(a - (arrayfun(@(k) nchoosek(N-1, k), 0:N-1).') / 35)) < 1e-14, '');
    cfg = cfgN(N, d);
    w = synthesize_weights('binomial', cfg, 0);
    AF = abs(array_factor(w, d, th));  AF = AF / max(AF);
    an = abs(cosd(90*sind(th))).^(N-1);
    T = chk(T, 'Binomial (d=lambda/2) AF equals cos^(N-1)(pi/2 sin theta)', max(abs(AF - an)) < 1e-12, sprintf('max err %.1e', max(abs(AF - an))));
    m = analyze_array(w, d, 'isotropic', th, []);
    T = chk(T, 'Binomial has no sidelobes (PSLL = -Inf)', isinf(m.PSLL_dB) && ~m.hasSidelobes, '');
end

function T = test_chebyshev(T)
    th = -90:0.01:90;  worst = 0;  ripple = 0;
    for c = [8 20; 10 30; 16 30; 17 40; 12 25]'
        N = c(1); S = c(2); d = 0.5;
        cfg = cfgN(N, d);  cfg.synth.cheb_SLL_dB = S;
        w = synthesize_weights('chebyshev', cfg, 0);
        m = analyze_array(w, d, 'isotropic', th, []);
        worst = max(worst, abs(m.PSLL_dB + S));
        A = abs(array_factor(w, d, th));  A = 20*log10(A / max(A));
        pk = find(A(2:end-1) > A(1:end-2) & A(2:end-1) > A(3:end)) + 1;
        pk = pk(abs(th(pk)) > m.FNBW_deg/2 + 0.2 & abs(th(pk)) < 89.9);  % interior sidelobe peaks
        ripple = max(ripple, max(abs(A(pk) + S)));
    end
    T = chk(T, 'Dolph-Chebyshev PSLL equals design level (5 designs)', worst < 0.01, sprintf('max dev %.4f dB', worst));
    T = chk(T, 'Dolph-Chebyshev sidelobes are equal-ripple', ripple < 0.01, sprintf('max ripple dev %.4f dB', ripple));
    a = weights_chebyshev(3, 20);                                   % closed form: [1, 2(R-1)/(R+1), 1]/max
    ref = [1 2*(10-1)/(10+1) 1]';  ref = ref / max(ref);
    T = chk(T, '3-element Dolph-Chebyshev matches closed form', max(abs(a - ref)) < 1e-12, sprintf('%s', mat2str(a.', 5)));
    a2 = weights_chebyshev(2, 25);
    T = chk(T, 'N = 2 Chebyshev degenerates to equal weights', max(abs(a2 - 1)) < 1e-12, '');
    a = weights_chebyshev(15, 35);
    T = chk(T, 'Chebyshev weights symmetric and positive', max(abs(a - flipud(a))) < 1e-12 && all(a > 0), '');
end

function T = test_taylor(T)
    th = -90:0.02:90;  N = 20;  d = 0.5;  dev = 0;
    for S = [25 30 35]
        cfg = cfgN(N, d);  cfg.synth.taylor_SLL_dB = S;  cfg.synth.taylor_nbar = 6;
        w = synthesize_weights('taylor', cfg, 0);
        m = analyze_array(w, d, 'isotropic', th, []);
        dev = max(dev, abs(m.PSLL_dB + S));
    end
    T = chk(T, 'Taylor PSLL within 1 dB of design (discrete-sampling approximation)', dev < 1.0, sprintf('max dev %.2f dB', dev));
    a = weights_taylor(N, 30, 6);
    T = chk(T, 'Taylor weights symmetric, positive, tapered', max(abs(a - flipud(a))) < 1e-12 && all(a > 0) && a(1) < 0.5, '');
    cfg = cfgN(N, d);  wc = synthesize_weights('chebyshev', cfg, 0);  wt = synthesize_weights('taylor', cfg, 0);
    mc = analyze_array(wc, d, 'isotropic', th, []);  mt = analyze_array(wt, d, 'isotropic', th, []);
    T = chk(T, 'Taylor beamwidth close to Chebyshev (same SLL)', abs(mt.HPBW_deg - mc.HPBW_deg) < 0.5, sprintf('%.2f vs %.2f deg', mt.HPBW_deg, mc.HPBW_deg));
end

function T = test_steering(T)
    N = 16;  d = 0.5;  th = -90:0.01:90;  cfg = cfgN(N, d);
    perr = 0;  prog = 0;  prod_ = [];
    for t0 = [-60 -25 0 10 45 80]
        w = synthesize_weights('uniform', cfg, t0);
        m = analyze_array(w, d, 'isotropic', th, []);
        perr = max(perr, abs(m.peak_deg - t0));
        beta = angle(w(2:end) ./ w(1:end-1));                         % progressive phase
        prog = max(prog, max(abs(angle(exp(1j*(beta + 2*pi*d*sind(t0)))))));
        if abs(t0) <= 45, prod_(end+1) = m.HPBW_deg * cosd(t0); end   %#ok<AGROW>
    end
    T = chk(T, 'Steered main beam points at requested angle (6 angles)', perr < 0.02, sprintf('max err %.4f deg', perr));
    T = chk(T, 'Progressive phase = -2 pi d sin(theta0)', prog < 1e-12, sprintf('max err %.1e rad', prog));
    T = chk(T, 'HPBW*cos(theta0) approx constant up to 45 deg', (max(prod_) - min(prod_)) / mean(prod_) < 0.03, sprintf('spread %.2f %%', 100*(max(prod_)-min(prod_))/mean(prod_)));
    wp = synthesize_weights('chebyshev', cfg, 30);  wm = synthesize_weights('chebyshev', cfg, -30);
    thm = -90:0.5:90;
    e = max(abs(abs(array_factor(wp, d, thm)) - abs(array_factor(wm, d, -thm))));
    T = chk(T, 'Mirror symmetry: pattern(+t0)(theta) = pattern(-t0)(-theta)', e < 1e-10, sprintf('max err %.1e', e));
    % beam squint: sin(theta_pk) = sin(theta0) * f0/f
    w = synthesize_weights('uniform', cfg, 40);
    mk = pattern_metrics(th, abs(array_factor(w, d*1.1, th)));
    T = chk(T, 'Beam squint follows sin(theta_pk) = sin(theta0)/(f/f0)', abs(mk.peak_deg - asind(sind(40)/1.1)) < 0.02, sprintf('%.3f vs %.3f deg', mk.peak_deg, asind(sind(40)/1.1)));
end

function T = test_nulls(T)
    N = 16; d = 0.5; th = -90:0.01:90;  cfg = cfgN(N, d);
    nd = [-40 30 55];
    w0 = synthesize_weights('chebyshev', cfg, 10);
    [w1, info] = null_steering(w0, d, nd, 10);
    m0 = analyze_array(w0, d, 'isotropic', th, nd);
    m1 = analyze_array(w1, d, 'isotropic', th, nd);
    T = chk(T, 'Nulls placed exactly (depth < -150 dB at 3 angles)', all(m1.null_dB < -150), mat2str(round(m1.null_dB), 4));
    T = chk(T, 'Main beam preserved (shift < 0.2 deg, D loss < 0.5 dB)', abs(m1.peak_deg - 10) < 0.2 && (m0.D_dBi - m1.D_dBi) < 0.5, ...
            sprintf('shift %.3f deg, dD %.3f dB', m1.peak_deg - 10, m0.D_dBi - m1.D_dBi));
    % the AF evaluated independently at the null directions
    af = abs(array_factor(w1, d, nd)) / m1.peak_mag;
    T = chk(T, 'Independent AF evaluation at null directions', max(af) < 1e-8, sprintf('%.1e', max(af)));
    T = chk(T, 'Null-steered excitation remains close to reference (min-norm)', norm(w1 - w0)/norm(w0) < 0.2, sprintf('%.3f', norm(w1-w0)/norm(w0)));
    e1 = false; try, null_steering(w0, d, linspace(-60, 60, N-1), 10); catch, e1 = true; end
    e2 = false; try, null_steering(w0, d, [20 20], 10); catch, e2 = true; end
    e3 = false; try, null_steering(w0, d, [95], 10); catch, e3 = true; end
    T = chk(T, 'Invalid nulls rejected (too many / duplicate / outside visible space)', e1 && e2 && e3, '');
end

function T = test_directivity(T)
    for N = [8 16 17]
        w = synthesize_weights('uniform', cfgN(N, 0.5), 0);
        [D, ~] = directivity_isotropic(w, 0.5);
        T = chk(T, sprintf('Uniform N=%d, d=lambda/2: D = N', N), abs(D - N)/N < 1e-6, sprintf('D = %.6f', D));
    end
    w = synthesize_weights('uniform', cfgN(12, 0.5), 50);
    D = directivity_isotropic(w, 0.5);
    T = chk(T, 'Steered uniform array (d=lambda/2): D = N at any angle', abs(D - 12)/12 < 1e-6, sprintf('D = %.6f', D));
    rand('state', 7);  randn('state', 7);                                   %#ok<RAND>
    wr = (rand(10, 1) + 0.2) .* exp(1j*2*pi*rand(10, 1));
    D1 = directivity_isotropic(wr, 0.7);  D2 = directivity_numeric(wr, 0.7, 'isotropic');
    T = chk(T, 'Closed-form directivity = numerical integration (random weights, d=0.7)', abs(D1 - D2)/D1 < 1e-4, sprintf('%.5f vs %.5f', D1, D2));
    % independent brute-force spherical integral, 4 pi |AF|max^2 / int |AF|^2 sin(psi) dpsi dphi
    psi = linspace(0, pi, 200001);  A = abs(array_factor(wr, 0.7, asind(cos(psi))));
    D3 = 4*pi*max(A)^2 / (2*pi*trapz(psi, A.^2 .* sin(psi)));
    T = chk(T, 'Closed-form directivity = spherical (psi, phi) integral', abs(D1 - D3)/D1 < 1e-4, sprintf('%.5f vs %.5f', D1, D3));
end

function T = test_elements(T)
    th = -90:0.05:90;  N = 12;  d = 0.5;  cfg = cfgN(N, d);
    w = synthesize_weights('chebyshev', cfg, 0);
    E = total_pattern(w, d, 'dipole', th);
    T = chk(T, 'Total pattern = element pattern x array factor', max(abs(E - element_pattern('dipole', th).*array_factor(w, d, th))) < 1e-14, '');
    ee = element_pattern('dipole', [0 90 -90]);
    T = chk(T, 'Collinear dipole pattern: 1 at broadside, 0 along axis', abs(ee(1) - 1) < 1e-14 && all(ee(2:3) == 0), '');
    mi = analyze_array(w, d, 'isotropic', th, []);  md = analyze_array(w, d, 'dipole', th, []);
    T = chk(T, 'AF metrics independent of element, total pattern differs', abs(mi.PSLL_dB - md.PSLL_dB) < 1e-9 && abs(md.total.PSLL_dB - mi.PSLL_dB) > 0.3, ...
            sprintf('AF %.2f dB, total %.2f dB', md.PSLL_dB, md.total.PSLL_dB));
    T = chk(T, 'Dipole directivity exceeds isotropic-element directivity', md.D_dBi > mi.D_dBi, sprintf('%.2f vs %.2f dBi', md.D_dBi, mi.D_dBi));
end

function T = test_edge_cases(T)
    th = -90:0.05:90;  ok = true;
    try
        m = analyze_array([1; 1], 0.5, 'isotropic', th, []);              % N = 2: no sidelobes
        ok = ok && isinf(m.PSLL_dB) && abs(m.D_dBi - 10*log10(2)) < 1e-6;
        m = analyze_array(ones(3, 1), 0.5, 'isotropic', th, []);          % odd N
        ok = ok && isfinite(m.PSLL_dB);
        w = synthesize_weights('uniform', cfgN(8, 0.4), 90);              % endfire steering (d < lambda/2: no grating lobe)
        m = analyze_array(w, 0.4, 'isotropic', th, []);
        ok = ok && abs(m.peak_deg - 90) < 1e-6 && isnan(m.HPBW_deg);      % beam cut by visible-space edge
        m = analyze_array(ones(8, 1), 2.0, 'isotropic', th, []);          % d = 2 lambda: grating lobes
        ok = ok && m.grating && m.PSLL_dB > -1;
        ok = ok && ~grating_lobe_check(0.5, 0) && grating_lobe_check(0.7, 30) && grating_lobe_check(0.5, 90);
    catch err
        ok = false;  fprintf('   %s\n', err.message);
    end
    T = chk(T, 'Edge cases: N=2, odd N, endfire, grating lobes', ok, '');
    e = false; try, pattern_metrics(th, zeros(size(th))); catch, e = true; end
    T = chk(T, 'All-zero pattern is rejected', e, '');
end

function T = test_input_validation(T)
    bad = {struct('array', struct('N', 1)), struct('array', struct('N', 4.5)), struct('array', struct('d_lambda', -0.5)), ...
           struct('array', struct('steer_deg', 95)), struct('array', struct('element', 'patch')), ...
           struct('null', struct('angles_deg', [10 10])), struct('null', struct('angles_deg', 1:20)), ...
           struct('opt', struct('seed', -3)), struct('synth', struct('taylor_nbar', 40)), struct('opt', struct('maxFNBW_deg', 200))};
    n = 0;
    for i = 1:numel(bad)
        try, validate_config(bad{i}); catch, n = n + 1; end
    end
    T = chk(T, sprintf('validate_config rejects invalid inputs (%d/%d)', n, numel(bad)), n == numel(bad), '');
    c = validate_config(struct());
    T = chk(T, 'validate_config accepts defaults', isstruct(c) && c.array.N == 16, '');
end

function T = test_optimisers(T)
    fprintf('--- evolutionary optimisers (this takes a few seconds per run) ---\n');
    cfg = validate_config(struct());  th = -90:0.05:90;  d = cfg.array.d_lambda;
    % ---- scenario A: PSLL only -----------------------------------------------------------------
    cA = cfg;  cA.null.angles_deg = [];  cA.opt.optimizePhase = false;  cA.opt.symmetricAmplitude = true;  cA.opt.warmStart = false;
    P = build_problem(cA);  f = @(x) cost_function(x, P);
    r1 = optimize_pso(f, P.lb, P.ub, cA.opt.pso, 1);   r1b = optimize_pso(f, P.lb, P.ub, cA.opt.pso, 1);
    r2 = optimize_ga(f, P.lb, P.ub, cA.opt.ga, 1);     r2b = optimize_ga(f, P.lb, P.ub, cA.opt.ga, 1);
    r3 = optimize_pso(f, P.lb, P.ub, cA.opt.pso, 2);
    T = chk(T, 'PSO reproducible: same seed -> identical result', isequal(r1.x, r1b.x) && isequal(r1.history, r1b.history), '');
    T = chk(T, 'GA reproducible: same seed -> identical result', isequal(r2.x, r2b.x) && isequal(r2.history, r2b.history), '');
    T = chk(T, 'Different seed -> different trajectory', ~isequal(r1.history, r3.history), '');
    T = chk(T, 'PSO best-so-far is non-increasing', all(diff(r1.history) <= 0), '');
    T = chk(T, 'GA best-so-far is non-increasing (elitism)', all(diff(r2.history) <= 0), '');
    T = chk(T, 'PSO converges (>= 8 dB below initial best)', r1.history(1) - r1.history(end) > 8, sprintf('%.1f -> %.1f dB', r1.history(1), r1.history(end)));
    T = chk(T, 'GA converges (>= 8 dB below initial best)', r2.history(1) - r2.history(end) > 8, sprintf('%.1f -> %.1f dB', r2.history(1), r2.history(end)));
    for k = 1:2
        r = {r1, r2};  r = r{k};  nm = {'PSO', 'GA'};
        w = x_to_weights(r.x, P);  m = analyze_array(w, d, 'isotropic', th, []);
        T = chk(T, sprintf('%s A: PSLL <= -29 dB with HPBW/pointing constraints', nm{k}), m.PSLL_dB < -29 && m.HPBW_deg <= cA.opt.maxHPBW_deg + 0.05 && abs(m.peak_deg) <= cA.opt.pointTol_deg, ...
                sprintf('PSLL %.2f dB, HPBW %.2f deg, peak %.2f deg', m.PSLL_dB, m.HPBW_deg, m.peak_deg));
        T = chk(T, sprintf('%s A: cost on coarse grid matches fine-grid PSLL (+-0.5 dB)', nm{k}), abs(r.J - m.PSLL_dB) < 0.5, sprintf('%.2f vs %.2f dB', r.J, m.PSLL_dB));
    end
    % ---- scenario B: nulls + phases (user configuration), steered beam --------------------------------------
    cB = cfg;  cB.array.steer_deg = 15;  cB.null.angles_deg = [-40 40];
    P = build_problem(cB);  f = @(x) cost_function(x, P);
    wC = synthesize_weights('chebyshev', cB, 15);  wB = null_steering(wC, d, cB.null.angles_deg, 15);
    po = cB.opt.pso;  po.initial = weights_to_x(wB, P);  go = cB.opt.ga;  go.initial = po.initial;
    rp = optimize_pso(f, P.lb, P.ub, po, 3);  rg = optimize_ga(f, P.lb, P.ub, go, 3);
    J0 = cost_function(weights_to_x(wB, P), P);
    for k = 1:2
        r = {rp, rg};  r = r{k};  nm = {'PSO', 'GA'};
        w = x_to_weights(r.x, P);  m = analyze_array(w, d, 'isotropic', th, cB.null.angles_deg);
        T = chk(T, sprintf('%s B: not worse than warm start (J %.2f -> %.2f dB)', nm{k}, J0, r.J), r.J <= J0 + 1e-9, '');
        T = chk(T, sprintf('%s B: nulls <= -60 dB, beam at 15 deg, HPBW ok', nm{k}), all(m.null_dB <= -60) && abs(m.peak_deg - 15) <= 1.0 && m.HPBW_deg <= cB.opt.maxHPBW_deg + 0.05, ...
                sprintf('nulls %s dB, peak %.2f deg, HPBW %.2f deg, PSLL %.2f dB', mat2str(round(m.null_dB)), m.peak_deg, m.HPBW_deg, m.PSLL_dB));
    end
    % weights <-> decision vector round trip
    cC = cfg;  cC.opt.symmetricAmplitude = false;  Pc = build_problem(cC);
    w1 = synthesize_weights('taylor', cC, 0);  w2 = x_to_weights(weights_to_x(w1, Pc), Pc);
    T = chk(T, 'weights_to_x / x_to_weights round trip', norm(w2*(w1(1)/w2(1)) - w1) < 1e-12, '');
end

function T = test_custom_excitation(T)
    N = 16;  d = 0.5;  th = -90:0.01:90;
    cfg = cfgN(N, d);
    cfg.synth.custom_amp = ones(1, N);
    cfg.synth.custom_phase_deg = -360*d*sind(20)*((0:N-1) - (N-1)/2);
    w = synthesize_weights('custom', cfg);
    m = analyze_array(w, d, 'isotropic', th, []);
    T = chk(T, 'Custom excitation: linear phase gradient steers the beam to 20 deg', abs(m.peak_deg - 20) < 0.02, sprintf('%.3f deg', m.peak_deg));
    cfg.synth.custom_amp = weights_chebyshev(N, 30);  cfg.synth.custom_phase_deg = zeros(1, N);
    wc = synthesize_weights('custom', cfg);  mc = analyze_array(wc, d, 'isotropic', th, []);
    T = chk(T, 'Custom excitation equal to Chebyshev amplitudes reproduces -30 dB PSLL', abs(mc.PSLL_dB + 30) < 0.01, sprintf('%.3f dB', mc.PSLL_dB));
    bad = {struct('synth', struct('custom_amp', ones(1, 5))), struct('synth', struct('custom_phase_deg', zeros(1, 3)))};
    n = 0;
    for i = 1:numel(bad), try, validate_config(bad{i}); catch, n = n + 1; end, end
    e1 = false;  try, c = cfg;  c.synth.custom_amp = -ones(1, N);  custom_weights(c); catch, e1 = true; end
    e2 = false;  try, c = cfg;  c.synth.custom_amp = zeros(1, N);  custom_weights(c); catch, e2 = true; end
    T = chk(T, 'Custom excitation: wrong sizes, negative and all-zero amplitudes rejected', n == 2 && e1 && e2, '');
end

function T = test_multibeam(T)
    N = 16;  d = 0.5;  th = -90:0.01:90;  cfg = cfgN(N, d);
    [w, parts] = multibeam_weights(cfg, [-25 25], 'chebyshev');
    m1 = analyze_array(parts(:, 1), d, 'isotropic', th, []);  mm = analyze_array(w, d, 'isotropic', th, []);
    r = multibeam_analyze(w, d, [-25 25], th, m1.FNBW_deg);
    T = chk(T, 'Multi-beam: both peaks within 0.5 deg of the requested directions', max(abs(r.peak_deg - [-25 25])) < 0.5, mat2str(round(r.peak_deg*100)/100));
    T = chk(T, 'Multi-beam: total excitation power equals that of one beam', abs(sum(abs(w).^2) - sum(abs(parts(:, 1)).^2)) < 1e-12, '');
    T = chk(T, 'Multi-beam of 2 beams: directivity about 10 log10(2) = 3 dB below a single beam (2.5 .. 3.5 dB)', m1.D_dBi - mm.D_dBi > 2.5 && m1.D_dBi - mm.D_dBi < 3.5, sprintf('%.2f dB', m1.D_dBi - mm.D_dBi));
    T = chk(T, 'Multi-beam: symmetric beams have equal levels', abs(r.level_dB(1) - r.level_dB(2)) < 1e-6, '');
    [w2, ~] = multibeam_weights(cfg, [-25 25], 'chebyshev', [1 0.5]);
    r2 = multibeam_analyze(w2, d, [-25 25], th, m1.FNBW_deg);
    T = chk(T, 'Multi-beam: relative beam amplitude 0.5 gives a level 6 dB lower (+-0.5 dB)', abs((r2.level_dB(1) - r2.level_dB(2)) - 20*log10(0.5)) < 0.5 || abs((r2.level_dB(2) - r2.level_dB(1)) - 20*log10(0.5)) < 0.5, sprintf('%.2f dB', r2.level_dB(2) - r2.level_dB(1)));
    [w3, ~] = multibeam_weights(cfg, [-3 3], 'chebyshev');
    r3 = multibeam_analyze(w3, d, [-3 3], th, m1.FNBW_deg);
    T = chk(T, 'Pattern interaction: beams 6 deg apart (< HPBW) merge, crossover valley shallower than 3 dB', r3.crossover_dB > -3, sprintf('crossover %.2f dB', r3.crossover_dB));
    T = chk(T, 'Multi-beam: PSLL outside the beams is worse than that of the single Chebyshev beam', r.PSLL_dB > m1.PSLL_dB, sprintf('%.2f vs %.2f dB', r.PSLL_dB, m1.PSLL_dB));
end

function T = test_nonuniform_geometry(T)
    rand('state', 11);  N = 9;  th = -90:0.1:90;                          %#ok<RAND>
    pos = cumsum(0.4 + 0.3*rand(N, 1));  pos = pos - mean(pos);
    w = (rand(N, 1) + 0.3) .* exp(1j*2*pi*rand(N, 1));
    af = array_factor(w, pos, th);
    brute = zeros(size(th));
    for n = 1:N, brute = brute + w(n) * exp(1j*2*pi*pos(n)*sind(th)); end
    T = chk(T, 'Non-uniform positions: array factor equals explicit sum', max(abs(af - brute)) < 1e-12, '');
    D1 = directivity_isotropic(w, pos);  D2 = directivity_numeric(w, pos, 'isotropic');
    T = chk(T, 'Non-uniform positions: closed-form directivity = numerical integration', abs(D1 - D2)/D1 < 1e-4, sprintf('%.4f vs %.4f', D1, D2));
    e = false;  try, element_positions(5, [0 1 2]); catch, e = true; end
    T = chk(T, 'Position vector of wrong length rejected', e, '');
    T = chk(T, 'Uniform array unchanged by the generalisation', max(abs(element_positions(6, 0.5) - ((0:5).' - 2.5)*0.5)) < 1e-15, '');
end

function T = test_design_tools(T)
    cfg = validate_config(struct());  th = -90:0.05:90;
    d1 = array_build_design(cfg, 'chebyshev');
    T = chk(T, 'array_build_design reproduces synthesize_weights', max(abs(d1.w - synthesize_weights('chebyshev', cfg, 0))) == 0, '');
    d2 = array_apply_nulls(d1, cfg);  ev = array_evaluate(d2, cfg);
    T = chk(T, 'array_apply_nulls: all nulls below -150 dB', all(ev.metrics.null_dB < -150), mat2str(round(ev.metrics.null_dB)));
    c2 = cfg;  c2.synth.custom_amp = ones(1, 16);  c2.synth.custom_phase_deg = zeros(1, 16);
    C = array_compare_techniques(c2);
    T = chk(T, 'Technique comparison lists 4 conventional + custom + multi-beam', numel(C.names) == 6 && isequal(numel(C.eval), 6), strjoin(C.names, ' | '));
    k = find(strcmp(cellfun(@(x) x.technique, C.designs, 'UniformOutput', false), 'multibeam'));
    T = chk(T, 'Multi-beam evaluation reports beam-wise PSLL (not 0 dB from the second beam)', C.eval{k}.metrics.PSLL_dB < -15 && isfield(C.eval{k}, 'multibeam'), sprintf('%.1f dB', C.eval{k}.metrics.PSLL_dB));
    dd = tempname();  array_export_results(dd, d1, array_evaluate(d1, cfg), 'cheb');
    t = fileread(fullfile(dd, 'cheb_excitation.csv'));
    T = chk(T, 'Export writes excitation table with one row per element', numel(strfind(t, sprintf('\n'))) == 17, '');
    rmdir(dd, 's');
    e = false;  try, array_build_design(cfg, 'foo'); catch, e = true; end
    T = chk(T, 'Unknown technique rejected', e, '');
    bad = {struct('multibeam', struct('angles_deg', [95])), struct('multibeam', struct('angles_deg', [10 20], 'weights', [1])), ...
           struct('opt', struct('spacingMode', 'foo')), struct('opt', struct('dMin_lambda', 0.9, 'dMax_lambda', 0.3)), struct('opt', struct('targetPSLL_dB', 5))};
    n = 0;
    for i = 1:numel(bad), try, validate_config(bad{i}); catch, n = n + 1; end, end
    T = chk(T, sprintf('New configuration fields validated (%d/%d invalid inputs rejected)', n, numel(bad)), n == numel(bad), '');
end

function T = test_spacing_optimisation(T)
    fprintf('--- spacing as an optimisation variable ---\n');
    base = struct('array', struct('N', 10), 'synth', struct('taylor_nbar', 5), 'null', struct('angles_deg', 40), ...
                  'opt', struct('maxFNBW_deg', 30, 'maxHPBW_deg', 14, 'optimizePhase', true, 'dMin_lambda', 0.35, 'dMax_lambda', 0.8));
    th = -90:0.05:90;
    for mode = {'uniform', 'nonuniform'}
        cfg = validate_config(base);  cfg.opt.spacingMode = mode{1};
        P = build_problem(cfg);  f = @(x) cost_function(x, P);
        po = cfg.opt.pso;
        r = optimize_pso(f, P.lb, P.ub, po, 2);  r2 = optimize_pso(f, P.lb, P.ub, po, 2);
        g = optimize_ga(f, P.lb, P.ub, cfg.opt.ga, 2);
        for q = {r, g}
            [w, pos] = x_to_design(q{1}.x, P);  sp = diff(pos);
            m = analyze_array(w, pos, 'isotropic', th, cfg.null.angles_deg);
            nm = ternary(isequal(q{1}, r), 'PSO', 'GA');
            T = chk(T, sprintf('%s, %s spacing: spacings within [dMin, dMax] (minimum-spacing constraint)', nm, mode{1}), min(sp) >= 0.35 - 1e-12 && max(sp) <= 0.8 + 1e-12, sprintf('%.3f .. %.3f lambda', min(sp), max(sp)));
            % the constraints are evaluated on the coarse optimiser grid, so the fine-grid pointing error may exceed the tolerance by one grid step
            T = chk(T, sprintf('%s, %s spacing: HPBW, pointing and null constraints kept', nm, mode{1}), m.HPBW_deg <= 14 + 0.1 && abs(m.peak_deg) <= cfg.opt.pointTol_deg + cfg.opt.dtheta_deg && m.null_dB <= -55, sprintf('HPBW %.2f, peak %.2f, null %.0f dB, PSLL %.1f dB', m.HPBW_deg, m.peak_deg, m.null_dB, m.PSLL_dB));
        end
        T = chk(T, sprintf('%s spacing: PSO reproducible with the same seed', mode{1}), isequal(r.x, r2.x), '');
        T = chk(T, sprintf('%s spacing: convergence history non-increasing', mode{1}), all(diff(r.history) <= 0), sprintf('%.1f -> %.1f dB', r.history(1), r.history(end)));
    end
    cfg = validate_config(base);  cfg.opt.targetPSLL_dB = -25;  cfg.null.angles_deg = [];  cfg.opt.optimizePhase = false;
    P = build_problem(cfg);  r = optimize_pso(@(x) cost_function(x, P), P.lb, P.ub, cfg.opt.pso, 1);
    m = analyze_array(x_to_weights(r.x, P), 0.5, 'isotropic', th, []);
    T = chk(T, 'Desired PSLL target -25 dB is met', m.PSLL_dB <= -25, sprintf('%.2f dB', m.PSLL_dB));
    cfgf = validate_config(base);  cfgf.null.angles_deg = [];  Pf = build_problem(cfgf);
    T = chk(T, 'Default spacing mode keeps the original decision vector (no spacing variables)', Pf.nSpace == 0 && ~Pf.varSpacing, '');
end
