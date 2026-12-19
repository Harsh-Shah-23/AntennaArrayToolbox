function ok = run_espar_validation_tests(quick)
% Validation suite of the ESPAR application. Benchmarks are independent of the code under test where possible
% (closed-form mutual impedance, brute-force far-field integration, two-port circuit algebra, Touchstone round trip).
% Tolerances were chosen after inspecting the measured deviations and are stated in each check.
%   ok = run_espar_validation_tests()      full suite
%   ok = run_espar_validation_tests(true)  skips the optimiser tests
    if nargin < 1, quick = false; end
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here, '..'));  setup_paths('all');
    T = struct('n', 0, 'fail', 0);
    fprintf('\n=============== ESPAR VALIDATION TESTS ===============\n');
    T = test_impedance(T);
    T = test_mutual_coupling(T);
    T = test_reference(T);
    T = test_power_balance(T);
    T = test_currents(T);
    T = test_loading(T);
    T = test_pattern(T);
    T = test_import(T);
    T = test_stability(T);
    T = test_comparison(T);
    if ~quick, T = test_optimisation(T); end
    fprintf('======================================================\n');
    fprintf('%d checks, %d failed -> %s\n\n', T.n, T.fail, ternary(T.fail == 0, 'ALL PASSED', 'FAILURES PRESENT'));
    ok = (T.fail == 0);
end

function T = chk(T, name, cond, detail)
    T.n = T.n + 1;  if ~cond, T.fail = T.fail + 1; end
    fprintf('[%s] %-70s %s\n', ternary(cond, 'PASS', 'FAIL'), name, detail);
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end

function cfg = base_cfg(varargin)
    cfg = espar_default_config();
    cfg.espar.model.sigma = Inf;
    for i = 1:2:numel(varargin)
        p = strsplit(varargin{i}, '.');  cfg = setfield(cfg, 'espar', p{:}, varargin{i+1}); %#ok<SFLD>
    end
end

function [Si, Ci] = sici_num(x)
    Si = integral(@(t) sin(t) ./ max(t, eps), 0, x);
    Ci = 0.5772156649015329 + log(x) + integral(@(t) (cos(t) - 1) ./ max(t, eps), 0, x);
end

function z = emf_mutual_halfwave(d)
% Closed-form EMF mutual impedance of two parallel side-by-side half-wave dipoles (sinusoidal currents), d in wavelengths.
    k = 2*pi;  u0 = k*d;  u1 = k*(sqrt(d^2 + 0.25) + 0.5);  u2 = k*(sqrt(d^2 + 0.25) - 0.5);
    [s0, c0] = sici_num(u0);  [s1, c1] = sici_num(u1);  [s2, c2] = sici_num(u2);
    z = 30*(2*c0 - c1 - c2) - 1j*30*(2*s0 - s1 - s2);
end

% ---------------------------------------------------------------------------------------------
function T = test_impedance(T)
    cfg = base_cfg();  m = espar_build_model(cfg);  Z = m.Zant;
    T = chk(T, 'Impedance matrix is 7x7 and complex', isequal(size(Z), [7 7]) && ~isreal(Z), '');
    T = chk(T, 'Reciprocity: Z = Z.''', norm(Z - Z.') / norm(Z) < 1e-12, sprintf('%.1e', norm(Z - Z.')/norm(Z)));
    T = chk(T, 'Passivity (lossless): Hermitian part positive definite', min(eig((Z + Z')/2)) > 0, sprintf('min eig %.2f ohm', min(eig((Z+Z')/2))));
    cl = base_cfg();  cl.espar.model.sigma = 1e5;  ml = espar_build_model(cl);
    T = chk(T, 'Passivity with lossy wires', min(eig((ml.Zant + ml.Zant')/2)) > 0, '');
    T = chk(T, 'Wire loss increases the real part of Z_11', real(ml.Zant(1, 1)) > real(Z(1, 1)), sprintf('%.2f vs %.2f ohm', real(ml.Zant(1,1)), real(Z(1,1))));

    % kernel benchmark: a sinusoidal current pushed through the assembled MoM operator reproduces the EMF closed forms
    f = 2.4e9;  lam = 299792458/f;  L = 0.5*lam;  a = 0.001*lam;
    [~, mom] = espar_mom_impedance([0 0; 0.25*lam 0; 0.5*lam 0; 0.75*lam 0], L, a, f, 40, Inf);
    nb = mom.nSeg - 1;  Is = sin(2*pi/lam * (L/2 - abs(mom.nodes)));
    blk = @(i, j) mom.Zmom((i-1)*nb + (1:nb), (j-1)*nb + (1:nb));
    r11 = real(Is.' * blk(1, 1) * Is);
    T = chk(T, 'Operator: radiation resistance of a half-wave dipole = 73.13 ohm (1 %)', abs(r11 - 73.13) / 73.13 < 0.01, sprintf('%.2f ohm', r11));
    worst = 0;
    for j = 2:4
        zc = emf_mutual_halfwave((j-1)*0.25);  zm = Is.' * blk(1, j) * Is;
        worst = max(worst, abs(zm - zc) / abs(zc));
    end
    T = chk(T, 'Operator: mutual impedance at d = 0.25, 0.5, 0.75 lambda vs closed form (1 %)', worst < 0.01, sprintf('max rel dev %.2f %%', 100*worst));

    % convergence of the full port solution with the number of segments
    c20 = base_cfg('model.nSeg', 20);  c40 = base_cfg('model.nSeg', 40);
    m20 = espar_build_model(c20);  m40 = espar_build_model(c40);
    d12 = abs(m20.Zant(1, 2) - m40.Zant(1, 2)) / abs(m40.Zant(1, 2));
    X = [-143 200 200 -29 200 200]';  D20 = espar_analyze(m20, X).D_dBi;  D40 = espar_analyze(m40, X).D_dBi;
    T = chk(T, 'Convergence nSeg 20 -> 40: |Z_12| within 5 %, directivity within 0.3 dB', d12 < 0.05 && abs(D20 - D40) < 0.3, sprintf('%.1f %%, %.2f dB', 100*d12, abs(D20-D40)));
    e = false;  try, espar_mom_impedance([0 0], L, 0.04*lam, f, 20, Inf); catch, e = true; end
    T = chk(T, 'Thin-wire limits enforced (a < L/20)', e, '');
end

function T = test_mutual_coupling(T)
    m = espar_build_model(base_cfg());  Z = m.Zant;
    T = chk(T, 'Ring symmetry: |Z(1,k)| equal for all parasitic elements', max(abs(abs(Z(1, 2:end)) - abs(Z(1, 2)))) < 1e-9 * abs(Z(1, 2)), '');
    T = chk(T, 'Ring symmetry: Z(k,k+1) equal for all neighbour pairs', abs(Z(2, 3) - Z(3, 4)) < 1e-9 && abs(Z(2, 3) - Z(7, 2)) < 1e-9, '');
    T = chk(T, 'Neighbours (0.25 lambda) couple more strongly than opposite elements (0.5 lambda)', abs(Z(2, 3)) > abs(Z(2, 5)), sprintf('%.1f vs %.1f ohm', abs(Z(2,3)), abs(Z(2,5))));
    z = zeros(1, 3);
    for i = 1:3
        c = base_cfg('geom.nPar', 1, 'geom.r_lambda', [0.5 1.0 2.0](i));  mm = espar_build_model(c);  z(i) = abs(mm.Zant(1, 2));
    end
    T = chk(T, 'Coupling magnitude decays with distance (0.5, 1, 2 lambda)', z(1) > z(2) && z(2) > z(3), sprintf('%.1f, %.1f, %.1f ohm', z));
end

function T = test_reference(T)
% Numeric comparison with NEC2 (tests/reference/*.csv, generated by tests/reference/nec_reference.py, PyNEC 2.4.1).
% Tolerances: 5 % for impedances (NEC's own Z12 changes by about 10 % between 11 and 81 segments, so 5 % at matched
% converged discretisations is a meaningful bound), 0.3 dB for peak gain, 1.5 dB rms for the azimuth pattern.
    ref = fullfile(fileparts(mfilename('fullpath')), 'reference');
    f = 2.4e9;  lam = 299792458/f;
    nec = dlmread(fullfile(ref, 'nec_two_dipole_z.csv'), ',', 1, 0);
    worst12 = 0;  worstR = 0;  worstX = 0;
    for d = [0.25 0.5 0.75]
        k = find(abs(nec(:, 3) - d) < 1e-9 & nec(:, 4) == 81, 1);
        Z = espar_mom_impedance([0 0; d*lam 0], 0.5*lam, 0.001*lam, f, 80, Inf, 0.01*lam);
        zn12 = nec(k, 7) + 1j*nec(k, 8);  zn11 = nec(k, 5) + 1j*nec(k, 6);
        worst12 = max(worst12, abs(Z(1, 2) - zn12)/abs(zn12));
        worstR = max(worstR, abs(real(Z(1, 1)) - real(zn11))/real(zn11));
        worstX = max(worstX, abs(imag(Z(1, 1)) - imag(zn11))/imag(zn11));
    end
    T = chk(T, 'Z12 at d = 0.25, 0.5, 0.75 lambda vs NEC2 (|dZ|/|Z| < 5 %)', worst12 < 0.05, sprintf('max %.2f %%', 100*worst12));
    T = chk(T, 'Z11 of the coupled pair vs NEC2 (Re < 5 %, Im < 5 %)', worstR < 0.05 && worstX < 0.05, sprintf('Re %.2f %%, Im %.2f %%', 100*worstR, 100*worstX));
    % the textbook value is an approximation: the same EMF integral with the actual MoM current reproduces the network Z12
    [Zp, mp] = espar_mom_impedance([0 0; 0.5*lam 0], 0.5*lam, 0.001*lam, f, 40, Inf, 0.01*lam);
    [Z1, m1] = espar_mom_impedance([0 0], 0.5*lam, 0.001*lam, f, 40, Inf, 0.01*lam);
    nb = 39;  Ii = m1.X(:, 1);
    zr = (Ii.' * mp.Zmom(1:nb, nb+1:end) * Ii) / (1/Z1)^2;
    T = chk(T, 'EMF integral with the actual MoM current reproduces network Z12 (1 %)', abs(zr - Zp(1, 2))/abs(Zp(1, 2)) < 0.01, sprintf('%.1f%+.1fj vs %.1f%+.1fj', real(zr), imag(zr), real(Zp(1,2)), imag(Zp(1,2))));
    % feed-gap model: fixed gap converges in the number of segments
    Z40 = espar_mom_impedance([0 0; 0.5*lam 0], 0.5*lam, 0.001*lam, f, 40, Inf, 0.01*lam);
    Z80 = espar_mom_impedance([0 0; 0.5*lam 0], 0.5*lam, 0.001*lam, f, 80, Inf, 0.01*lam);
    T = chk(T, 'Fixed feed gap: Z12 changes < 1.5 % from 40 to 80 segments', abs(Z40(1, 2) - Z80(1, 2))/abs(Z80(1, 2)) < 0.015, sprintf('%.2f %%', 100*abs(Z40(1,2)-Z80(1,2))/abs(Z80(1,2))));
    Zg0 = espar_mom_impedance([0 0], 0.5*lam, 0.001*lam, f, 40, Inf, 0);
    Zgs = espar_mom_impedance([0 0], 0.5*lam, 0.001*lam, f, 40, Inf, 1e-6*lam);
    T = chk(T, 'Gap width -> 0 recovers the delta-gap result', abs(Zg0 - Zgs)/abs(Zg0) < 1e-3, '');
    % full ring against NEC2
    d = dlmread(fullfile(ref, 'nec_ring_z_nseg41.csv'), ',', 1, 0);  Zn = reshape(d(:, 1) + 1j*d(:, 2), 7, 7).';
    m = espar_build_model(base_cfg());
    e = norm(m.Zant - Zn)/norm(Zn);
    T = chk(T, 'Ring port impedance matrix vs NEC2 (relative Frobenius error < 5 %)', e < 0.05, sprintf('%.2f %%', 100*e));
    % loaded ring: gain and pattern against NEC2
    for nm = {'zero', 'steer'}
        X = zeros(6, 1);  if strcmp(nm{1}, 'steer'), X = [-143 200 200 -29 200 200]'; end
        a = espar_analyze(m, X);  p = dlmread(fullfile(ref, ['nec_ring_pattern_' nm{1} '.csv']), ',', 1, 0);
        mine = a.gain_dBi + a.pattern_dB(:);  rms = sqrt(mean((mine - p(:, 2)).^2));
        ok = abs(a.gain_dBi - max(p(:, 2))) < 0.3 && rms < 1.5;
        if strcmp(nm{1}, 'steer'), [~, ig] = max(p(:, 2)); ok = ok && abs(a.peak_deg - p(ig, 1)) < 1; end
        T = chk(T, sprintf('Loaded ring (%s): peak gain within 0.3 dB and pattern rms < 1.5 dB vs NEC2', nm{1}), ok, sprintf('gain %.2f vs %.2f dBi, rms %.2f dB', a.gain_dBi, max(p(:, 2)), rms));
    end
end

function T = test_power_balance(T)
    m = espar_build_model(base_cfg());
    rand('state', 3);  randn('state', 3);                                       %#ok<RAND>
    I = randn(7, 1) + 1j*randn(7, 1);
    Pf = real(I' * m.Q * I);  Pz = 0.5*real(I' * m.Zant * I);
    T = chk(T, 'Far-field radiated power = 0.5 Re(I^H Z I) (lossless, random currents)', abs(Pf - Pz)/Pz < 5e-3, sprintf('%.2f %%', 100*abs(Pf-Pz)/Pz));
    % independent brute-force far-field power integral (different quadrature, uniform theta grid)
    th = (0.25:0.5:179.75).';  ph = (0:2:358).';  [TH, PH] = ndgrid(th, ph);
    G = espar_embedded_pattern(m, TH(:), PH(:));
    U = m.cP * abs(G * I).^2;
    Pb = sum(U .* sind(TH(:))) * (0.5*pi/180) * (2*pi/180);
    T = chk(T, 'Radiated power from Q matrix = brute-force sphere integral (0.3 %)', abs(Pb - Pf)/Pf < 3e-3, sprintf('%.3f %%', 100*abs(Pb-Pf)/Pf));
    % lossy wires: P_acc - P_rad equals the conduction loss computed from the wire currents
    cl = base_cfg();  cl.espar.model.sigma = 2e5;  ml = espar_build_model(cl);
    X = [-143 200 200 -29 200 200]';  a = espar_analyze(ml, X);
    mom = ml.mom;  Iw = mom.X * (ml.Zant * a.I);
    Rl = sqrt(pi*ml.geom.f*4e-7*pi/2e5) / (2*pi*ml.geom.a);  D = mom.D;
    Rm = Rl*D*(diag(2/3*ones(mom.nSeg-1, 1)) + diag(ones(mom.nSeg-2, 1)/6, 1) + diag(ones(mom.nSeg-2, 1)/6, -1));
    Pw = 0;  nb = mom.nSeg - 1;
    for p = 1:7, v = Iw((p-1)*nb + (1:nb)); Pw = Pw + 0.5*real(v' * Rm * v); end
    T = chk(T, 'Energy balance: P_acc = P_rad + P_wire-loss (loss from wire currents)', abs(a.Pacc - a.Prad - Pw)/a.Pacc < 5e-3 && a.eta_rad < 1, ...
            sprintf('residual %.2f %%, eta = %.3f', 100*abs(a.Pacc - a.Prad - Pw)/a.Pacc, a.eta_rad));
    cq = base_cfg();  cq.espar.circuit.loadQ = 20;  mq = espar_build_model(cq);  aq = espar_analyze(mq, X);
    T = chk(T, 'Finite load Q: load loss lowers radiation efficiency', aq.Pload > 0 && aq.eta_rad < 0.99, sprintf('P_load/P_acc = %.3f', aq.Pload/aq.Pacc));
    T = chk(T, 'Gain = eta*D, realised gain = gain - mismatch loss', abs(aq.gain_dBi - (aq.D_dBi + 10*log10(aq.eta_rad))) < 1e-9 && ...
            abs(aq.realized_gain_dBi - (aq.gain_dBi - aq.mismatch_dB)) < 1e-9, '');
end

function T = test_currents(T)
    m = espar_build_model(base_cfg());  X = [-50 30 80 -120 10 60]';
    [I, ci] = espar_currents(m, X);
    T = chk(T, 'Circuit equation (Z_ant+Z_load+Z_s) I = V satisfied', norm(ci.A * I - ci.V) < 1e-12, '');
    T = chk(T, 'Only the driven port is excited (V has one non-zero entry)', nnz(ci.V) == 1 && ci.V(1) == 1, '');
    Io = espar_currents(m, 1e12 * ones(6, 1));
    I0 = 1 / (m.Zant(1, 1) + 50);
    T = chk(T, 'Open parasitic elements: I_0 = V/(Z_11 + Z_s), parasitic currents ~ 0', abs(Io(1) - I0) < 1e-6*abs(I0) && max(abs(Io(2:end))) < 1e-9, '');
    % two-port closed form
    c1 = base_cfg('geom.nPar', 1);  m1 = espar_build_model(c1);  x = 35;  Z = m1.Zant;
    Ia = 1 / (Z(1, 1) + 50 - Z(1, 2)^2 / (Z(2, 2) + 1j*x));  Ib = -Z(1, 2) * Ia / (Z(2, 2) + 1j*x);
    Ic = espar_currents(m1, x);
    T = chk(T, 'One parasitic element: currents equal two-port closed form', abs(Ic(1) - Ia) < 1e-12 && abs(Ic(2) - Ib) < 1e-12, '');
    a = espar_analyze(m, X);
    T = chk(T, 'Input impedance: Z_in = V_in / I_0 and |Gamma| consistent with Z_s = 50 ohm', abs(a.Gamma - (a.Zin - 50)/(a.Zin + 50)) < 1e-12 && abs(a.Pacc - (1 - abs(a.Gamma)^2)/(8*50)) < 1e-12, '');
end

function T = test_loading(T)
    m = espar_build_model(base_cfg());
    Zl = espar_load_impedances(m, [10 -10 0 5 -5 1]');
    T = chk(T, 'Sign convention: X > 0 inductive (+jX), X < 0 capacitive (-jX)', imag(Zl(2, 2)) == 10 && imag(Zl(3, 3)) == -10 && Zl(1, 1) == 0, '');
    w = 2*pi*2.4e9;  C = 1e-12;
    T = chk(T, 'A capacitor C has X = -1/(w C) < 0', abs(imag(1/(1j*w*C)) - (-1/(w*C))) < 1e-9, sprintf('X = %.1f ohm for 1 pF', -1/(w*C)));
    mq = base_cfg();  mq.espar.circuit.loadQ = 50;  mq = espar_build_model(mq);
    Zq = espar_load_impedances(mq, [100 -100 0 0 0 0]');
    T = chk(T, 'Finite Q adds R = |X|/Q', abs(real(Zq(2, 2)) - 2) < 1e-12 && abs(real(Zq(3, 3)) - 2) < 1e-12, '');
    % reflector / director behaviour of a single parasitic element at 0.25 lambda (azimuth 0)
    c1 = base_cfg('geom.nPar', 1);  m1 = espar_build_model(c1);
    fb = zeros(1, 7);  xs = [-150 -60 -20 0 20 60 150];
    for i = 1:numel(xs), a = espar_analyze(m1, xs(i)); fb(i) = 10*log10(a.U(181) / a.U(1)); end
    T = chk(T, 'Reactance changes the role of a parasitic element (director <-> reflector)', max(fb) > 0 && min(fb) < -5, sprintf('U(0)/U(180) from %.1f to %.1f dB', min(fb), max(fb)));
    cd_ = base_cfg();  cd_.espar.loads.discrete = true;  cd_.espar.loads.nStates = 5;
    P = espar_build_problem(espar_with_cfg(m, cd_), 'direction', 0);
    X = espar_decode_reactance([0 0.99 1 2.5 4.99 5.0].', P);
    T = chk(T, 'Discrete decoding returns only available states', all(ismember(X, [-200 -100 0 100 200].')) && isequal(X(:).', [-200 -200 -100 0 200 200]), mat2str(X.'));
    Xc = espar_decode_reactance([-500 0 500 20 -20 5].', espar_build_problem(m, 'direction', 0));
    T = chk(T, 'Continuous decoding clips to reactance limits', isequal(Xc(:).', [-200 0 200 20 -20 5]), '');
end

function m = espar_with_cfg(m, cfg)
    m.cfg = espar_validate_config(cfg);
end

function T = test_pattern(T)
    m = espar_build_model(base_cfg());
    % ring symmetry and rotation of the loads
    Xe = 40 * ones(6, 1);  a = espar_analyze(m, Xe);
    T = chk(T, 'Equal loads: pattern invariant under 60 degree rotation', max(abs(a.pattern_dB - circshift(a.pattern_dB, 60))) < 1e-8, '');
    Xv = [-143 200 200 -29 200 200]';  a0 = espar_analyze(m, Xv);  a1 = espar_analyze(m, espar_rotate_loads(Xv, 1));
    T = chk(T, 'Rotating the loads by one element rotates the pattern by 60 degrees', max(abs(circshift(a0.pattern_dB, 60) - a1.pattern_dB)) < 1e-8, '');
    Xs = [10 -50 90 20 90 -50]';  as = espar_analyze(m, Xs);       % mirror-symmetric about phi = 0 (element 1 at 0 deg)
    T = chk(T, 'Mirror-symmetric loads give a mirror-symmetric pattern', max(abs(as.U(182:360) - flipud(as.U(2:180)))) < 1e-8*max(as.U), '');
    % brute-force far field of the MoM wire currents (trapezoid on a fine grid, piecewise-linear current)
    I = espar_currents(m, Xv);  mom = m.mom;  k = 2*pi/m.geom.lambda;  nb = mom.nSeg - 1;
    Iw = mom.X * (m.Zant * I);
    th = [30 60 90 120 150];  ph = [0 17 100 213];
    err = 0;
    zf = linspace(-mom.L/2, mom.L/2, 2001).';
    for t = th
        for p = ph
            Eb = 0;
            for w = 1:7
                cur = interp1([-mom.L/2; mom.nodes; mom.L/2], [0; Iw((w-1)*nb + (1:nb)); 0], zf);
                ps = exp(1j*k*sind(t)*(m.geom.pos(w, 1)*cosd(p) + m.geom.pos(w, 2)*sind(p)));
                Eb = Eb + sind(t) * ps * trapz(zf, cur .* exp(1j*k*zf*cosd(t)));
            end
            Ec = espar_embedded_pattern(m, t, p) * I;
            err = max(err, abs(Eb - Ec) / max(abs(Ec), 1e-3));
        end
    end
    T = chk(T, 'Far field: closed-form triangle transform = brute-force integral of wire currents', err < 2e-3, sprintf('max rel dev %.1e', err));
    % single dipole benchmark
    c = base_cfg('geom.nPar', 1, 'geom.r_lambda', 2, 'geom.L_lambda', 0.5, 'geom.a_lambda', 0.002);  m1 = espar_build_model(c);
    a1 = espar_analyze(m1, 1e9);
    T = chk(T, 'Isolated half-wave dipole: directivity 2.15 dBi (within 0.25 dB)', abs(a1.D_dBi - 2.15) < 0.25, sprintf('%.2f dBi', a1.D_dBi));
    thv = (5:5:175).';  E = abs(espar_embedded_pattern(m1, thv, 0*thv) * a1.I);  E = E / max(E);
    Ea = abs(cosd(90*cosd(thv)) ./ sind(thv));  Ea = Ea / max(Ea);
    T = chk(T, 'Isolated dipole elevation pattern vs cos(pi/2 cos t)/sin t (max dev 0.04)', max(abs(E - Ea)) < 0.04, sprintf('%.3f', max(abs(E - Ea))));
    % global maximum of directivity lies in the horizontal plane
    [TH, PH] = ndgrid(0:3:180, 0:3:357);  G = espar_embedded_pattern(m, TH(:), PH(:));
    U = m.cP * abs(G * a0.I).^2;  D3 = 10*log10(4*pi*max(U)/a0.Prad);
    T = chk(T, '3-D directivity maximum equals the horizontal-plane maximum', abs(D3 - a0.D_dBi) < 0.05, sprintf('%.3f vs %.3f dBi', D3, a0.D_dBi));
    ph = (-180:179).';  sg = 40;  mt = espar_azimuth_metrics(ph, exp(-(ph/sg).^2), []);
    T = chk(T, 'Azimuth metrics: Gaussian beam HPBW = 2*sigma*sqrt(ln 2) (analytic, 0.1 deg)', abs(mt.HPBW_deg - 2*sg*sqrt(log(2))) < 0.1, sprintf('%.2f vs %.2f deg', mt.HPBW_deg, 2*sg*sqrt(log(2))));
    mt2 = espar_azimuth_metrics(ph, exp(-((ph-100)/sg).^2) + 0*ph, []);
    T = chk(T, 'Azimuth metrics: beam found away from the grid centre', abs(mt2.peak_deg - 100) < 0.1, sprintf('%.2f deg', mt2.peak_deg));
end

function write_touchstone(file, Z, freqs, fmt)
    n = size(Z, 1);  Z0 = 50;
    S = (Z - Z0*eye(n)) / (Z + Z0*eye(n));
    fid = fopen(file, 'w');
    fprintf(fid, '! test file\n# GHz S %s R 50\n', upper(fmt));
    for f = freqs
        fprintf(fid, '%.6f', f);
        for i = 1:n
            for j = 1:n
                v = S(i, j) * (1 + 0.001*(f - freqs(2)));
                if strcmp(fmt, 'ri'), fprintf(fid, ' %.15g %.15g', real(v), imag(v));
                else, fprintf(fid, ' %.15g %.15g', abs(v), angle(v)*180/pi); end
            end
            fprintf(fid, '\n');
        end
    end
    fclose(fid);
end

function T = test_import(T)
    m = espar_build_model(base_cfg());  Z = m.Zant;
    d = tempname();  mkdir(d);
    for fmt = {'ri', 'ma'}
        f = fullfile(d, ['t_' fmt{1} '.s7p']);  write_touchstone(f, Z, [2.3 2.4 2.5], fmt{1});
        Zr = espar_import_zmatrix(f, 2.4e9);
        T = chk(T, sprintf('Touchstone (%s) import: S -> Z round trip at 2.4 GHz', upper(fmt{1})), norm(Zr - Z)/norm(Z) < 1e-10, sprintf('%.1e', norm(Zr - Z)/norm(Z)));
    end
    fc = fullfile(d, 'z.csv');  fid = fopen(fc, 'w');
    for i = 1:7, fprintf(fid, '%s\n', strjoin(arrayfun(@(j) sprintf('%.15g,%.15g', real(Z(i, j)), imag(Z(i, j))), 1:7, 'UniformOutput', false), ',')); end
    fclose(fid);
    T = chk(T, 'CSV impedance import', norm(espar_import_zmatrix(fc, 2.4e9) - Z)/norm(Z) < 1e-12, '');
    e = false;  try, espar_import_zmatrix(fullfile(d, 'missing.s7p'), 2.4e9); catch, e = true; end
    T = chk(T, 'Missing file reported', e, '');
    ci = base_cfg();  ci.espar.model.source = 'imported';  ci.espar.model.zFile = fc;  mi = espar_build_model(ci);
    cw = base_cfg('geom.nPar', 3);  e = false;  cw.espar.model.source = 'imported';  cw.espar.model.zFile = fc;
    try, espar_build_model(cw); catch, e = true; end
    T = chk(T, 'Imported matrix with wrong port count rejected', e, '');
    X = [-143 200 200 -29 200 200]';  a1 = espar_analyze(m, X);  a2 = espar_analyze(mi, X);
    T = chk(T, 'Imported model (sinusoidal pattern) vs MoM: beam direction equal, D within 0.5 dB [approximation]', abs(a1.peak_deg - a2.peak_deg) < 1 && abs(a1.D_dBi - a2.D_dBi) < 0.5, sprintf('D %.2f vs %.2f dBi', a1.D_dBi, a2.D_dBi));
    T = chk(T, 'Imported model reports no efficiency/gain (not energy-consistent)', isnan(a2.eta_rad) && isnan(a2.gain_dBi) && ~isnan(a2.D_dBi), '');
    rmdir(d, 's');
end

function T = test_stability(T)
    m = espar_build_model(base_cfg());  good = true;
    for X = [zeros(6, 1), 1e9*ones(6, 1), -1e9*ones(6, 1), 1e-9*ones(6, 1), [1e6; -1e6; 0; 1e3; -1e3; 5]]
        a = espar_analyze(m, X);
        good = good && all(isfinite([a.D_dBi, a.Pacc, a.Prad, real(a.Zin), imag(a.Zin)])) && a.Pacc > 0;
    end
    T = chk(T, 'Extreme reactances (0, +-1e9, 1e-9, mixed) give finite, passive results', good, '');
    A = espar_analyze(m, [30 -30 30 -30 30 -30]');
    T = chk(T, 'Radiation efficiency <= 1 + 0.5 % (numerical tolerance, lossless)', A.eta_rad < 1.005, sprintf('eta = %.4f', A.eta_rad));
    a = zeros(1, 3);
    for i = 1:3, c = base_cfg('model.nSeg', [12 20 32](i)); mm = espar_build_model(c); a(i) = rcond(mm.Zant); end
    T = chk(T, 'Z_ant well conditioned for 12/20/32 segments', all(a > 1e-4), sprintf('rcond %.1e %.1e %.1e', a));
    bad = {struct('espar', struct('geom', struct('nPar', 0))), struct('espar', struct('geom', struct('a_lambda', 0.1))), ...
           struct('espar', struct('loads', struct('Xmin', 5, 'Xmax', 1))), struct('espar', struct('opt', struct('objective', 'foo'))), ...
           struct('espar', struct('model', struct('nSeg', 7))), struct('espar', struct('f0_Hz', -1)), ...
           struct('espar', struct('geom', struct('r_lambda', 0.001))), struct('espar', struct('model', struct('source', 'imported')))};
    n = 0;
    for i = 1:numel(bad), try, espar_validate_config(bad{i}); catch, n = n + 1; end, end
    T = chk(T, sprintf('espar_validate_config rejects invalid inputs (%d/%d)', n, numel(bad)), n == numel(bad), '');
    e = false;  try, espar_build_model(base_cfg('geom.r_lambda', 0.05, 'geom.nPar', 24)); catch, e = true; end
    T = chk(T, 'Overlapping elements rejected', e, '');
end

function T = test_optimisation(T)
    fprintf('--- PSO / GA on reactances (a few seconds per run) ---\n');
    m = espar_build_model(base_cfg());
    r1 = espar_optimize(m, 'pso', 'direction', 0);  r1b = espar_optimize(m, 'pso', 'direction', 0);
    g1 = espar_optimize(m, 'ga', 'direction', 0);   g1b = espar_optimize(m, 'ga', 'direction', 0);
    T = chk(T, 'PSO and GA reproducible with a fixed seed', isequal(r1.X, r1b.X) && isequal(g1.X, g1b.X) && isequal(r1.history, r1b.history), '');
    T = chk(T, 'Convergence histories non-increasing and improved', all(diff(r1.history) <= 0) && all(diff(g1.history) <= 0) && r1.history(end) < r1.history(1) - 0.5, sprintf('PSO %.1f -> %.1f dB', r1.history(1), r1.history(end)));
    for r = {r1, g1}
        q = r{1};
        T = chk(T, sprintf('%s: beam at 0 deg within 1 deg, reactances within limits', upper(q.method)), abs(q.analysis.peak_deg) < 1 && all(abs(q.X) <= 200 + 1e-9), sprintf('beam %.2f deg', q.analysis.peak_deg));
    end
    T = chk(T, 'PSO and GA reach the same cost within 0.5 dB', abs(r1.J - g1.J) < 0.5, sprintf('%.2f vs %.2f', r1.J, g1.J));
    % cost function equals the analysis-based gain at phi0 (independent path)
    cg = base_cfg();  cg.espar.opt.weights.wP = 0;  mg = espar_build_model(cg);
    P = espar_build_problem(mg, 'maxgain', 0);  x = [-143 200 200 -29 200 200]';
    a = espar_analyze(mg, x);  Gr = 10*log10(4*pi*a.U(181) * 8*50);
    T = chk(T, 'Cost "maxgain" = -(realised gain at phi0) from espar_analyze', abs(espar_cost(x, P) + Gr) < 1e-9, sprintf('%.4f vs %.4f dB', espar_cost(x, P), -Gr));
    % tight reactance limits are respected
    ct = base_cfg();  ct.espar.loads.Xmin = -30;  ct.espar.loads.Xmax = 30;  mt = espar_build_model(ct);
    rt = espar_optimize(mt, 'pso', 'direction', 0);  gt = espar_optimize(mt, 'ga', 'direction', 0);
    T = chk(T, 'Limits [-30, 30] ohm respected by PSO and GA', max(abs([rt.X; gt.X])) <= 30 + 1e-9, sprintf('max |X| = %.1f', max(abs([rt.X; gt.X]))));
    % discrete states
    cdsc = base_cfg();  cdsc.espar.loads.discrete = true;  cdsc.espar.loads.nStates = 6;
    md = espar_build_model(cdsc);  st = espar_reactance_states(cdsc.espar.loads);
    rd = espar_optimize(md, 'ga', 'direction', 30);
    T = chk(T, 'Discrete loading: only the 6 available states used, beam within 2 deg', all(ismember(rd.X, st)) && abs(rd.analysis.peak_deg - 30) < 2, sprintf('beam %.1f deg', rd.analysis.peak_deg));
    % steering at several angles incl. one that is not a symmetry angle; rotation shortcut exact
    S = espar_steering_sweep(m, [0 30 60 180], 'pso', 1);
    err = abs(mod([S.analysis{1}.peak_deg S.analysis{2}.peak_deg S.analysis{3}.peak_deg S.analysis{4}.peak_deg] - [0 30 60 180] + 180, 360) - 180);
    T = chk(T, 'Steering sweep: beam within 1 deg of 0, 30, 60, 180 deg', max(err) < 1, sprintf('max error %.2f deg', max(err)));
    T = chk(T, 'Rotated solution equals optimised solution rotated by 60 deg', S.rotated(3) && abs(S.analysis{3}.D_dBi - S.analysis{1}.D_dBi) < 1e-9, '');
    % null placement
    cn = base_cfg();  cn.espar.null.angles_deg = [120 -120];  cn.espar.null.target_dB = -20;  mn = espar_build_model(cn);
    for meth = {'pso', 'ga'}
        rn = espar_optimize(mn, meth{1}, 'null', 0);  an = espar_analyze(mn, rn.X, [120 -120]);
        T = chk(T, sprintf('%s null placement: both nulls <= -19 dB, beam kept at 0 deg', upper(meth{1})), all(an.null_dB <= -19) && abs(an.peak_deg) < 3, sprintf('nulls %s dB, beam %.1f', mat2str(round(an.null_dB*10)/10), an.peak_deg));
    end
    ru = espar_optimize(m, 'ga', 'unwanted', 0);
    T = chk(T, 'Objective "unwanted": front-to-back ratio improves over the maxgain design', ru.analysis.FB_dB > r1.analysis.FB_dB + 1, sprintf('%.1f vs %.1f dB', ru.analysis.FB_dB, r1.analysis.FB_dB));
end

function T = test_comparison(T)
    m = espar_build_model(base_cfg());  X = [-143 200 200 -29 200 200]';
    C = compare_espar_equal_count(m, X, 0);
    a = espar_analyze(m, X);
    T = chk(T, 'Equal-count comparison: ESPAR row equals espar_analyze (directivity at phi0)', abs(C.D_phi0_dBi(1) - a.D_dBi) < 1e-9, sprintf('%.3f vs %.3f dBi', C.D_phi0_dBi(1), a.D_dBi));
    G0 = espar_embedded_pattern(m, 90, 0);  rand('state', 5);  randn('state', 5);                    %#ok<RAND>
    Dmax = 0;
    for i = 1:300
        I = randn(7, 1) + 1j*randn(7, 1);
        Dmax = max(Dmax, 4*pi*m.cP*abs(G0*I)^2 / real(I'*m.Q*I));
    end
    T = chk(T, 'Directivity bound: no random 7-port excitation exceeds it, the optimum attains it', 10*log10(Dmax) <= C.D_bound_dBi + 1e-9 && abs(C.D_phi0_dBi(4) - C.D_bound_dBi) < 1e-9, sprintf('best random %.2f dBi, bound %.2f dBi', 10*log10(Dmax), C.D_bound_dBi));
    T = chk(T, 'ESPAR and the other designs stay below the bound', all(C.D_phi0_dBi <= C.D_bound_dBi + 1e-9), '');
    T = chk(T, 'Ideal-current phased array points at phi0 (3 deg)', abs(C.peak_deg(2)) < 3, sprintf('%.1f deg', C.peak_deg(2)));
    Zs = zeros(7);  Zs(1:8:end) = 50;
    wS = exp(-1j*2*pi/m.geom.lambda * m.geom.pos * [1; 0]);
    T = chk(T, 'Voltage-driven phased array satisfies (Z_ant + Z_s) I = V', norm((m.Zant + Zs)*C.I{3} - wS) < 1e-10*norm(wS), '');
    if exist('compare_espar_vs_array', 'file') == 2        % cross-application utility: needs setup_paths('all')
        C2 = compare_espar_vs_array(m, X, 0);
        cfgA = validate_config(struct('array', struct('N', 7)));  ma = analyze_array(synthesize_weights('uniform', cfgA, 0), 0.5, 'isotropic', -90:0.05:90, []);
        T = chk(T, 'Existing 7-element ULA comparison: HPBW equals the conventional-application result', abs(C2.ula.uniform.HPBW_deg - ma.HPBW_deg) < 0.1, sprintf('%.2f vs %.2f deg', C2.ula.uniform.HPBW_deg, ma.HPBW_deg));
    end
end
