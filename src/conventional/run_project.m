function results = run_project(cfg)
% RUN_PROJECT  Complete workflow: conventional synthesis, beam steering, null steering,
%              PSO/GA sidelobe optimisation, performance tables, figures, exported data.
%   results = run_project(cfg)   (cfg from default_config(), edited by the user)
    cfg = validate_config(cfg);
    a = cfg.array;  N = a.N;  d = a.d_lambda;
    c0 = 299792458;  lambda = c0 / a.f0_Hz;
    theta = -90:cfg.grid.dtheta_deg:90;
    if abs(theta(end) - 90) > 1e-9, theta(end+1) = 90; end
    fl = cfg.out.floor_dB;
    if ~exist(cfg.out.dir, 'dir'), mkdir(cfg.out.dir); end

    fprintf('\n=== ULA synthesis / optimisation ===========================================\n');
    fprintf('N = %d, d = %.3f lambda, f0 = %.4g GHz  ->  lambda = %.2f mm, d = %.2f mm, aperture N*d = %.1f mm\n', ...
            N, d, a.f0_Hz/1e9, lambda*1e3, d*lambda*1e3, N*d*lambda*1e3);
    fprintf('Element type: %s | steering: %.1f deg from broadside | random seed: %d\n', a.element, a.steer_deg, cfg.opt.seed);
    if grating_lobe_check(d, a.steer_deg)
        warning('run_project:grating', 'd(1+|sin(theta0)|) >= 1: grating lobe(s) enter visible space.');
    end
    results.cfg = cfg;  results.theta = theta;

    % ================= 1. conventional synthesis ==================================
    if cfg.run.conventional
        fprintf('\n--- 1. Conventional synthesis (steered to %.1f deg) ---\n', a.steer_deg);
        meth  = {'uniform', 'binomial', 'chebyshev', 'taylor'};
        names = {'Uniform', 'Binomial', sprintf('Dolph-Chebyshev (%gdB)', cfg.synth.cheb_SLL_dB), ...
                 sprintf('Taylor (%gdB, nbar=%d)', cfg.synth.taylor_SLL_dB, cfg.synth.taylor_nbar)};
        if ~isempty(cfg.synth.custom_amp) || ~isempty(cfg.synth.custom_phase_deg)
            meth{end+1} = 'custom';  names{end+1} = 'Custom excitation';
        end
        nM = numel(meth);
        W = cell(1, nM);  M = cell(1, nM);  DB = zeros(nM, numel(theta));
        for k = 1:nM
            W{k} = synthesize_weights(meth{k}, cfg, a.steer_deg);
            M{k} = analyze_array(W{k}, d, a.element, theta, []);
            DB(k, :) = pattern_dB(W{k}, d, a.element, theta, false);
        end
        print_metrics_table(names, M);
        results.conventional = struct('methods', {meth}, 'names', {names}, 'w', {W}, 'metrics', {M});

        fig = make_figure(cfg, 'Conventional synthesis - Cartesian');
        plot_cartesian(axes('Parent', fig), theta, DB, names, 'Normalised array factor - conventional tapers', fl, a.steer_deg, []);
        save_figure(fig, cfg, '01_conventional_cartesian');
        fig = make_figure(cfg, 'Conventional synthesis - polar', [100 100 760 760]);
        plot_polar_pattern(axes('Parent', fig), theta, DB, names, 'Polar array factor (plane containing the array axis)', -40);
        save_figure(fig, cfg, '02_conventional_polar');
        k3 = find(strcmpi(meth, cfg.out.plot3D_method), 1);  if isempty(k3), k3 = 3; end
        fig = make_figure(cfg, '3-D pattern', [100 100 760 700]);
        plot_3d_pattern(axes('Parent', fig), W{k3}, d, a.element, ['3-D pattern - ' names{k3}], fl);
        save_figure(fig, cfg, '03_pattern_3d_conventional');
        if ~strcmpi(a.element, 'isotropic')                       % AF versus total pattern
            [dbA, ~] = pattern_dB(W{k3}, d, a.element, theta, false);
            [dbT, ~] = pattern_dB(W{k3}, d, a.element, theta, true);
            fig = make_figure(cfg, 'AF vs total pattern');
            plot_cartesian(axes('Parent', fig), theta, [dbA; dbT], {'Array factor only', ['Total = ' a.element ' x AF']}, ...
                           ['Array factor vs total pattern - ' names{k3}], fl, a.steer_deg, []);
            save_figure(fig, cfg, '04_af_vs_total_pattern');
        end
    end

    % ================= 2. beam steering =============================================
    if cfg.run.steering
        fprintf('\n--- 2. Beam steering (%s taper) ---\n', cfg.synth.base_taper);
        sa = cfg.steer.angles_deg(:).';
        DB = zeros(numel(sa), numel(theta));  lab = cell(1, numel(sa));  Ms = cell(1, numel(sa));
        fprintf('%9s %10s %10s %11s %14s %9s\n', 'req[deg]', 'peak[deg]', 'HPBW[deg]', 'beta[deg]', 'HPBW*cos(t0)', 'D[dBi]');
        for k = 1:numel(sa)
            w = synthesize_weights(cfg.synth.base_taper, cfg, sa(k));
            Ms{k} = analyze_array(w, d, a.element, theta, []);
            DB(k, :) = pattern_dB(w, d, a.element, theta, false);
            lab{k} = sprintf('steer %g deg', sa(k));
            beta = rad2deg(-2*pi*d*sind(sa(k)));                   % progressive phase per element
            fprintf('%9.2f %10.2f %10.2f %11.2f %14.2f %9.2f\n', sa(k), Ms{k}.peak_deg, Ms{k}.HPBW_deg, beta, ...
                    Ms{k}.HPBW_deg * cosd(sa(k)), Ms{k}.D_dBi);
        end
        results.steering = struct('angles', sa, 'metrics', {Ms});
        fig = make_figure(cfg, 'Beam steering');
        plot_cartesian(axes('Parent', fig), theta, DB, lab, ['Beam steering - ' cfg.synth.base_taper ' taper'], fl, [], []);
        save_figure(fig, cfg, '05_beam_steering');

        % beam squint: phases fixed at f0, spacing in wavelengths scales with f/f0
        ts = sa(end);  wS = synthesize_weights(cfg.synth.base_taper, cfg, ts);
        fr = cfg.steer.f_ratio(:).';  DBs = zeros(numel(fr), numel(theta));  labs = cell(1, numel(fr));
        fprintf('\nBeam squint (phase-shifter steering to %.1f deg at f0; predicted sin(theta_pk) = sin(theta0)/(f/f0)):\n', ts);
        for k = 1:numel(fr)
            DBs(k, :) = pattern_dB(wS, d*fr(k), a.element, theta, false);
            mk = pattern_metrics(theta, abs(array_factor(wS, d*fr(k), theta)));
            pred = asind(min(1, sind(ts)/fr(k)));
            labs{k} = sprintf('f/f_0 = %.2f', fr(k));
            fprintf('  f/f0 = %.2f : peak %.2f deg (predicted %.2f deg)\n', fr(k), mk.peak_deg, pred);
        end
        fig = make_figure(cfg, 'Beam squint');
        plot_cartesian(axes('Parent', fig), theta, DBs, labs, sprintf('Beam squint of a %g deg phase-steered beam', ts), fl, ts, []);
        save_figure(fig, cfg, '06_beam_squint');
    end

    % ================= 2b. multiple simultaneous beams ================================
    if cfg.run.multibeam && ~isempty(cfg.multibeam.angles_deg)
        mb = cfg.multibeam;
        fprintf('\n--- Multiple beams at [%s] deg (%s taper, superposition normalised to the power of one beam) ---\n', num2str(mb.angles_deg), mb.taper);
        [wm, parts] = multibeam_weights(cfg, mb.angles_deg, mb.taper, mb.weights);
        m1 = analyze_array(parts(:, 1), d, a.element, theta, []);
        mm = analyze_array(wm, d, a.element, theta, []);
        rb = multibeam_analyze(wm, d, mb.angles_deg, theta, m1.FNBW_deg);
        fprintf('%10s %10s %10s %10s\n', 'beam [deg]', 'peak [deg]', 'level [dB]', 'HPBW [deg]');
        for b = 1:numel(rb.angles)
            fprintf('%10.1f %10.2f %10.2f %10.2f\n', rb.angles(b), rb.peak_deg(b), rb.level_dB(b), rb.HPBW_deg(b));
        end
        if ~isempty(rb.crossover_dB), fprintf('deepest valley between neighbouring beams (relative to the lower peak): %s dB\n', mat2str(round(rb.crossover_dB*10)/10)); end
        fprintf('PSLL outside the beams %.2f dB (single beam: %.2f dB); directivity %.2f dBi (single beam: %.2f dBi)\n', rb.PSLL_dB, m1.PSLL_dB, mm.D_dBi, m1.D_dBi);
        results.multibeam = struct('w', wm, 'metrics', rb, 'analysis', mm, 'single', m1);
        DBm = [pattern_dB(wm, d, a.element, theta, false); pattern_dB(parts(:, 1), d, a.element, theta, false)];
        fig = make_figure(cfg, 'Multiple beams');
        plot_cartesian(axes('Parent', fig), theta, DBm, {'Multi-beam pattern', sprintf('Single beam at %g deg', mb.angles_deg(1))}, ...
                       'Simultaneous beams by superposition of steered tapers', fl, mb.angles_deg, []);
        save_figure(fig, cfg, '17_multibeam');
    end

    % ================= 3. null steering ===============================================
    if cfg.run.nulls && ~isempty(cfg.null.angles_deg)
        nd = cfg.null.angles_deg;
        fprintf('\n--- 3. Null steering at [%s] deg (base: %s taper steered to %.1f deg) ---\n', num2str(nd), cfg.synth.base_taper, a.steer_deg);
        w0 = synthesize_weights(cfg.synth.base_taper, cfg, a.steer_deg);
        [w1, ninfo] = null_steering(w0, d, nd, a.steer_deg);
        m0 = analyze_array(w0, d, a.element, theta, nd);
        m1 = analyze_array(w1, d, a.element, theta, nd);
        print_metrics_table({'Without nulls', 'With nulls'}, {m0, m1}, true);
        fprintf('Directivity cost of the nulls: %.3f dB; constraint matrix condition number %.2e\n', m0.D_dBi - m1.D_dBi, ninfo.cond);
        results.nulls = struct('w0', w0, 'w1', w1, 'm0', m0, 'm1', m1, 'info', ninfo);
        DB2 = [pattern_dB(w0, d, a.element, theta, false); pattern_dB(w1, d, a.element, theta, false)];
        fig = make_figure(cfg, 'Null steering');
        plot_cartesian(axes('Parent', fig), theta, DB2, {'No nulls', 'Null steered'}, 'Null steering (red dashed = interference directions)', fl, a.steer_deg, nd);
        save_figure(fig, cfg, '07_null_steering');
        fig = make_figure(cfg, 'Null steering polar', [100 100 760 760]);
        plot_polar_pattern(axes('Parent', fig), theta, DB2, {'No nulls', 'Null steered'}, 'Null steering - polar', -40);
        save_figure(fig, cfg, '08_null_steering_polar');
        export_weights(fullfile(cfg.out.dir, 'weights_null_steered.csv'), w1, d);
    elseif cfg.run.nulls
        fprintf('\n--- 3. Null steering skipped (cfg.null.angles_deg is empty) ---\n');
    end

    % ================= 4. evolutionary optimisation =====================================
    if cfg.run.optimization
        fprintf('\n--- 4. PSO / GA sidelobe optimisation ---\n');
        cA = cfg;  cA.opt.spacingMode = 'none';  cA.null.angles_deg = [];  cA.opt.optimizePhase = false;  cA.opt.symmetricAmplitude = true;  cA.opt.warmStart = false;
        sA = run_scenario(cA, 'A: PSLL only (symmetric amplitudes, random start)', theta);
        results.optA = sA;
        plot_scenario(cfg, sA, theta, 'A', 9);
        if ~isempty(cfg.null.angles_deg) || cfg.opt.optimizePhase || ~cfg.opt.symmetricAmplitude
            sB = run_scenario(cfg, 'B: PSLL + nulls + phases (user configuration)', theta);
            results.optB = sB;
            plot_scenario(cfg, sB, theta, 'B', 13);
        end
    end

    if cfg.out.saveData, save(fullfile(cfg.out.dir, 'results.mat'), 'results'); end
    fprintf('\nResults and figures written to "%s".\n', cfg.out.dir);
end

% ------------------------------------------------------------------------------------------------
function S = run_scenario(cfg, label, theta)
    a = cfg.array;  d = a.d_lambda;
    fprintf('\nScenario %s\n', label);
    P = build_problem(cfg);  f = @(x) cost_function(x, P);
    nd = cfg.null.angles_deg;
    % reference designs
    wU = synthesize_weights('uniform', cfg, a.steer_deg);
    wC = synthesize_weights('chebyshev', cfg, a.steer_deg);
    wB = wC;  if ~isempty(nd), wB = null_steering(wC, d, nd, a.steer_deg); end
    po = cfg.opt.pso;  go = cfg.opt.ga;
    if cfg.opt.warmStart
        po.initial = weights_to_x(wB, P);  go.initial = po.initial;
        fprintf('  warm start: injecting the (null-steered) %s reference into the initial swarm/population\n', 'Dolph-Chebyshev');
    end
    t0 = tic;  rP = optimize_pso(f, P.lb, P.ub, po, cfg.opt.seed);  tP = toc(t0);
    t0 = tic;  rG = optimize_ga(f, P.lb, P.ub, go, cfg.opt.seed);   tG = toc(t0);
    [wP, posP] = x_to_design(rP.x, P);  [wG, posG] = x_to_design(rG.x, P);
    names = {'Uniform', 'Chebyshev reference', 'PSO', 'GA'};
    Wl = {wU, wB, wP, wG};  Pos = {d, d, posP, posG};  Mm = cell(1, 4);
    if ~P.varSpacing, Pos = {d, d, d, d}; end
    for k = 1:4, Mm{k} = analyze_array(Wl{k}, Pos{k}, a.element, theta, nd); end
    names{2} = 'Chebyshev ref.';  if ~isempty(nd), names{2} = 'Chebyshev ref. + nulls'; end
    fprintf('  PSO: J = %.3f dB (%d evaluations, %.1f s) | GA: J = %.3f dB (%d evaluations, %.1f s)\n', rP.J, rP.nEval, tP, rG.J, rG.nEval, tG);
    fprintf('  Constraints: HPBW <= %.2f deg, sidelobe region outside +/-%.1f deg of %.1f deg, pointing tol. %.1f deg', ...
            cfg.opt.maxHPBW_deg, cfg.opt.maxFNBW_deg/2, a.steer_deg, cfg.opt.pointTol_deg);
    if ~isempty(nd), fprintf(', nulls <= %.0f dB', cfg.null.target_dB); end
    fprintf('\n');
    print_metrics_table(names, Mm, ~isempty(nd));
    if P.varSpacing
        for k = 3:4
            sp = diff(Pos{k});
            fprintf('  %s spacing: min %.3f, max %.3f, mean %.3f lambda, aperture %.2f lambda\n', names{k}, min(sp), max(sp), mean(sp), Pos{k}(end) - Pos{k}(1));
        end
    end
    S = struct('label', label, 'P', P, 'names', {names}, 'w', {Wl}, 'pos', {Pos}, 'metrics', {Mm}, 'pso', rP, 'ga', rG, 'nullDeg', nd);
end

function plot_scenario(cfg, S, theta, tag, base)
    a = cfg.array;  d = a.d_lambda;  fl = cfg.out.floor_dB;
    DB = zeros(numel(S.w), numel(theta));
    for k = 1:numel(S.w), DB(k, :) = pattern_dB(S.w{k}, S.pos{k}, a.element, theta, false); end
    fig = make_figure(cfg, ['Optimisation ' tag ' - patterns']);
    plot_cartesian(axes('Parent', fig), theta, DB, S.names, ['Scenario ' S.label], fl, a.steer_deg, S.nullDeg);
    save_figure(fig, cfg, sprintf('%02d_opt%s_patterns', base, tag));
    fig = make_figure(cfg, ['Optimisation ' tag ' - polar'], [100 100 760 760]);
    plot_polar_pattern(axes('Parent', fig), theta, DB(3:4, :), S.names(3:4), ['Polar pattern, scenario ' tag], -40);
    save_figure(fig, cfg, sprintf('%02d_opt%s_polar', base+1, tag));
    fig = make_figure(cfg, ['Optimisation ' tag ' - convergence']);
    plot_convergence(axes('Parent', fig), {S.pso.history, S.ga.history}, {'PSO', 'GA'}, ['Convergence (best penalised PSLL), scenario ' tag]);
    save_figure(fig, cfg, sprintf('%02d_opt%s_convergence', base+2, tag));
    [~, kb] = min([S.pso.J, S.ga.J]);  wbest = S.w{2 + kb};
    fig = make_figure(cfg, ['Optimisation ' tag ' - 3D'], [100 100 760 700]);
    plot_3d_pattern(axes('Parent', fig), wbest, S.pos{2 + kb}, a.element, ['3-D pattern of best ' S.names{2+kb} ' design (scenario ' tag ')'], fl);
    save_figure(fig, cfg, sprintf('%02d_opt%s_3d_best', base+3, tag));
    export_weights(fullfile(cfg.out.dir, ['weights_opt' tag '_best.csv']), wbest, S.pos{2 + kb});
end

function export_weights(file, w, pos)
% Write element index, amplitude (normalised) and phase [deg] to CSV.
    fid = fopen(file, 'w');
    if fid < 0, warning('run_project:csv', 'Cannot write %s', file); return; end
    fprintf(fid, 'element,amplitude,phase_deg,position_lambda\n');
    pos = element_positions(numel(w), pos);                  % scalar spacing or explicit positions [wavelengths]
    a = abs(w) / max(abs(w));
    ph = angle(w * conj(w(1)/abs(w(1)))) * 180/pi;
    for n = 1:numel(w), fprintf(fid, '%d,%.6f,%.4f,%.5f\n', n, a(n), ph(n), pos(n)); end
    fclose(fid);
end
