function results = run_espar_project(cfg)
% ESPAR workflow: model, unloaded pattern, beam steering (continuous and discrete reactances), PSO/GA
% optimisation of several objectives, comparison with a conventional linear array, figures and exports.
    cfg = espar_validate_config(cfg);
    e = cfg.espar;  fl = cfg.out.floor_dB;
    dirName = fullfile(cfg.out.dir, 'espar');
    if ~exist(dirName, 'dir'), mkdir(dirName); end
    fprintf('\n=== ESPAR application ===========================================================\n');
    t0 = tic;
    model = espar_build_model(cfg);
    g = model.geom;
    fprintf('f0 = %.3f GHz (lambda = %.1f mm), %d parasitic dipoles on r = %.3f lambda, L = %.3f lambda, a = %.4f lambda\n', ...
            g.f/1e9, g.lambda*1e3, g.nPar, e.geom.r_lambda, e.geom.L_lambda, e.geom.a_lambda);
    fprintf('Impedance matrix: %s (%.1f s). Z_11 = %.1f %+.1fj ohm, |Z_12| = %.1f ohm, |Z_23| = %.1f ohm\n', ...
            model.source, toc(t0), real(model.Zant(1, 1)), imag(model.Zant(1, 1)), abs(model.Zant(1, 2)), abs(model.Zant(2, 3)));
    results.model = model;

    % ---- unloaded (all parasitic gaps shorted) ----
    a0 = espar_analyze(model, zeros(g.nPar, 1), []);
    fprintf('\nParasitic elements shorted (X = 0): D = %.2f dBi, eta = %.3f, Zin = %.1f %+.1fj ohm\n', a0.D_dBi, a0.eta_rad, real(a0.Zin), imag(a0.Zin));
    fig = make_figure(cfg, 'ESPAR geometry', [100 100 560 520]);
    espar_plot_geometry(axes('Parent', fig), model, a0.X);
    save_figure(fig, cfg, 'espar/01_geometry');

    % ---- beam steering ----
    fprintf('\n--- Beam steering by reactance optimisation (continuous, X in [%g, %g] ohm, PSO) ---\n', e.loads.Xmin, e.loads.Xmax);
    ang = e.steer.angles_deg;
    S = espar_steering_sweep(model, ang, 'pso', 1);
    print_steering(ang, S, model);
    results.steering = S;
    DB = zeros(numel(ang), numel(model.phi_deg));  lab = cell(1, numel(ang));
    for i = 1:numel(ang), DB(i, :) = S.analysis{i}.pattern_dB.'; lab{i} = sprintf('%g deg', ang(i)); end
    fig = make_figure(cfg, 'ESPAR steering');
    espar_plot_azimuth(axes('Parent', fig), model.phi_deg, DB, lab, 'ESPAR beam steering, continuous reactances', fl, ang);
    save_figure(fig, cfg, 'espar/02_steering_cartesian');
    fig = make_figure(cfg, 'ESPAR steering polar', [100 100 720 720]);
    espar_plot_polar(axes('Parent', fig), model.phi_deg, DB(1:min(4, end), :), lab(1:min(4, end)), 'ESPAR steering (polar)', fl);
    save_figure(fig, cfg, 'espar/03_steering_polar');

    % ---- discrete reactance states ----
    cd_ = cfg;  cd_.espar.loads.discrete = true;
    md = model;  md.cfg = cd_;
    states = espar_reactance_states(cd_.espar.loads);
    fprintf('\n--- Discrete loading: %d states in [%g, %g] ohm (GA) ---\n', numel(states), states(1), states(end));
    dang = ang(1:min(2, end));
    Dd = zeros(numel(dang), numel(model.phi_deg));  labd = cell(1, numel(dang));
    for i = 1:numel(dang)
        r = espar_optimize(md, 'ga', 'direction', dang(i));
        a = r.analysis;  Dd(i, :) = a.pattern_dB.';
        labd{i} = sprintf('%g deg, discrete', dang(i));
        fprintf('  target %6.1f deg: beam %6.1f deg, realised gain %.2f dBi (continuous: %.2f dBi), X = %s ohm\n', dang(i), a.peak_deg, a.realized_gain_dBi, S.analysis{i}.realized_gain_dBi, mat2str(round(r.X.')));
        results.discrete(i) = struct('phi0', dang(i), 'X', r.X, 'analysis', a);
    end
    fig = make_figure(cfg, 'ESPAR discrete');
    espar_plot_azimuth(axes('Parent', fig), model.phi_deg, [DB(1:numel(dang), :); Dd], [lab(1:numel(dang)), labd], 'Continuous vs discrete reactances', fl, dang);
    save_figure(fig, cfg, 'espar/04_discrete_states');

    % ---- PSO / GA objectives ----
    fprintf('\n--- PSO / GA optimisation, beam at %g deg ---\n', e.steer.phi0_deg);
    phi0 = e.steer.phi0_deg;  nd = e.null.angles_deg;
    objs = {'sidelobe', 'null', 'unwanted'};
    for io = 1:numel(objs)
        ro = struct();
        for im = {'pso', 'ga'}
            r = espar_optimize(model, im{1}, objs{io}, phi0);
            ro.(im{1}) = r;
        end
        results.opt.(objs{io}) = ro;
        fprintf('Objective "%s":\n', objs{io});
        for im = {'pso', 'ga'}
            r = ro.(im{1});  a = espar_analyze(model, r.X, nd);
            fprintf('  %-3s J = %7.2f  beam %6.1f deg, HPBW %5.1f, D %5.2f dBi, PSLL %6.1f dB, F/B %5.1f dB, X = %s', upper(im{1}), r.J, a.peak_deg, a.HPBW_deg, a.D_dBi, a.PSLL_dB, a.FB_dB, mat2str(round(r.X.')));
            if strcmp(objs{io}, 'null'), fprintf(', nulls %s dB', mat2str(round(a.null_dB*10)/10)); end
            fprintf('\n');
        end
        dbs = [ro.pso.analysis.pattern_dB.'; ro.ga.analysis.pattern_dB.'];
        fig = make_figure(cfg, ['ESPAR ' objs{io}]);
        espar_plot_azimuth(axes('Parent', fig), model.phi_deg, [a0.pattern_dB.'; dbs], {'X = 0', 'PSO', 'GA'}, ['Objective: ' objs{io}], fl, [phi0 nd(:).']);
        save_figure(fig, cfg, sprintf('espar/%02d_opt_%s', 4 + io, objs{io}));
    end
    fig = make_figure(cfg, 'ESPAR convergence');
    plot_convergence(axes('Parent', fig), {results.opt.null.pso.history, results.opt.null.ga.history}, {'PSO', 'GA'}, 'Convergence, objective "null" (best cost J)');
    save_figure(fig, cfg, 'espar/08_convergence');

    % ---- best design: currents, polar, 3-D ----
    best = S.analysis{1};
    fig = make_figure(cfg, 'ESPAR currents');
    espar_plot_currents(axes('Parent', fig), best.I);
    save_figure(fig, cfg, 'espar/09_induced_currents');
    fig = make_figure(cfg, 'ESPAR 3-D', [100 100 720 640]);
    espar_plot_3d(axes('Parent', fig), model, best.I, sprintf('3-D pattern, beam at %g deg', ang(1)), -25);
    save_figure(fig, cfg, 'espar/10_pattern_3d');
    espar_export_results(dirName, model, best, 'espar_steer0');
    fprintf('\nBest-steering design (%g deg): Zin = %.1f %+.1fj ohm, |Gamma| = %.2f, eta_rad = %.3f, gain = %.2f dBi, realised gain = %.2f dBi\n', ...
            ang(1), real(best.Zin), imag(best.Zin), abs(best.Gamma), best.eta_rad, best.gain_dBi, best.realized_gain_dBi);

    % ---- comparison with conventional array (optional: needs the conventional code on the path) ----
    if exist('compare_espar_vs_array', 'file') == 2
        fprintf('\n--- Comparison with a 7-element conventional linear array (d = 0.5 lambda, ideal half-wave dipoles) ---\n');
        C = compare_espar_vs_array(model, S.X(:, 1), ang(1));
        ra = C.espar.analysis;
        fprintf('%-26s %8s %8s %9s %8s\n', '', 'HPBW', 'PSLL', 'F/B', 'D [dBi]');
        fprintf('%-26s %8.1f %8.1f %9.1f %8.2f\n', 'ESPAR (optimised)', ra.HPBW_deg, ra.PSLL_dB, ra.FB_dB, ra.D_dBi);
        fprintf('%-26s %8.1f %8.1f %9s %8.2f\n', 'ULA, uniform', C.ula.uniform.HPBW_deg, C.ula.uniform.PSLL_dB, 'mirror', C.ula.uniform.D_dBi);
        fprintf('%-26s %8.1f %8.1f %9s %8.2f\n', 'ULA, Dolph-Chebyshev 30 dB', C.ula.chebyshev.HPBW_deg, C.ula.chebyshev.PSLL_dB, 'mirror', C.ula.chebyshev.D_dBi);
        for i = 1:size(C.table, 1), fprintf('  %-30s ESPAR: %-30s ULA: %s\n', C.table{i, :}); end
        fig = make_figure(cfg, 'ESPAR vs ULA');
        espar_plot_azimuth(axes('Parent', fig), C.phi, [C.espar.pattern_dB; C.ula.uniform.pattern_dB; C.ula.chebyshev.pattern_dB], ...
            {'ESPAR', 'ULA uniform', 'ULA Chebyshev'}, 'ESPAR vs conventional linear array (azimuth plane)', -40, ang(1));
        save_figure(fig, cfg, 'espar/11_comparison_with_array');
        results.comparison = C;
    else
        fprintf('\nComparison with a conventional array skipped (call setup_paths(''all'') to enable).\n');
    end

    % ---- equal-element-count comparison: the same seven MoM dipoles as a phased array ----
    if exist('compare_espar_equal_count', 'file') == 2
        fprintf('\n--- Same elements, same footprint: ESPAR vs a 7-channel phased array of the identical dipoles (beam at %g deg) ---\n', ang(1));
        Ce = compare_espar_equal_count(model, S.X(:, 1), ang(1));
        fprintf('%-30s %4s %9s %8s %8s   %s\n', '', 'RF', 'D [dBi]', 'HPBW', 'PSLL', 'control variables');
        for i = 1:4
            fprintf('%-30s %4d %9.2f %8.1f %8.1f   %s\n', Ce.names{i}, Ce.channels(i), Ce.D_phi0_dBi(i), Ce.HPBW_deg(i), Ce.PSLL_dB(i), Ce.control{i});
        end
        fprintf('Directivity of the ESPAR is %.2f dB below the 7-port bound; see compare_espar_equal_count for the assumptions.\n', Ce.D_bound_dBi - Ce.D_phi0_dBi(1));
        fig = make_figure(cfg, 'ESPAR vs phased ring');
        espar_plot_azimuth(axes('Parent', fig), Ce.phi, Ce.pattern_dB, Ce.names, 'Same seven dipoles: ESPAR vs 7-channel phased array', -30, ang(1));
        save_figure(fig, cfg, 'espar/12_comparison_equal_element_count');
        results.comparisonEqual = Ce;
    end

    if cfg.out.saveData, save(fullfile(dirName, 'espar_results.mat'), 'results'); end
    fprintf('\nTotal time %.1f s. Results written to "%s".\n', toc(t0), dirName);
end

function print_steering(ang, S, model)
    fprintf('%8s %9s %8s %8s %8s %7s %7s %7s %17s %6s\n', 'target', 'beam', 'HPBW', 'D[dBi]', 'RG[dBi]', 'F/B', 'PSLL', '|Gamma|', 'Zin [ohm]', 'method');
    for i = 1:numel(ang)
        a = S.analysis{i};
        how = 'PSO';  if S.rotated(i), how = 'rotated'; end
        fprintf('%8.1f %9.2f %8.1f %8.2f %8.2f %7.1f %7.1f %7.2f %8.1f%+8.1fj %6s\n', ang(i), a.peak_deg, a.HPBW_deg, a.D_dBi, a.realized_gain_dBi, a.FB_dB, a.PSLL_dB, abs(a.Gamma), real(a.Zin), imag(a.Zin), how);
    end
    if S.symmetric, fprintf('(ring is symmetric: solutions at multiples of %g deg are the loads of the first solution relabelled)\n', 360/model.geom.nPar); end
end
