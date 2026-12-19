function make_gui_screenshots()
% Render the plot panels of both GUIs to docs/images (headless Octave).
% The gnuplot backend cannot rasterise uicontrol widgets, so the panels are redrawn with the same plotting
% functions on a plain figure; the PNGs show the plot panels only. In MATLAB, capture the live window instead.
    here = fileparts(fileparts(mfilename('fullpath')));
    addpath(here);
    out = fullfile(here, 'docs', 'images');
    if ~exist(out, 'dir'), mkdir(out); end

    fig = array_gui('off');  h = guidata(fig);
    set(h.edit(16), 'String', '150');  set(h.edit(18), 'String', '40');
    feval(get(h.btn(1), 'Callback'), [], []);            % Generate Array
    feval(get(h.btn(4), 'Callback'), [], []);            % Generate Nulls
    feval(get(h.btn(5), 'Callback'), [], []);            % Run PSO
    h = guidata(fig);  d = h.design;  ev = h.ev;
    cfg = default_config();
    f2 = panel_figure();
    axg = axes('Position', [0.05 0.58 0.28 0.33]);  hold(axg, 'on');
    for n = 1:numel(d.w), plot(axg, d.pos(n), 0, 'o', 'MarkerSize', 4 + 10*abs(d.w(n))/max(abs(d.w)), 'MarkerFaceColor', [0 0.447 0.741]); end
    ylim(axg, [-1 1]);  grid(axg, 'on');  set(axg, 'YTick', []);  xlabel(axg, 'position [\lambda]');  title(axg, 'Array geometry (marker size = amplitude)');
    plot_polar_pattern(axes('Position', [0.37 0.52 0.28 0.44]), ev.theta, ev.dB, {d.name}, 'Polar pattern', -40);
    plot_3d_pattern(axes('Position', [0.69 0.52 0.28 0.44]), d.w, d.pos, cfg.array.element, '3-D pattern', -40);
    plot_cartesian(axes('Position', [0.05 0.08 0.45 0.34]), ev.theta, ev.dB, {}, ['Array factor: ' d.name], -60, cfg.array.steer_deg, cfg.null.angles_deg);
    plot_convergence(axes('Position', [0.58 0.08 0.38 0.34]), {h.history}, {h.historyName}, 'Convergence (best penalised PSLL)');
    print(f2, fullfile(out, 'array_gui_panels.png'), '-dpng', '-r80');  close(f2);  close(fig);

    fig = espar_gui('off');  h = guidata(fig);
    for i = [1 2 4 5 6 7], feval(get(h.btn(i), 'Callback'), [], []); end
    h = guidata(fig);  model = h.model;  a = h.cases(end).analysis;
    f2 = panel_figure();
    col = [0.05 0.37 0.69];  w = 0.27;
    espar_plot_geometry(axes('Position', [col(1) 0.56 w 0.36]), model, a.X);
    dB = zeros(numel(h.cases), numel(a.phi_deg));
    for i = 1:numel(h.cases), dB(i, :) = h.cases(i).analysis.pattern_dB.'; end
    espar_plot_polar(axes('Position', [col(2) 0.52 w 0.44]), a.phi_deg, dB, {h.cases.name}, 'Polar pattern comparison', -30);
    espar_plot_3d(axes('Position', [col(3) 0.52 w 0.44]), model, a.I, '3-D pattern', -25);
    espar_plot_azimuth(axes('Position', [col(1) 0.10 w 0.30]), a.phi_deg, dB, {}, 'Azimuth pattern comparison', -30, []);
    espar_plot_currents(axes('Position', [col(2) 0.10 w 0.30]), a.I);
    plot_convergence(axes('Position', [col(3) 0.10 w 0.30]), {h.history}, {h.historyName}, 'Convergence (best cost J)');
    print(f2, fullfile(out, 'espar_gui_panels.png'), '-dpng', '-r80');  close(f2);  close(fig);
end

function f = panel_figure()
    f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1400 820]);
end
