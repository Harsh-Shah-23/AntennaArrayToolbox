function fig = array_gui(visible)
% Interactive front end of the conventional array application. The GUI only reads inputs, calls the calculation
% functions in src/conventional (array_build_design, array_evaluate, array_apply_nulls, array_optimize,
% array_compare_techniques, array_export_results) and draws the results.
% Workflow: Generate Array -> Calculate Radiation Pattern -> Steer Beam / Generate Nulls -> Run PSO / Run GA ->
% Compare Excitation Techniques -> Export Results.
    if nargin < 1, visible = 'on'; end
    here = fileparts(mfilename('fullpath'));
    addpath(here);  setup_paths('conventional');
    c0 = default_config();
    fig = figure('Name', 'Conventional array - synthesis and optimisation', 'NumberTitle', 'off', 'MenuBar', 'none', ...
                 'Position', [20 20 1500 860], 'Color', [0.96 0.96 0.96], 'Visible', visible);
    bg = get(fig, 'Color');
    fields = {'Elements N', num2str(c0.array.N); 'Spacing d [wavelengths]', num2str(c0.array.d_lambda); ...
              'Frequency f0 [GHz]', num2str(c0.array.f0_Hz/1e9); 'Steering angle [deg]', num2str(c0.array.steer_deg); ...
              'Desired PSLL [dB below peak]', num2str(c0.synth.cheb_SLL_dB); 'Taylor n-bar', num2str(c0.synth.taylor_nbar); ...
              'Custom amplitudes (N values)', ''; 'Custom phases [deg] (N values)', ''; ...
              'Multi-beam angles [deg]', num2str(c0.multibeam.angles_deg); 'Null angles [deg]', num2str(c0.null.angles_deg); ...
              'Null depth target [dB]', num2str(c0.null.target_dB); 'Max HPBW [deg]', num2str(c0.opt.maxHPBW_deg); ...
              'Max first-null BW [deg]', num2str(c0.opt.maxFNBW_deg); 'Min spacing [wavelengths]', num2str(c0.opt.dMin_lambda); ...
              'Max spacing [wavelengths]', num2str(c0.opt.dMax_lambda); 'PSO iterations', num2str(c0.opt.pso.nIter); ...
              'GA generations', num2str(c0.opt.ga.nGen); 'Swarm / population size', num2str(c0.opt.pso.nParticles); ...
              'Random seed', num2str(c0.opt.seed)};
    popups = {'Element type', {'isotropic', 'dipole'}; 'Excitation technique', {'uniform', 'binomial', 'chebyshev', 'taylor', 'custom', 'multibeam'}; ...
              'Optimise phases', {'amplitude + phase', 'amplitude only'}; 'Element spacing in optimisation', {'fixed', 'uniform (1 variable)', 'non-uniform (N-1)'}};
    nF = size(fields, 1);  nP = size(popups, 1);  nItems = nF + nP;  rows = ceil(nItems/2);
    h.edit = zeros(1, nF);  h.popup = zeros(1, nP);
    for i = 1:nItems
        col = floor((i-1)/rows);  row = mod(i-1, rows);
        x = 10 + col*245;  y = 830 - row*27;
        if i <= nF
            uicontrol(fig, 'Style', 'text', 'String', fields{i, 1}, 'Position', [x y 150 18], 'HorizontalAlignment', 'left', 'BackgroundColor', bg, 'FontSize', 8);
            h.edit(i) = uicontrol(fig, 'Style', 'edit', 'String', fields{i, 2}, 'Position', [x+152 y-2 80 22], 'BackgroundColor', 'w');
        else
            k = i - nF;
            uicontrol(fig, 'Style', 'text', 'String', popups{k, 1}, 'Position', [x y 150 18], 'HorizontalAlignment', 'left', 'BackgroundColor', bg, 'FontSize', 8);
            h.popup(k) = uicontrol(fig, 'Style', 'popupmenu', 'String', popups{k, 2}, 'Position', [x+152 y-2 80 22], 'BackgroundColor', 'w');
        end
    end
    set(h.popup(2), 'Value', 3);
    yb = 830 - rows*27 - 40;
    names = {'Generate Array', 'Calculate Radiation Pattern', 'Steer Beam', 'Generate Nulls', 'Run PSO', 'Run GA', 'Compare Excitation Techniques', 'Export Results'};
    actions = {'array', 'pattern', 'steer', 'nulls', 'pso', 'ga', 'compare', 'export'};
    h.btn = zeros(1, 8);
    for i = 1:8
        col = mod(i-1, 2);  row = floor((i-1)/2);
        h.btn(i) = uicontrol(fig, 'Style', 'pushbutton', 'String', names{i}, 'Position', [10 + col*245, yb - row*32, 238, 28]);
        set(h.btn(i), 'Callback', @(~, ~) run_action(fig, actions{i}));
    end
    yb = yb - 4*32 - 10;
    h.status = uicontrol(fig, 'Style', 'text', 'String', 'Ready.', 'Position', [10 yb 480 20], 'HorizontalAlignment', 'left', 'BackgroundColor', bg);
    h.info = uicontrol(fig, 'Style', 'listbox', 'String', {''}, 'Position', [10 yb-150 480 145], 'FontName', 'Courier', 'FontSize', 8, 'BackgroundColor', 'w');
    uicontrol(fig, 'Style', 'text', 'String', 'Excitation coefficients (element, position [lambda], amplitude, phase [deg])', 'Position', [10 yb-172 480 18], ...
              'HorizontalAlignment', 'left', 'BackgroundColor', bg, 'FontSize', 8);
    h.table = uicontrol(fig, 'Style', 'listbox', 'String', {''}, 'Position', [10 10 480 max(yb-185, 60)], 'FontName', 'Courier', 'FontSize', 8, 'BackgroundColor', 'w');
    px = [510 840 1170];  py = [500 90];  w = 310;  hgt = 300;
    h.ax.geom = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(1)+20 py(1) w-20 hgt]);
    h.ax.polar = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(2) py(1) w hgt]);
    h.ax.d3 = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(3) py(1) w hgt]);
    h.ax.cart = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(1)+30 py(2) 2*w-20 hgt-40]);
    h.ax.conv = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(3)+30 py(2) w-30 hgt-40]);
    h.design = [];  h.ev = [];
    guidata(fig, h);
end

function cfg = read_cfg(fig)
    h = guidata(fig);
    num = @(i) str2double(get(h.edit(i), 'String'));
    cfg = default_config();
    cfg.array.N = num(1);  cfg.array.d_lambda = num(2);  cfg.array.f0_Hz = num(3) * 1e9;  cfg.array.steer_deg = num(4);
    sll = num(5);  cfg.synth.cheb_SLL_dB = sll;  cfg.synth.taylor_SLL_dB = sll;  cfg.synth.taylor_nbar = num(6);
    cfg.synth.custom_amp = parse_list(get(h.edit(7), 'String'));
    cfg.synth.custom_phase_deg = parse_list(get(h.edit(8), 'String'));
    cfg.multibeam.angles_deg = parse_list(get(h.edit(9), 'String'));
    cfg.null.angles_deg = parse_list(get(h.edit(10), 'String'));  cfg.null.target_dB = num(11);
    cfg.opt.maxHPBW_deg = num(12);  cfg.opt.maxFNBW_deg = num(13);  cfg.opt.dMin_lambda = num(14);  cfg.opt.dMax_lambda = num(15);
    cfg.opt.pso.nIter = num(16);  cfg.opt.ga.nGen = num(17);
    cfg.opt.pso.nParticles = num(18);  cfg.opt.ga.popSize = num(18);  cfg.opt.seed = num(19);
    if any(isnan(arrayfun(num, [1:6 11:19]))), error('array_gui:parse', 'All numeric fields must contain numbers.'); end
    if ~isnan(sll), cfg.opt.targetPSLL_dB = -abs(sll); end
    el = get(h.popup(1), 'String');  cfg.array.element = el{get(h.popup(1), 'Value')};
    cfg.opt.optimizePhase = get(h.popup(3), 'Value') == 1;
    modes = {'none', 'uniform', 'nonuniform'};  cfg.opt.spacingMode = modes{get(h.popup(4), 'Value')};
    cfg.opt.symmetricAmplitude = false;
    cfg.out.visible = 'off';
    cfg = validate_config(cfg);
end

function x = parse_list(s)
    s = strtrim(regexprep(s, '[,;]', ' '));
    if isempty(s), x = []; else, x = str2double(strsplit(s)); end
    if any(isnan(x)), error('array_gui:parse', 'Lists must contain numbers separated by spaces.'); end
end

function t = technique(fig)
    h = guidata(fig);  items = get(h.popup(2), 'String');  t = items{get(h.popup(2), 'Value')};
end

function run_action(fig, action)
    h = guidata(fig);
    try
        cfg = read_cfg(fig);
        switch action
            case 'array',   design = array_build_design(cfg, technique(fig));  show(fig, cfg, design, 'Array generated.');
            case 'pattern', design = current_design(fig, cfg);  show(fig, cfg, design, 'Radiation pattern calculated.');
            case 'steer',   design = array_build_design(cfg, technique(fig));
                            if strcmp(technique(fig), 'custom'), error('array_gui:custom', 'A custom excitation is not steered: edit the phases instead.'); end
                            show(fig, cfg, design, sprintf('Beam steered to %g deg.', cfg.array.steer_deg));
            case 'nulls',   design = array_apply_nulls(array_build_design(cfg, technique(fig)), cfg);  show(fig, cfg, design, 'Nulls generated.');
            case {'pso', 'ga'}, optimise(fig, cfg, action);
            case 'compare', compare(fig, cfg);
            case 'export',  export(fig, cfg);
        end
    catch err
        set(h.status, 'String', ['Error: ' err.message]);
    end
    drawnow;
end

function design = current_design(fig, cfg)
    h = guidata(fig);
    if isempty(h.design), design = array_build_design(cfg, technique(fig)); else, design = h.design; end
end

function show(fig, cfg, design, msg)
    h = guidata(fig);
    ev = array_evaluate(design, cfg);
    h.design = design;  h.ev = ev;  guidata(fig, h);
    draw_geometry(h.ax.geom, design);
    plot_cartesian(h.ax.cart, ev.theta, ev.dB, {design.name}, 'Normalised array factor', -60, cfg.array.steer_deg, cfg.null.angles_deg);
    plot_polar_pattern(h.ax.polar, ev.theta, ev.dB, {design.name}, 'Polar pattern', -40);
    plot_3d_pattern(h.ax.d3, design.w, design.pos, cfg.array.element, '3-D pattern', -40);
    set(h.table, 'String', table_lines(design), 'Value', 1);
    set(h.info, 'String', metric_lines({design.name}, {ev.metrics}), 'Value', 1);
    set(h.status, 'String', msg);
end

function optimise(fig, cfg, method)
    h = guidata(fig);
    set(h.status, 'String', ['Running ' upper(method) ' ...']);  drawnow;
    start = [];
    if ~isempty(h.design), start = h.design; end
    if ~isempty(cfg.null.angles_deg) && ~isempty(start) && ~strcmp(start.technique, 'multibeam'), start = array_apply_nulls(start, cfg); end
    r = array_optimize(cfg, method, start);
    show(fig, cfg, r.design, sprintf('%s finished: J = %.2f dB (%d evaluations).', upper(method), r.J, r.nEval));
    h = guidata(fig);
    plot_convergence(h.ax.conv, {r.history}, {upper(method)}, 'Convergence (best penalised PSLL)');
    h.history = r.history;  h.historyName = upper(method);  guidata(fig, h);
end

function compare(fig, cfg)
    h = guidata(fig);
    C = array_compare_techniques(cfg);
    dB = zeros(numel(C.names), numel(C.eval{1}.theta));
    M = cell(1, numel(C.names));
    for k = 1:numel(C.names), dB(k, :) = C.eval{k}.dB;  M{k} = C.eval{k}.metrics; end
    plot_cartesian(h.ax.cart, C.eval{1}.theta, dB, C.names, 'Comparison of excitation techniques', -60, cfg.array.steer_deg, cfg.null.angles_deg);
    plot_polar_pattern(h.ax.polar, C.eval{1}.theta, dB, C.names, 'Polar comparison', -40);
    set(h.info, 'String', metric_lines(C.names, M), 'Value', 1);
    set(h.status, 'String', sprintf('%d techniques compared.', numel(C.names)));
end

function export(fig, cfg)
    h = guidata(fig);
    if isempty(h.design), error('array_gui:export', 'Generate an array first.'); end
    here = fileparts(mfilename('fullpath'));
    d = fullfile(here, 'results', 'array_gui_export');
    array_export_results(d, h.design, h.ev, regexprep(lower(h.design.name), '[^a-z0-9]+', '_'));
    set(h.status, 'String', ['Exported to ' d]);
    unused = cfg; %#ok<NASGU>
end

function draw_geometry(ax, design)
    axes(ax);  cla(ax);  hold(ax, 'on');
    a = abs(design.w) / max(abs(design.w));
    for n = 1:numel(a)
        plot(ax, design.pos(n), 0, 'o', 'MarkerSize', 4 + 10*a(n), 'MarkerFaceColor', [0 0.447 0.741], 'MarkerEdgeColor', [0 0 0.4]);
    end
    ylim(ax, [-1 1]);  grid(ax, 'on');  box(ax, 'on');
    xlabel(ax, 'position [\lambda]');  set(ax, 'YTick', []);
    title(ax, 'Array geometry (marker size = amplitude)');
    hold(ax, 'off');
end

function L = table_lines(design)
    w = design.w;  a = abs(w) / max(abs(w));  ph = angle(w * conj(w(1)/abs(w(1)))) * 180/pi;
    L = cell(1, numel(w));
    for n = 1:numel(w), L{n} = sprintf('%3d  %+8.3f  %6.3f  %+8.2f', n, design.pos(n), a(n), ph(n)); end
end

function L = metric_lines(names, M)
    L = {};
    for k = 1:numel(names)
        m = M{k};
        if isinf(m.PSLL_dB), ps = 'none'; else, ps = sprintf('%.2f dB', m.PSLL_dB); end
        L{end+1} = names{k};                                                              %#ok<AGROW>
        L{end+1} = sprintf('  beam %.2f deg  PSLL %s  D %.2f dBi', m.peak_deg, ps, m.D_dBi); %#ok<AGROW>
        L{end+1} = sprintf('  HPBW %.2f deg  FNBW %.2f deg', m.HPBW_deg, m.FNBW_deg);      %#ok<AGROW>
        if ~isempty(m.null_dB), L{end+1} = ['  null depths [dB] ' mat2str(round(m.null_dB*10)/10)]; end %#ok<AGROW>
    end
end
