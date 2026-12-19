function fig = espar_gui(visible)
% Interactive front end of the ESPAR application (independent of array_gui). Works in MATLAB and Octave.
% Typical use: Generate ESPAR Geometry -> Calculate Induced Currents -> Generate Radiation Pattern ->
% Optimize Beam Direction / Run PSO / Run GA -> Compare Radiation Patterns -> Export Results.
    if nargin < 1, visible = 'on'; end
    here = fileparts(mfilename('fullpath'));
    addpath(here);  setup_paths('espar');
    c0 = espar_default_config();  e = c0.espar;
    fig = figure('Name', 'ESPAR antenna - modelling and optimisation', 'NumberTitle', 'off', 'MenuBar', 'none', ...
                 'Position', [30 30 1400 820], 'Color', [0.96 0.96 0.96], 'Visible', visible);
    bg = get(fig, 'Color');
    labels = {'Frequency f0 [GHz]', 'Parasitic elements N', 'Radial distance [wavelengths]', 'First element azimuth [deg]', ...
              'Dipole length [wavelengths]', 'Wire radius [wavelengths]', 'Desired beam direction [deg]', ...
              'Null directions [deg] (blank = none)', 'Reactance minimum [ohm]', 'Reactance maximum [ohm]', ...
              'Discrete states (if discrete)', 'Parasitic reactances [ohm]', 'Impedance file (imported model)', 'Random seed'};
    vals = {num2str(e.f0_Hz/1e9), num2str(e.geom.nPar), num2str(e.geom.r_lambda), num2str(e.geom.startAngle_deg), ...
            num2str(e.geom.L_lambda), num2str(e.geom.a_lambda), num2str(e.steer.phi0_deg), num2str(e.null.angles_deg), ...
            num2str(e.loads.Xmin), num2str(e.loads.Xmax), num2str(e.loads.nStates), '0', '', num2str(e.opt.seed)};
    y = 790;  h.edit = zeros(1, numel(labels));
    for i = 1:numel(labels)
        uicontrol(fig, 'Style', 'text', 'String', labels{i}, 'Position', [10 y 190 18], 'HorizontalAlignment', 'left', 'BackgroundColor', bg);
        h.edit(i) = uicontrol(fig, 'Style', 'edit', 'String', vals{i}, 'Position', [205 y-2 125 22], 'BackgroundColor', 'w');
        y = y - 27;
    end
    popups = {'Impedance model', {'MoM (built in)', 'Imported matrix'}; 'Reactance type', {'Continuous', 'Discrete'}; ...
              'Optimisation method', {'PSO', 'GA'}; 'Objective', {'direction', 'maxgain', 'sidelobe', 'null', 'unwanted'}};
    h.popup = zeros(1, 4);
    for i = 1:4
        uicontrol(fig, 'Style', 'text', 'String', popups{i, 1}, 'Position', [10 y 190 18], 'HorizontalAlignment', 'left', 'BackgroundColor', bg);
        h.popup(i) = uicontrol(fig, 'Style', 'popupmenu', 'String', popups{i, 2}, 'Position', [205 y-2 125 22], 'BackgroundColor', 'w');
        y = y - 27;
    end
    names = {'Generate ESPAR Geometry', 'Calculate Induced Currents', 'Generate Radiation Pattern', 'Optimize Beam Direction', ...
             'Run PSO', 'Run GA', 'Compare Radiation Patterns', 'Export Results'};
    actions = {'geometry', 'currents', 'pattern', 'direction', 'pso', 'ga', 'compare', 'export'};
    h.btn = zeros(1, 8);
    for i = 1:8
        col = mod(i-1, 2);  row = floor((i-1)/2);
        h.btn(i) = uicontrol(fig, 'Style', 'pushbutton', 'String', names{i}, 'Position', [10 + col*163, y - 5 - row*32, 158, 28]);
        set(h.btn(i), 'Callback', @(~, ~) run_action(fig, actions{i}));
    end
    y = y - 4*32 - 20;
    h.status = uicontrol(fig, 'Style', 'text', 'String', 'Ready.', 'Position', [10 y 320 20], 'HorizontalAlignment', 'left', 'BackgroundColor', bg);
    h.info = uicontrol(fig, 'Style', 'listbox', 'String', {''}, 'Position', [10 10 320 max(y-14, 60)], 'FontName', 'Courier', 'FontSize', 8, 'BackgroundColor', 'w');
    px = [360 705 1050];  py = [455 80];  w = 320;  hgt = 300;
    h.ax.geom = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(1) py(1) w hgt]);
    h.ax.polar = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(2) py(1) w hgt]);
    h.ax.d3 = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(3) py(1) w hgt]);
    h.ax.cart = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(1)+30 py(2) w-30 hgt-30]);
    h.ax.cur = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(2)+30 py(2) w-30 hgt-30]);
    h.ax.conv = axes('Parent', fig, 'Units', 'pixels', 'Position', [px(3)+30 py(2) w-30 hgt-30]);
    h.model = [];  h.key = [];  h.cases = struct('name', {}, 'analysis', {});
    h.cfg = c0;
    guidata(fig, h);
end

function cfg = read_cfg(fig)
    h = guidata(fig);
    v = @(i) str2double(get(h.edit(i), 'String'));
    cfg = espar_default_config();  e = cfg.espar;
    e.f0_Hz = v(1) * 1e9;  e.geom.nPar = v(2);  e.geom.r_lambda = v(3);  e.geom.startAngle_deg = v(4);
    e.geom.L_lambda = v(5);  e.geom.a_lambda = v(6);  e.steer.phi0_deg = v(7);
    e.null.angles_deg = parse_list(get(h.edit(8), 'String'));
    e.loads.Xmin = v(9);  e.loads.Xmax = v(10);  e.loads.nStates = v(11);
    e.opt.seed = v(14);
    e.loads.discrete = get(h.popup(2), 'Value') == 2;
    items = {'pso', 'ga'};  e.opt.method = items{get(h.popup(3), 'Value')};
    obj = get(h.popup(4), 'String');  e.opt.objective = obj{get(h.popup(4), 'Value')};
    if get(h.popup(1), 'Value') == 2
        e.model.source = 'imported';  e.model.zFile = strtrim(get(h.edit(13), 'String'));
    end
    if any(isnan(arrayfun(v, [1:7 9:11 14])))
        error('espar_gui:parse', 'All numeric fields must contain numbers.');
    end
    cfg.espar = e;  cfg.out.visible = 'off';
    cfg = espar_validate_config(cfg);
end

function x = parse_list(s)
    s = strtrim(regexprep(s, '[,;]', ' '));
    if isempty(s), x = []; else, x = str2double(strsplit(s)); end
    if any(isnan(x)), error('espar_gui:parse', 'Angle lists must contain numbers.'); end
end

function [model, cfg] = ensure_model(fig, forceRebuild)
    h = guidata(fig);  cfg = read_cfg(fig);
    e = cfg.espar;
    key = {e.f0_Hz, e.geom, e.model, e.circuit, e.grid, e.loads.discrete, e.loads.nStates};
    if forceRebuild || isempty(h.model) || ~isequal(key, h.key)
        set(h.status, 'String', 'Building impedance matrix and far-field operator ...');  drawnow;
        h.model = espar_build_model(cfg);  h.key = key;
        guidata(fig, h);
    end
    h.model.cfg = cfg;
    model = h.model;
end

function X = current_reactances(fig, model)
    h = guidata(fig);
    x = parse_list(get(h.edit(12), 'String'));
    if isempty(x), x = 0; end
    if numel(x) == 1, x = x * ones(1, model.geom.nPar); end
    if numel(x) ~= model.geom.nPar, error('espar_gui:size', 'Enter %d reactances (or one value for all).', model.geom.nPar); end
    X = x(:);
end

function run_action(fig, action)
    h = guidata(fig);
    try
        switch action
            case 'geometry',  act_geometry(fig);
            case 'currents',  act_currents(fig);
            case 'pattern',   act_pattern(fig);
            case 'direction', act_optimize(fig, [], 'direction');
            case 'pso',       act_optimize(fig, 'pso', []);
            case 'ga',        act_optimize(fig, 'ga', []);
            case 'compare',   act_compare(fig);
            case 'export',    act_export(fig);
        end
    catch err
        set(h.status, 'String', ['Error: ' err.message]);
    end
    drawnow;
end

function act_geometry(fig)
    h = guidata(fig);
    model = ensure_model(fig, true);  h = guidata(fig);
    set(h.edit(12), 'String', num2str(zeros(1, model.geom.nPar)));
    espar_plot_geometry(h.ax.geom, model, zeros(model.geom.nPar, 1));
    Z = model.Zant;
    set(h.info, 'String', {sprintf('%s impedance matrix, %dx%d', model.source, size(Z, 1), size(Z, 2)), ...
        sprintf('Z11 = %.1f %+.1fj ohm', real(Z(1, 1)), imag(Z(1, 1))), ...
        sprintf('|Z12| = %.1f ohm (driven-parasitic)', abs(Z(1, 2))), ...
        sprintf('|Z23| = %.1f ohm (neighbours)', abs(Z(2, 3))), ...
        sprintf('lambda = %.1f mm, r = %.1f mm', model.geom.lambda*1e3, model.geom.r*1e3)}, 'Value', 1);
    set(h.status, 'String', 'Geometry and impedance matrix generated.');
end

function act_currents(fig)
    model = ensure_model(fig, false);  h = guidata(fig);
    X = current_reactances(fig, model);
    a = espar_analyze(model, X, []);
    espar_plot_currents(h.ax.cur, a.I);
    espar_plot_geometry(h.ax.geom, model, X);
    set(h.info, 'String', info_lines(a, model), 'Value', 1);
    set(h.status, 'String', 'Induced currents calculated.');
end

function act_pattern(fig)
    [model, cfg] = ensure_model(fig, false);  h = guidata(fig);
    X = current_reactances(fig, model);
    show_result(fig, model, cfg, espar_analyze(model, X, cfg.espar.null.angles_deg), 'manual reactances');
    set(h.status, 'String', 'Radiation pattern generated.');
end

function act_optimize(fig, method, objective)
    [model, cfg] = ensure_model(fig, false);  h = guidata(fig);
    if isempty(method), method = cfg.espar.opt.method; end
    if isempty(objective), objective = cfg.espar.opt.objective; end
    set(h.status, 'String', sprintf('Running %s (%s objective) ...', upper(method), objective));  drawnow;
    r = espar_optimize(model, method, objective, cfg.espar.steer.phi0_deg);
    set(h.edit(12), 'String', num2str(round(r.X.' * 100) / 100));
    a = espar_analyze(model, r.X, cfg.espar.null.angles_deg);
    show_result(fig, model, cfg, a, sprintf('%s %s', upper(method), objective));
    plot_convergence(h.ax.conv, {r.history}, {upper(method)}, 'Convergence (best cost J)');
    h = guidata(fig);  h.history = r.history;  h.historyName = upper(method);  guidata(fig, h);
    set(h.status, 'String', sprintf('%s finished: J = %.2f, beam at %.1f deg.', upper(method), r.J, a.peak_deg));
end

function show_result(fig, model, cfg, a, name)
    h = guidata(fig);  fl = -30;
    espar_plot_geometry(h.ax.geom, model, a.X);
    espar_plot_polar(h.ax.polar, a.phi_deg, a.pattern_dB.', {name}, 'Polar pattern', fl);
    espar_plot_3d(h.ax.d3, model, a.I, '3-D pattern', -25);
    espar_plot_azimuth(h.ax.cart, a.phi_deg, a.pattern_dB.', {name}, 'Azimuth pattern', fl, cfg.espar.steer.phi0_deg);
    espar_plot_currents(h.ax.cur, a.I);
    set(h.info, 'String', info_lines(a, model), 'Value', 1);
    idx = find(strcmp({h.cases.name}, name), 1);
    if isempty(idx), idx = numel(h.cases) + 1; end
    h.cases(idx).name = name;  h.cases(idx).analysis = a;
    guidata(fig, h);
end

function act_compare(fig)
    h = guidata(fig);
    if numel(h.cases) < 2, error('espar_gui:compare', 'Generate or optimise at least two patterns first.'); end
    dB = zeros(numel(h.cases), numel(h.cases(1).analysis.phi_deg));
    for i = 1:numel(h.cases), dB(i, :) = h.cases(i).analysis.pattern_dB.'; end
    espar_plot_azimuth(h.ax.cart, h.cases(1).analysis.phi_deg, dB, {h.cases.name}, 'Pattern comparison', -30, []);
    espar_plot_polar(h.ax.polar, h.cases(1).analysis.phi_deg, dB, {h.cases.name}, 'Polar comparison', -30);
    lines = {};
    for i = 1:numel(h.cases)
        a = h.cases(i).analysis;
        lines{end+1} = sprintf('%s: beam %.1f, HPBW %.1f, D %.2f dBi, RG %.2f dBi', h.cases(i).name, a.peak_deg, a.HPBW_deg, a.D_dBi, a.realized_gain_dBi); %#ok<AGROW>
    end
    set(h.info, 'String', lines, 'Value', 1);
    set(h.status, 'String', sprintf('%d patterns compared.', numel(h.cases)));
end

function act_export(fig)
    h = guidata(fig);
    if isempty(h.cases), error('espar_gui:export', 'Nothing to export yet: generate a pattern first.'); end
    model = ensure_model(fig, false);
    here = fileparts(mfilename('fullpath'));
    d = fullfile(here, 'results', 'espar_gui_export');
    for i = 1:numel(h.cases)
        tag = regexprep(lower(h.cases(i).name), '[^a-z0-9]+', '_');
        espar_export_results(d, model, h.cases(i).analysis, tag);
    end
    try, print(fig, fullfile(d, 'espar_gui.png'), '-dpng', '-r110'); catch, end
    set(h.status, 'String', ['Exported to ' d]);
end

function L = info_lines(a, model)
    L = {sprintf('beam %.1f deg  HPBW %.1f deg', a.peak_deg, a.HPBW_deg), ...
         sprintf('PSLL %.1f dB  F/B %.1f dB', a.PSLL_dB, a.FB_dB), ...
         sprintf('D %.2f dBi  gain %.2f dBi', a.D_dBi, a.gain_dBi), ...
         sprintf('realised gain %.2f dBi', a.realized_gain_dBi), ...
         sprintf('rad. efficiency %.3f', a.eta_rad), ...
         sprintf('Zin %.1f %+.1fj ohm  |G| %.2f', real(a.Zin), imag(a.Zin), abs(a.Gamma)), ...
         sprintf('Pacc %.3g mW  Prad %.3g mW', a.Pacc*1e3, a.Prad*1e3)};
    if ~isempty(a.null_dB), L{end+1} = ['nulls [dB] ' mat2str(round(a.null_dB*10)/10)]; end
    for n = 1:model.geom.nPar
        L{end+1} = sprintf('P%d: X %+7.1f ohm  |I| %.2f mA  %+6.1f deg', n, a.X(n), a.I_mag(n+1)*1e3, a.I_phase_deg(n+1)); %#ok<AGROW>
    end
end
