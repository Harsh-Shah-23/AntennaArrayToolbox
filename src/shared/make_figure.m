function fig = make_figure(cfg, name, pos)
% MAKE_FIGURE  Create a figure honouring cfg.out.visible.
    if nargin < 3, pos = [100 100 900 560]; end
    fig = figure('Name', name, 'NumberTitle', 'off', 'Visible', cfg.out.visible, 'Color', 'w', 'Position', pos);
end
