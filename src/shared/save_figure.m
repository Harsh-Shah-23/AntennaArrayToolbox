function save_figure(fig, cfg, name)
% SAVE_FIGURE  Save a figure as PNG (150 dpi) in cfg.out.dir when cfg.out.saveFigures is true.
    if ~cfg.out.saveFigures, return; end
    if ~exist(cfg.out.dir, 'dir'), mkdir(cfg.out.dir); end
    file = fullfile(cfg.out.dir, [name '.png']);
    try
        print(fig, file, '-dpng', '-r150');
    catch err
        warning('save_figure:fail', 'Could not save %s (%s).', file, err.message);
    end
end
