function plot_cartesian(ax, theta_deg, dB, labels, ttl, floor_dB, steer_deg, null_deg)
% PLOT_CARTESIAN  2-D Cartesian pattern(s) in dB. dB is K x M (one row per curve).
    axes(ax); cla(ax); hold(ax, 'on');
    C = get_palette(size(dB, 1));
    for k = 1:size(dB, 1)
        plot(ax, theta_deg, max(dB(k, :), floor_dB - 10), 'Color', C(k, :), 'LineWidth', 1.4);
    end
    if nargin >= 7 && ~isempty(steer_deg)
        for sd = steer_deg(:).', plot(ax, [sd sd], [floor_dB 0], 'k:', 'HandleVisibility', 'off'); end
    end
    if nargin >= 8 && ~isempty(null_deg)
        for i = 1:numel(null_deg)
            plot(ax, [null_deg(i) null_deg(i)], [floor_dB 0], 'r--', 'HandleVisibility', 'off');
        end
    end
    grid(ax, 'on'); box(ax, 'on');
    xlim(ax, [-90 90]); ylim(ax, [floor_dB 3]);
    xlabel(ax, 'theta from broadside [deg]'); ylabel(ax, 'Normalised |AF| [dB]');
    title(ax, ttl);
    if ~isempty(labels), legend(ax, labels, 'Location', 'southoutside', 'Orientation', 'horizontal'); end
    hold(ax, 'off');
end
