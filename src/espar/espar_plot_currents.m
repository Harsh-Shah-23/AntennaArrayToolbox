function espar_plot_currents(ax, I)
% Induced current magnitude (bars, mA for 1 V source) with phase [deg] printed above each bar.
    axes(ax);  cla(ax);  hold(ax, 'on');
    m = abs(I) * 1e3;
    bar(ax, 0:numel(I)-1, m, 0.6, 'FaceColor', [0 0.447 0.741]);
    for n = 1:numel(I)
        text(n-1, m(n) + 0.03*max(m), sprintf('%+.0f deg', angle(I(n))*180/pi), 'Parent', ax, 'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    ylim(ax, [0 1.2*max(m)]);
    grid(ax, 'on');  box(ax, 'on');
    set(ax, 'XTick', 0:numel(I)-1, 'XTickLabel', [{'active'}, arrayfun(@(n) sprintf('P%d', n), 1:numel(I)-1, 'UniformOutput', false)]);
    ylabel(ax, '|I| [mA]');
    title(ax, 'Induced port currents (V_s = 1 V)');
    hold(ax, 'off');
end
