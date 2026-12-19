function espar_plot_azimuth(ax, phi_deg, dB, labels, ttl, floor_dB, markers)
% Cartesian azimuth cut (dB, rows of dB = curves). markers: vertical dotted lines at these azimuths.
    axes(ax);  cla(ax);  hold(ax, 'on');
    C = get_palette(size(dB, 1));
    for k = 1:size(dB, 1)
        plot(ax, phi_deg, max(dB(k, :), floor_dB - 5), 'Color', C(k, :), 'LineWidth', 1.4);
    end
    if nargin >= 7
        for m = markers(:).', plot(ax, [m m], [floor_dB 0], 'k:', 'HandleVisibility', 'off'); end
    end
    grid(ax, 'on');  box(ax, 'on');
    xlim(ax, [-180 180]);  ylim(ax, [floor_dB 2]);
    xlabel(ax, 'azimuth \phi [deg]');  ylabel(ax, 'normalised pattern [dB]');
    title(ax, ttl);
    if ~isempty(labels), legend(ax, labels, 'Location', 'southoutside', 'Orientation', 'horizontal'); end
    hold(ax, 'off');
end
