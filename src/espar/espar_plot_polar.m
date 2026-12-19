function espar_plot_polar(ax, phi_deg, dB, labels, ttl, floor_dB)
% Polar azimuth pattern (dB); phi = 0 points to the right, counter-clockwise positive.
    axes(ax);  cla(ax);  hold(ax, 'on');
    ang = linspace(0, 2*pi, 361);
    step = 10;
    for rdB = floor_dB:step:0
        r = (rdB - floor_dB) / (-floor_dB);
        if r > 0
            plot(ax, r*cos(ang), r*sin(ang), '-', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
            text(0.02, r, sprintf('%d', rdB), 'Parent', ax, 'FontSize', 7, 'Color', [0.4 0.4 0.4]);
        end
    end
    for a = 0:30:150
        plot(ax, [-cosd(a) cosd(a)], [-sind(a) sind(a)], '-', 'Color', [0.85 0.85 0.85], 'HandleVisibility', 'off');
    end
    for a = 0:30:330
        text(1.12*cosd(a), 1.12*sind(a), sprintf('%d', a - 360*(a > 180)), 'Parent', ax, 'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    C = get_palette(size(dB, 1));
    for k = 1:size(dB, 1)
        r = (max(dB(k, :), floor_dB) - floor_dB) / (-floor_dB);
        plot(ax, [r .* cosd(phi_deg(:).'), r(1)*cosd(phi_deg(1))], [r .* sind(phi_deg(:).'), r(1)*sind(phi_deg(1))], 'Color', C(k, :), 'LineWidth', 1.4);
    end
    axis(ax, 'equal');  axis(ax, [-1.25 1.25 -1.25 1.25]);  axis(ax, 'off');
    title(ax, ttl);
    if ~isempty(labels), legend(ax, labels, 'Location', 'southoutside', 'Orientation', 'horizontal'); end
    hold(ax, 'off');
end
