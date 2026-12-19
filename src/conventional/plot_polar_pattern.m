function plot_polar_pattern(ax, theta_deg, dB, labels, ttl, floor_dB)
% PLOT_POLAR_PATTERN  Polar pattern (dB) in the plane containing the array axis (drawn with plain
%   line plots, so it works in any MATLAB / Octave version, no polarplot needed).
%   Broadside (theta = 0) points up, the array lies along the horizontal axis.  For isotropic or
%   axis-symmetric elements the pattern depends only on u = sin(theta), so the rear half-plane is the
%   mirror image: the point at angle (180-theta) has the same level as theta.
    axes(ax); cla(ax); hold(ax, 'on');
    ang = linspace(0, 2*pi, 361);
    for rdB = floor_dB:10:0                              % grid circles
        r = (rdB - floor_dB) / (-floor_dB);
        if r > 0
            plot(ax, r*sin(ang), r*cos(ang), '-', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
            text(0.02, r, sprintf('%d', rdB), 'Parent', ax, 'FontSize', 7, 'Color', [0.4 0.4 0.4]);
        end
    end
    for a = 0:30:150                                    % radial lines every 30 deg
        plot(ax, [-sind(a) sind(a)], [-cosd(a) cosd(a)], '-', 'Color', [0.85 0.85 0.85], 'HandleVisibility', 'off');
    end
    for a = 0:30:330
        text(1.12*sind(a), 1.12*cosd(a), sprintf('%d', a - 360*(a > 180)), 'Parent', ax, 'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    C = get_palette(size(dB, 1));
    th = theta_deg(:).';
    for k = 1:size(dB, 1)
        r = (max(dB(k, :), floor_dB) - floor_dB) / (-floor_dB);
        xf = [r .* sind(th),  fliplr(r .* sind(th))];                 % front (cos>=0) then rear
        yf = [r .* cosd(th), -fliplr(r .* cosd(th))];
        plot(ax, xf, yf, 'Color', C(k, :), 'LineWidth', 1.4);
    end
    axis(ax, 'equal'); axis(ax, [-1.25 1.25 -1.25 1.25]); axis(ax, 'off');
    title(ax, ttl);
    if ~isempty(labels), legend(ax, labels, 'Location', 'southoutside', 'Orientation', 'horizontal'); end
    hold(ax, 'off');
end
