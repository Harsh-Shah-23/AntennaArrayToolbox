function plot_3d_pattern(ax, w, d_lambda, element, ttl, floor_dB)
% PLOT_3D_PATTERN  3-D radiation pattern of a ULA placed along the z-axis.
%   With isotropic (or axis-symmetric) elements the total pattern depends only on the polar angle
%   psi from the array axis through u = cos(psi) = sin(theta); it is a surface of revolution.
%   A steered main beam therefore appears as a CONE of directions around the axis (psi0 = 90 deg - theta0).
%   Radius = (max(dB, floor) - floor)/(-floor), colour = dB (total pattern = element x array factor).
    psi = linspace(0, pi, 181);   phi = linspace(0, 2*pi, 121);
    u = cos(psi);
    th = asind(u);
    mag = abs(array_factor(w, d_lambda, th)) .* element_pattern(element, th);
    dB = 20*log10(max(mag / max(mag), 1e-12));
    r = (max(dB, floor_dB) - floor_dB) / (-floor_dB);
    [PH, PS] = meshgrid(phi, psi);
    R = repmat(r(:), 1, numel(phi));
    CD = repmat(dB(:), 1, numel(phi));
    X = R .* sin(PS) .* cos(PH);  Y = R .* sin(PS) .* sin(PH);  Z = R .* cos(PS);
    axes(ax); cla(ax);
    surf(ax, X, Y, Z, CD, 'EdgeColor', 'none');
    axis(ax, 'equal'); axis(ax, 'off'); view(ax, 35, 20);
    caxis(ax, [floor_dB 0]); colorbar(ax);
    title(ax, ttl);
end
