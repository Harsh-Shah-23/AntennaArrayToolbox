function espar_plot_3d(ax, model, I, ttl, floor_dB)
% 3-D radiation pattern (directivity in dB, radius = dB above the floor); z is the dipole axis.
    th = (0:3:180).';  ph = (0:4:360);
    [TH, PH] = ndgrid(th, ph);
    G = espar_embedded_pattern(model, TH(:), PH(:));
    U = model.cP * abs(G * I).^2;
    dB = 10*log10(max(U / max(U), 1e-12));
    dB = reshape(dB, size(TH));
    R = (max(dB, floor_dB) - floor_dB) / (-floor_dB);
    X = R .* sind(TH) .* cosd(PH);  Y = R .* sind(TH) .* sind(PH);  Z = R .* cosd(TH);
    axes(ax);  cla(ax);
    surf(ax, X, Y, Z, dB, 'EdgeColor', 'none');
    axis(ax, 'equal');  axis(ax, 'off');  view(ax, 35, 25);
    caxis(ax, [floor_dB 0]);  colorbar(ax);
    title(ax, ttl);
end
