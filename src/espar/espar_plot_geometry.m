function espar_plot_geometry(ax, model, X)
% Top view of the ESPAR: driven element (filled) and parasitic elements with their reactances.
    axes(ax);  cla(ax);  hold(ax, 'on');
    g = model.geom;  lam = g.lambda;
    p = g.pos / lam;
    ang = linspace(0, 2*pi, 181);
    plot(ax, norm(p(2, :))*cos(ang), norm(p(2, :))*sin(ang), ':', 'Color', [0.6 0.6 0.6]);
    plot(ax, p(2:end, 1), p(2:end, 2), 'o', 'MarkerSize', 11, 'MarkerEdgeColor', [0 0.447 0.741], 'LineWidth', 1.5);
    plot(ax, p(1, 1), p(1, 2), 'o', 'MarkerSize', 12, 'MarkerFaceColor', [0.85 0.325 0.098], 'MarkerEdgeColor', [0.85 0.325 0.098]);
    r = max(norm(p(2, :)), 0.1);
    for n = 2:g.nPorts
        lab = sprintf('%d', n-1);
        if nargin >= 3 && ~isempty(X), lab = sprintf('%d: %+.0f \\Omega', n-1, X(n-1)); end
        text(p(n, 1)*1.0 + 0.06*r*cosd(g.angles_deg(n-1)), p(n, 2) + 0.12*r*sind(g.angles_deg(n-1)) + 0.0, lab, ...
             'Parent', ax, 'FontSize', 8, 'HorizontalAlignment', 'center');
    end
    text(0.0, -0.17*r, 'driven', 'Parent', ax, 'FontSize', 8, 'HorizontalAlignment', 'center');
    axis(ax, 'equal');  lim = 1.5*r;  axis(ax, [-lim lim -lim lim]);
    grid(ax, 'on');  box(ax, 'on');
    xlabel(ax, 'x [\lambda]');  ylabel(ax, 'y [\lambda]');
    title(ax, sprintf('ESPAR geometry (top view), %d parasitic elements', g.nPar));
    hold(ax, 'off');
end
