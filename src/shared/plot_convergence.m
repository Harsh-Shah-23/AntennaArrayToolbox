function plot_convergence(ax, histories, labels, ttl)
% PLOT_CONVERGENCE  Best-so-far cost (dB, penalised PSLL) versus iteration / generation.
    axes(ax); cla(ax); hold(ax, 'on');
    C = get_palette(numel(histories));
    for k = 1:numel(histories)
        h = histories{k};
        plot(ax, 0:numel(h)-1, h, 'Color', C(k, :), 'LineWidth', 1.6);
    end
    grid(ax, 'on'); box(ax, 'on');
    xlabel(ax, 'Iteration (PSO) / generation (GA)'); ylabel(ax, 'Best cost J [dB]');
    title(ax, ttl); legend(ax, labels, 'Location', 'northeast');
    hold(ax, 'off');
end
