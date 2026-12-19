function [x, w] = gauss_legendre_nodes(n)
% Gauss-Legendre nodes and weights on [0, 1] (Golub-Welsch).
    i = 1:n-1;
    beta = i ./ sqrt(4*i.^2 - 1);
    [V, D] = eig(diag(beta, 1) + diag(beta, -1));
    [t, k] = sort(diag(D));
    w = 2 * V(1, k).'.^2;
    x = (t + 1) / 2;
    w = w / 2;
end
