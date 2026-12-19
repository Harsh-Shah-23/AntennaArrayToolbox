function res = optimize_pso(fun, lb, ub, opts, seed)
% OPTIMIZE_PSO  Particle Swarm Optimisation (global-best topology, inertia-weight form).
%
%   v <- w*v + c1*r1.*(pbest - x) + c2*r2.*(gbest - x),   x <- x + v
%   w decreases linearly w_start -> w_end; |v| is clamped to 20 % of the variable range;
%   positions are clipped to [lb, ub] and the velocity of a clipped component is zeroed.
%
%   fun   handle  J = fun(x)  (x: column vector)       lb, ub  column vectors
%   opts  fields nParticles, nIter, w_start, w_end, c1, c2, and optionally 'initial' (nVar x k
%         columns injected into the first swarm)
%   seed  integer for reproducibility
%   res   .x best vector, .J best cost, .history (nIter+1 x 1 best-so-far), .nEval
    set_seed(seed);
    lb = lb(:); ub = ub(:); nv = numel(lb);
    if any(ub <= lb), error('optimize_pso:bounds', 'Upper bounds must exceed lower bounds.'); end
    Np = opts.nParticles;  T = opts.nIter;
    span = ub - lb;
    X = lb + span .* rand(nv, Np);
    if isfield(opts, 'initial') && ~isempty(opts.initial)
        k = min(size(opts.initial, 2), Np);
        X(:, 1:k) = min(max(opts.initial(:, 1:k), lb), ub);
    end
    V = 0.1 * span .* (2*rand(nv, Np) - 1);
    vmax = 0.2 * span;
    J = zeros(1, Np);
    for p = 1:Np, J(p) = fun(X(:, p)); end
    nEval = Np;
    Pb = X;  Jb = J;
    [Jg, ig] = min(J);  g = X(:, ig);
    hist = zeros(T+1, 1);  hist(1) = Jg;
    for t = 1:T
        wI = opts.w_start + (opts.w_end - opts.w_start) * (t-1)/max(T-1, 1);
        r1 = rand(nv, Np);  r2 = rand(nv, Np);
        V = wI*V + opts.c1*r1.*(Pb - X) + opts.c2*r2.*(g - X);
        V = min(max(V, -vmax), vmax);
        X = X + V;
        hitL = X < lb;  hitU = X > ub;
        X = min(max(X, lb), ub);
        V(hitL | hitU) = 0;
        for p = 1:Np
            J(p) = fun(X(:, p));
            if J(p) < Jb(p), Jb(p) = J(p); Pb(:, p) = X(:, p); end
        end
        nEval = nEval + Np;
        [Jm, im] = min(Jb);
        if Jm < Jg, Jg = Jm; g = Pb(:, im); end
        hist(t+1) = Jg;
    end
    res.x = g;  res.J = Jg;  res.history = hist;  res.nEval = nEval;  res.seed = seed;
end
