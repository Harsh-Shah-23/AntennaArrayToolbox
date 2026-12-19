function res = optimize_ga(fun, lb, ub, opts, seed)
% OPTIMIZE_GA  Real-coded Genetic Algorithm.
%
%   Selection : tournament (size opts.tournament)
%   Crossover : BLX-alpha (child gene ~ U[min - alpha*d, max + alpha*d], d = |p1 - p2|), prob. pCross
%   Mutation  : Gaussian, per-gene probability max(1/nVar, 0.05), std decreasing linearly
%               from 15 % to 0.5 % of the variable range over the generations
%   Elitism   : the opts.nElite best individuals pass unchanged to the next generation
%   Bounds    : children clipped to [lb, ub]
%
%   res: .x best vector, .J best cost, .history (nGen+1 x 1 best-so-far), .nEval
    set_seed(seed);
    lb = lb(:); ub = ub(:); nv = numel(lb);
    if any(ub <= lb), error('optimize_ga:bounds', 'Upper bounds must exceed lower bounds.'); end
    Np = opts.popSize;  T = opts.nGen;  ne = opts.nElite;
    span = ub - lb;
    X = lb + span .* rand(nv, Np);
    if isfield(opts, 'initial') && ~isempty(opts.initial)
        k = min(size(opts.initial, 2), Np);
        X(:, 1:k) = min(max(opts.initial(:, 1:k), lb), ub);
    end
    J = zeros(1, Np);
    for p = 1:Np, J(p) = fun(X(:, p)); end
    nEval = Np;
    hist = zeros(T+1, 1);
    [Jg, ig] = min(J);  g = X(:, ig);  hist(1) = Jg;
    pm = max(1/nv, 0.05);
    for t = 1:T
        [~, order] = sort(J);
        Xn = zeros(nv, Np);  Jn = zeros(1, Np);
        Xn(:, 1:ne) = X(:, order(1:ne));  Jn(1:ne) = J(order(1:ne));
        sig = (0.15 + (0.005 - 0.15) * (t-1)/max(T-1, 1)) * span;
        for c = ne+1:Np
            p1 = tournament(J, opts.tournament);  p2 = tournament(J, opts.tournament);
            x1 = X(:, p1);  x2 = X(:, p2);
            if rand < opts.pCross
                lo = min(x1, x2);  hi = max(x1, x2);  dd = hi - lo;
                child = (lo - opts.alpha*dd) + rand(nv, 1) .* (dd * (1 + 2*opts.alpha));
            else
                child = x1;
            end
            mut = rand(nv, 1) < pm;
            child = child + mut .* (sig .* randn(nv, 1));
            child = min(max(child, lb), ub);
            Xn(:, c) = child;
            Jn(c) = fun(child);
        end
        nEval = nEval + (Np - ne);
        X = Xn;  J = Jn;
        [Jm, im] = min(J);
        if Jm < Jg, Jg = Jm; g = X(:, im); end
        hist(t+1) = Jg;
    end
    res.x = g;  res.J = Jg;  res.history = hist;  res.nEval = nEval;  res.seed = seed;
end

function idx = tournament(J, k)
    cand = floor(rand(1, k) * numel(J)) + 1;
    [~, b] = min(J(cand));
    idx = cand(b);
end
