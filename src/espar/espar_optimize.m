function res = espar_optimize(model, method, objective, phi0, x0, budget)
% Optimise the parasitic reactances with PSO or GA (the decision variables are the reactances only).
%   method    'pso' | 'ga'            objective  see espar_build_problem        phi0  desired azimuth [deg]
%   x0        optional start reactances (N x 1) injected into the initial population (empty for none)
%   budget    optional scale factor for iterations/generations (default 1)
%   res       .X reactances [ohm] (states for discrete loads), .J cost, .history, .analysis, .problem
    cfg = model.cfg;  o = cfg.espar.opt;
    if nargin < 3 || isempty(objective), objective = o.objective; end
    if nargin < 4 || isempty(phi0), phi0 = cfg.espar.steer.phi0_deg; end
    if nargin < 5, x0 = []; end
    if nargin < 6 || isempty(budget), budget = 1; end
    P = espar_build_problem(model, objective, phi0);
    f = @(x) espar_cost(x, P);
    opts = o.(lower(method));
    if isfield(opts, 'nIter'), opts.nIter = max(1, round(opts.nIter * budget)); end
    if isfield(opts, 'nGen'),  opts.nGen  = max(1, round(opts.nGen * budget)); end
    if ~isempty(x0)
        x0 = x0(:);
        if P.discrete
            [~, i] = min(abs(x0 - P.states.'), [], 2);  x0 = i - 0.5;
        end
        opts.initial = x0;
    end
    switch lower(method)
        case 'pso', r = optimize_pso(f, P.lb, P.ub, opts, o.seed);
        case 'ga',  r = optimize_ga(f, P.lb, P.ub, opts, o.seed);
        otherwise, error('espar_optimize:method', 'Method must be ''pso'' or ''ga''.');
    end
    res.X = espar_decode_reactance(r.x, P);
    res.J = r.J;  res.history = r.history;  res.nEval = r.nEval;
    res.method = lower(method);  res.objective = lower(objective);  res.phi0 = phi0;
    res.problem = P;
    res.analysis = espar_analyze(model, res.X, P.nullDeg);
end
