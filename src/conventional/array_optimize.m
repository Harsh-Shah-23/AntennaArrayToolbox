function res = array_optimize(cfg, method, startDesign)
% PSO or GA sidelobe optimisation of the conventional array (excitation, optional phases and spacing, see build_problem).
%   startDesign (optional): design injected into the initial population when cfg.opt.warmStart is true.
    P = build_problem(cfg);  f = @(x) cost_function(x, P);
    o = cfg.opt.(lower(method));
    if cfg.opt.warmStart
        if nargin < 3 || isempty(startDesign)
            startDesign = array_build_design(cfg, 'chebyshev');
            if ~isempty(cfg.null.angles_deg), startDesign = array_apply_nulls(startDesign, cfg); end
        end
        o.initial = weights_to_x(startDesign.w, P);
    end
    switch lower(method)
        case 'pso', r = optimize_pso(f, P.lb, P.ub, o, cfg.opt.seed);
        case 'ga',  r = optimize_ga(f, P.lb, P.ub, o, cfg.opt.seed);
        otherwise, error('array_optimize:method', 'Method must be ''pso'' or ''ga''.');
    end
    [w, pos] = x_to_design(r.x, P);
    res.design = struct('technique', lower(method), 'name', upper(method), 'w', w, 'pos', pos, 'spacing', cfg.array.d_lambda);
    if ~P.varSpacing, res.design.pos = element_positions(cfg.array.N, cfg.array.d_lambda); end
    res.J = r.J;  res.history = r.history;  res.nEval = r.nEval;  res.problem = P;
end
