function S = espar_steering_sweep(model, angles_deg, method, budget)
% Steer the beam to every angle by optimising the reactances (objective 'direction').
% On a symmetric ring (equal angular spacing) a solution found once is rotated onto the other multiples of
% 360/N by relabelling the loads (exact); other angles start from the nearest rotated solution.
    cfg = model.cfg;
    if nargin < 3 || isempty(method), method = 'pso'; end
    if nargin < 4, budget = 1; end
    n = model.geom.nPar;  ang = sort(mod(model.geom.angles_deg, 360));
    step = 360 / n;
    sym = n >= 3 && all(abs(diff([ang, ang(1)+360]) - step) < 1e-9);
    S.angles = angles_deg(:).';  S.X = zeros(n, numel(S.angles));  S.analysis = cell(1, numel(S.angles));
    S.symmetric = sym;  S.rotated = false(1, numel(S.angles));
    base = [];
    for i = 1:numel(S.angles)
        phi = S.angles(i);
        if isempty(base)
            r = espar_optimize(model, method, 'direction', phi, [], budget);
            base = struct('X', r.X, 'phi', phi);
            S.X(:, i) = r.X;
        else
            x0 = base.X;  rot = false;
            if sym
                d = (phi - base.phi) / step;  s = round(d);
                x0 = espar_rotate_loads(base.X, s);
                if abs(d - s) < 1e-9, rot = true; end
            end
            if rot
                S.X(:, i) = x0;  S.rotated(i) = true;
            else
                r = espar_optimize(model, method, 'direction', phi, x0, 0.5*budget);
                S.X(:, i) = r.X;
            end
        end
        S.analysis{i} = espar_analyze(model, S.X(:, i), []);
    end
end
