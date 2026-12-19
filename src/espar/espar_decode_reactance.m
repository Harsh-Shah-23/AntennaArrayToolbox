function X = espar_decode_reactance(x, P)
% Optimiser variables to reactances. Continuous: clipped to the limits. Discrete: x in [0, nStates) selects a state.
    x = x(:);
    if P.discrete
        i = min(max(floor(x) + 1, 1), numel(P.states));
        X = P.states(i);
    else
        X = min(max(x, P.Xmin), P.Xmax);
    end
end
