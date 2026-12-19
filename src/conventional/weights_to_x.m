function x = weights_to_x(w, P)
% WEIGHTS_TO_X  Encode complex excitations as an optimiser decision vector (inverse of x_to_weights
%   up to a common complex scale factor).  Used to inject known good designs into the initial
%   population ("warm start").  With symmetric amplitudes each mirror pair is averaged.
    w = w(:);
    a = abs(w) / max(abs(w));
    if P.symAmp
        ah = zeros(P.nAmp, 1);
        for i = 1:P.nAmp
            ah(i) = mean(a(P.symIdx == i));
        end
        a = ah;
    end
    x = a;
    if P.optimizePhase
        phi = angle(w .* exp(-1j*P.ph0));        % phase relative to the steering phase, in (-pi, pi]
        x = [x; phi];
    end
    if P.varSpacing
        x = [x; P.d * ones(P.nSpace, 1)];                 % start from the nominal spacing
    end
    x = min(max(x, P.lb), P.ub);
end
