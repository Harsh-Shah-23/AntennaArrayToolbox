function [w, info] = null_steering(w_ref, d_lambda, null_deg, steer_deg)
% NULL_STEERING  Exact radiation nulls by minimum-norm constrained excitation correction.
%
%   minimise ||w - w_ref||^2   subject to   AF(theta_i) = a(theta_i).' * w = 0, i = 1..K
%   with a_n(theta) = exp(j*2*pi*x_n*sin(theta)).  Writing C = conj([a(theta_1) ... a(theta_K)])
%   the constraints are C' * w = 0 and the solution is the orthogonal projection
%       w = w_ref - C * (C'*C)^{-1} * C' * w_ref .
%   This keeps the excitation as close as possible (in the Euclidean sense) to the reference
%   taper, hence preserves the main beam and sidelobe structure as far as the nulls allow.
%   Requires K <= N-2 and distinct directions.
    w_ref = w_ref(:);
    N = numel(w_ref);
    null_deg = null_deg(:).';
    K = numel(null_deg);
    info.K = K;
    if K == 0
        w = w_ref; info.cond = 1; info.warnings = {}; return;
    end
    if any(~isfinite(null_deg)) || any(abs(null_deg) >= 90)
        error('null_steering:angle', 'Null angles must be finite and inside (-90, 90) degrees.');
    end
    if K > N - 2
        error('null_steering:count', 'At most N-2 = %d nulls can be formed with N = %d elements.', N-2, N);
    end
    u = sort(sind(null_deg));
    if K > 1 && any(diff(u) < 1e-6)
        error('null_steering:duplicate', 'Null directions must be distinct.');
    end
    x = element_positions(N, d_lambda);
    C = conj(exp(1j*2*pi*x*sind(null_deg)));          % N x K
    G = C' * C;
    info.cond = cond(G);
    info.warnings = {};
    if info.cond > 1e10
        info.warnings{end+1} = sprintf('Null constraints are nearly dependent (cond = %.2e).', info.cond);
        warning('null_steering:cond', '%s', info.warnings{end});
    end
    w = w_ref - C * (G \ (C' * w_ref));
    % Warn if a null falls inside the main lobe region (it would distort/destroy the beam).
    u0 = sind(steer_deg);
    halfNull_u = 1 / (N * mean(diff(x)));             % approximate first-null half-width in u
    if any(abs(sind(null_deg) - u0) < halfNull_u)
        info.warnings{end+1} = 'A null lies inside the main-lobe region; the beam will be distorted.';
        warning('null_steering:mainlobe', '%s', info.warnings{end});
    end
end
