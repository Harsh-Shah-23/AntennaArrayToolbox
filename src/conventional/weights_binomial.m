function a = weights_binomial(N)
% WEIGHTS_BINOMIAL  Binomial (Pascal-triangle) amplitudes C(N-1, n), scaled to max 1.
%   Computed with the recurrence c_{n+1} = c_n*(N-1-n)/(n+1) (no factorial overflow).
%   For d = lambda/2 the array factor is exactly (cos(pi/2*sin(theta)))^(N-1): no sidelobes.
    c = zeros(N, 1);
    c(1) = 1;
    for n = 1:N-1
        c(n+1) = c(n) * (N - n) / n;
    end
    a = c / max(c);
end
