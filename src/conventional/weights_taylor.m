function a = weights_taylor(N, SLL_dB, nbar)
% WEIGHTS_TAYLOR  Taylor n-bar amplitudes sampled at the N element centres, column, max = 1.
%
%   Continuous line-source (length L = N*d) distribution:
%       g(x) = 1 + 2*sum_{m=1}^{nbar-1} F(m)*cos(2*pi*m*x/L)
%   with  R = 10^(SLL/20),  A = acosh(R)/pi,  sigma^2 = nbar^2/(A^2+(nbar-1/2)^2),
%       F(m) = (-1)^(m+1) * prod_{n=1}^{nbar-1}[1 - m^2/(sigma^2 (A^2+(n-1/2)^2))]
%                         / ( 2 * prod_{n=1, n~=m}^{nbar-1} [1 - m^2/n^2] ).
%   APPROXIMATION (inherent to Taylor synthesis): the distribution is derived for a
%   CONTINUOUS aperture and sampled at element centres x_n/d = n-(N-1)/2; the realised
%   sidelobe level of a discrete array therefore differs slightly from SLL_dB
%   (validated numerically in tests/run_validation_tests.m).
    if N < 3 || SLL_dB <= 13.3
        error('weights_taylor:input', 'Need N >= 3 and SLL_dB > 13.3.');
    end
    if nbar < 2 || nbar > N - 1 || nbar ~= floor(nbar)
        error('weights_taylor:nbar', 'nbar must be an integer with 2 <= nbar <= N-1.');
    end
    R = 10^(SLL_dB/20);
    A = acosh(R)/pi;
    sigma2 = nbar^2 / (A^2 + (nbar - 0.5)^2);
    nn = 1:nbar-1;
    F = zeros(1, nbar-1);
    for m = 1:nbar-1
        num = (-1)^(m+1) * prod(1 - m^2 ./ (sigma2 * (A^2 + (nn - 0.5).^2)));
        others = nn(nn ~= m);
        den = 2 * prod(1 - m^2 ./ others.^2);                % empty product = 1 when nbar = 2
        F(m) = num / den;
    end
    xn = (0:N-1).' - (N-1)/2;                                % x_n / d
    a = ones(N, 1);
    for m = 1:nbar-1
        a = a + 2 * F(m) * cos(2*pi*m*xn/N);
    end
    if any(a <= 0)
        warning('weights_taylor:negative', 'Non-positive Taylor amplitudes; reduce SLL or increase N.');
    end
    a = a / max(a);
end
