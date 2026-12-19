function a = weights_chebyshev(N, SLL_dB)
% WEIGHTS_CHEBYSHEV  Dolph-Chebyshev amplitudes for a broadside ULA, column, max = 1.
%
%   Design pattern (psi = 2*pi*d*sin(theta)):   AF(psi) = T_{N-1}( x0*cos(psi/2) ),
%   R = 10^(SLL/20),  x0 = cosh( acosh(R)/(N-1) ).
%   AF is a trigonometric polynomial with frequencies x_n = n-(N-1)/2, so sampling it at
%   psi_k = 2*pi*k/N (k = 0..N-1) and applying the inverse DFT gives the excitations EXACTLY:
%       a_n = (1/N) * sum_k AF(psi_k) * exp(-j*psi_k*(n-(N-1)/2))
    if N < 2 || SLL_dB <= 0
        error('weights_chebyshev:input', 'Need N >= 2 and SLL_dB > 0.');
    end
    m  = N - 1;
    R  = 10^(SLL_dB/20);
    x0 = cosh(acosh(R) / m);
    k  = (0:N-1).';
    psi = 2*pi*k/N;
    P  = chebyshev_poly(m, x0 * cos(psi/2));                 % AF samples (real)
    n  = (0:N-1).' - (N-1)/2;
    a  = real( exp(-1j * n * psi.') * P ) / N;               % inverse DFT, N x 1
    a  = a / max(a);
    if any(a < -1e-12)
        warning('weights_chebyshev:negative', 'Negative amplitudes obtained (extreme SLL for this N).');
    end
end

function T = chebyshev_poly(m, x)
% T_m(x) valid for all real x (cos form inside [-1,1], cosh form outside).
    T = zeros(size(x));
    in = abs(x) <= 1;
    T(in)  = cos(m * acos(x(in)));
    out = ~in;
    T(out) = sign(x(out)).^m .* cosh(m * acosh(abs(x(out))));
end
