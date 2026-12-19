function [w, a] = synthesize_weights(method, cfg, steer_deg)
% SYNTHESIZE_WEIGHTS  Complex excitations of a conventional taper, steered to steer_deg.
%   w = a .* exp(j*steering_phase),  a = real positive taper from the chosen method.
    if nargin < 3, steer_deg = cfg.array.steer_deg; end
    N = cfg.array.N;
    switch lower(method)
        case 'uniform',   a = weights_uniform(N);
        case 'binomial',  a = weights_binomial(N);
        case 'chebyshev', a = weights_chebyshev(N, cfg.synth.cheb_SLL_dB);
        case 'taylor',    a = weights_taylor(N, cfg.synth.taylor_SLL_dB, cfg.synth.taylor_nbar);
        case 'custom'
            % user-defined complex excitation: amplitudes and absolute phases are used as given
            % (the steering angle is ignored, the beam direction follows from the phases)
            [w, a] = custom_weights(cfg);  return;
        otherwise, error('synthesize_weights:method', 'Unknown method "%s".', method);
    end
    w = a .* exp(1j * steering_phases(N, cfg.array.d_lambda, steer_deg));
end
