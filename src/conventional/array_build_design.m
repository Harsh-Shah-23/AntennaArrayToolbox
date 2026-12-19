function design = array_build_design(cfg, technique)
% Excitation design of the conventional array for a technique:
%   'uniform' | 'binomial' | 'chebyshev' | 'taylor' | 'custom' | 'multibeam'
% Returns design.w (complex excitations), design.pos (positions in wavelengths), design.name, design.technique.
    N = cfg.array.N;  d = cfg.array.d_lambda;
    switch lower(technique)
        case {'uniform', 'binomial', 'chebyshev', 'taylor'}
            w = synthesize_weights(technique, cfg, cfg.array.steer_deg);
            names = struct('uniform', 'Uniform', 'binomial', 'Binomial', 'chebyshev', sprintf('Dolph-Chebyshev (%g dB)', cfg.synth.cheb_SLL_dB), ...
                           'taylor', sprintf('Taylor (%g dB)', cfg.synth.taylor_SLL_dB));
            name = names.(lower(technique));
        case 'custom'
            w = synthesize_weights('custom', cfg);  name = 'Custom excitation';
        case 'multibeam'
            if isempty(cfg.multibeam.angles_deg), error('array_build_design:multibeam', 'Enter at least one beam direction.'); end
            w = multibeam_weights(cfg, cfg.multibeam.angles_deg, cfg.multibeam.taper, cfg.multibeam.weights);
            name = sprintf('Multi-beam [%s] deg', num2str(cfg.multibeam.angles_deg));
        otherwise
            error('array_build_design:technique', 'Unknown technique "%s".', technique);
    end
    design = struct('technique', lower(technique), 'name', name, 'w', w(:), 'pos', element_positions(N, d), 'spacing', d);
end
