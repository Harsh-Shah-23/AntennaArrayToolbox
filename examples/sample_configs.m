function cfg = sample_configs(name)
% SAMPLE_CONFIGS  Ready-made input configurations.
%   cfg = sample_configs('default')      16 elements, broadside, nulls at -40/+30 deg
%   cfg = sample_configs('steered')      24 elements, beam at 25 deg, 3 nulls, Taylor base taper
%   cfg = sample_configs('small')        8 elements, quick demo (small PSO/GA budgets)
%   cfg = sample_configs('dipole')       12 collinear half-wave dipoles (total pattern = element x AF)
%   cfg = sample_configs('spacing')     10 elements, element spacing optimised by PSO/GA (uniform spacing variable, limits 0.35-0.8 lambda)
%   cfg = sample_configs('custom')      custom excitation (linear phase + cosine taper) and three simultaneous beams
%   cfg = sample_configs('grating')      d = 0.9 lambda steered to 30 deg: grating-lobe warning demo
%   Usage:  setup_paths('conventional'); addpath('examples'); run_project(sample_configs('steered'));
    cfg = default_config();
    switch lower(name)
        case 'default'
        case 'steered'
            cfg.array.N = 24;  cfg.array.d_lambda = 0.5;  cfg.array.f0_Hz = 5.8e9;  cfg.array.steer_deg = 25;
            cfg.synth.cheb_SLL_dB = 35;  cfg.synth.taylor_SLL_dB = 35;  cfg.synth.taylor_nbar = 7;  cfg.synth.base_taper = 'taylor';
            cfg.steer.angles_deg = [0 25 50 70];
            cfg.null.angles_deg = [-30 -5 55];  cfg.null.target_dB = -60;
            cfg.opt.maxFNBW_deg = 16;  cfg.opt.maxHPBW_deg = 6.0;  cfg.opt.seed = 7;
            cfg.opt.pso.nIter = 400;  cfg.opt.ga.nGen = 400;
        case 'small'
            cfg.array.N = 8;  cfg.array.steer_deg = 0;
            cfg.synth.cheb_SLL_dB = 25;  cfg.synth.taylor_SLL_dB = 25;  cfg.synth.taylor_nbar = 4;
            cfg.null.angles_deg = [40];
            cfg.opt.maxFNBW_deg = 36;  cfg.opt.maxHPBW_deg = 15;
            cfg.opt.pso.nIter = 150;  cfg.opt.ga.nGen = 150;
        case 'dipole'
            cfg.array.N = 12;  cfg.array.element = 'dipole';  cfg.array.steer_deg = 10;
            cfg.synth.taylor_nbar = 5;  cfg.null.angles_deg = [-45];
            cfg.opt.maxFNBW_deg = 26;  cfg.opt.maxHPBW_deg = 11;
        case 'spacing'
            cfg.array.N = 10;  cfg.synth.taylor_nbar = 5;  cfg.null.angles_deg = 40;
            cfg.opt.maxFNBW_deg = 30;  cfg.opt.maxHPBW_deg = 14;  cfg.opt.optimizePhase = true;
            cfg.opt.spacingMode = 'uniform';  cfg.opt.dMin_lambda = 0.35;  cfg.opt.dMax_lambda = 0.8;
        case 'custom'
            N = cfg.array.N;
            cfg.synth.custom_amp = cos(pi*((0:N-1) - (N-1)/2)/(N+1)).^2;              % cosine-squared taper
            cfg.synth.custom_phase_deg = -360*cfg.array.d_lambda*sind(15)*((0:N-1) - (N-1)/2);   % beam at 15 deg
            cfg.multibeam.angles_deg = [-30 0 30];  cfg.multibeam.taper = 'taylor';
        case 'grating'
            cfg.array.N = 10;  cfg.array.d_lambda = 0.9;  cfg.array.steer_deg = 30;
            cfg.synth.taylor_nbar = 5;  cfg.null.angles_deg = [];
            cfg.opt.maxFNBW_deg = 30;  cfg.opt.maxHPBW_deg = 15;
        otherwise
            error('sample_configs:name', 'Unknown sample configuration "%s".', name);
    end
end
