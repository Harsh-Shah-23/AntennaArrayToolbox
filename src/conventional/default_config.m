function cfg = default_config()
% DEFAULT_CONFIG  Default parameters of the ULA synthesis / optimization project.
%
% ANGLE CONVENTION (used everywhere in this project)
%   theta  : angle measured from BROADSIDE, in DEGREES, theta = 0 is broadside,
%            visible forward half-space is -90 <= theta <= +90 (endfire = +/-90).
%   u      : direction cosine along the array axis, u = sin(theta).
%   Elements lie on the x-axis at x_n = (n-(N-1)/2)*d, n = 0..N-1 (phase centre
%   at the array centre). Time convention exp(+j*w*t).

    % ---- array ---------------------------------------------------------
    cfg.array.N          = 16;          % number of elements
    cfg.array.d_lambda   = 0.5;         % inter-element spacing [wavelengths at f0]
    cfg.array.f0_Hz      = 3.0e9;       % design / operating frequency [Hz]
    cfg.array.steer_deg  = 0;           % desired main-beam direction from broadside [deg]
    cfg.array.element    = 'isotropic'; % 'isotropic' | 'dipole' (collinear half-wave dipoles)

    % ---- angular grid ----------------------------------------------------
    cfg.grid.dtheta_deg  = 0.05;        % analysis grid step [deg]

    % ---- conventional synthesis -------------------------------------------
    cfg.synth.cheb_SLL_dB   = 30;       % Dolph-Chebyshev design sidelobe level (positive dB below peak)
    cfg.synth.taylor_SLL_dB = 30;       % Taylor design sidelobe level (positive dB below peak)
    cfg.synth.taylor_nbar   = 6;        % Taylor n-bar (2 <= nbar <= N-1)
    cfg.synth.base_taper    = 'chebyshev'; % taper that null steering starts from
    cfg.synth.custom_amp    = [];       % custom excitation: N amplitudes (empty = no custom design)
    cfg.synth.custom_phase_deg = [];    % custom excitation: N phases [deg]

    % ---- multiple simultaneous beams -----------------------------------------
    cfg.multibeam.angles_deg = [-25 25];   % beam directions (empty = skip)
    cfg.multibeam.taper      = 'chebyshev';
    cfg.multibeam.weights    = [];         % relative beam amplitudes (empty = equal)

    % ---- beam steering demo ------------------------------------------------
    cfg.steer.angles_deg   = [0 20 40 60];   % steering angles to compare
    cfg.steer.f_ratio      = [0.9 1.0 1.1];  % f/f0 values for beam-squint demonstration

    % ---- nulls -----------------------------------------------------------------
    cfg.null.angles_deg  = [-40 30];    % interference directions [deg from broadside]
    cfg.null.target_dB   = -60;         % required null depth for the evolutionary optimisers [dB]

    % ---- evolutionary optimisation ---------------------------------------------
    cfg.opt.seed              = 1;      % random seed (reproducibility)
    cfg.opt.maxFNBW_deg       = 20;     % sidelobe region = outside steer +/- maxFNBW/2
    cfg.opt.maxHPBW_deg       = 8.5;    % constraint: HPBW <= this [deg] (Inf disables)
    cfg.opt.pointTol_deg      = 1.0;    % allowed main-beam pointing error [deg]
    cfg.opt.optimizePhase     = true;   % optimise excitation phases (relative to steering phase)
    cfg.opt.symmetricAmplitude= false;  % enforce a_n = a_{N+1-n} (halves number of amplitude variables)
    cfg.opt.warmStart         = true;   % inject the null-steered base taper into the initial swarm/population
    cfg.opt.targetPSLL_dB     = [];     % desired PSLL [dB, negative]; empty = minimise without target (see cost_function)
    cfg.opt.spacingMode       = 'none'; % 'none' | 'uniform' (one common spacing) | 'nonuniform' (N-1 spacings)
    cfg.opt.dMin_lambda       = 0.3;    % spacing limits [wavelengths]; dMin is also the minimum-spacing constraint
    cfg.opt.dMax_lambda       = 0.9;
    cfg.opt.minAmp            = 0.0;    % lower bound of amplitudes (upper bound = 1)
    cfg.opt.dtheta_deg        = 0.25;   % coarse grid used inside the optimisers [deg]
    cfg.opt.wNull             = 2.0;    % penalty per dB of null violation
    cfg.opt.wBW               = 5.0;    % penalty per degree of HPBW violation
    cfg.opt.wPoint            = 10.0;   % penalty per degree of pointing error beyond tolerance
    cfg.opt.pso.nParticles    = 60;
    cfg.opt.pso.nIter         = 300;
    cfg.opt.pso.w_start       = 0.9;    % inertia weight (linearly decreased)
    cfg.opt.pso.w_end         = 0.4;
    cfg.opt.pso.c1            = 1.8;    % cognitive coefficient
    cfg.opt.pso.c2            = 1.8;    % social coefficient
    cfg.opt.ga.popSize        = 80;
    cfg.opt.ga.nGen           = 300;
    cfg.opt.ga.pCross         = 0.9;
    cfg.opt.ga.tournament     = 3;
    cfg.opt.ga.nElite         = 2;
    cfg.opt.ga.alpha          = 0.3;    % BLX-alpha crossover extension

    % ---- what to run / output ---------------------------------------------------
    cfg.run.conventional = true;
    cfg.run.steering     = true;
    cfg.run.nulls        = true;
    cfg.run.optimization = true;
    cfg.run.multibeam    = true;
    cfg.out.dir          = 'results';
    cfg.out.saveFigures  = true;
    cfg.out.saveData     = false;       % also write results.mat
    cfg.out.visible      = 'on';        % 'on' | 'off'
    cfg.out.floor_dB     = -60;         % plot floor [dB]
    cfg.out.plot3D_method= 'chebyshev';
end
