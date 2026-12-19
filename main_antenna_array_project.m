%% MAIN_ANTENNA_ARRAY_PROJECT
%  Multi-Objective Optimization of Antenna Array Radiation Patterns Using Evolutionary Algorithms
%  ULA synthesis (uniform / binomial / Dolph-Chebyshev / Taylor), beam steering, null steering,
%  PSO and GA minimisation of the peak sidelobe level under beamwidth, pointing and null constraints.
%
%  USAGE:  edit the parameters below, then run this script (F5) from the project folder.
%  Angle convention: theta from BROADSIDE in degrees (see src/default_config.m).
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(here);  setup_paths('conventional');

cfg = default_config();

% ---------------- array --------------------------------------------------------------------------
cfg.array.N         = 16;           % number of elements
cfg.array.d_lambda  = 0.5;          % spacing [wavelengths]
cfg.array.f0_Hz     = 3.0e9;        % operating frequency [Hz]
cfg.array.steer_deg = 0;            % desired main-beam direction [deg from broadside]
cfg.array.element   = 'isotropic';  % 'isotropic' or 'dipole'

% ---------------- conventional synthesis -----------------------------------------------------------
cfg.synth.cheb_SLL_dB   = 30;
cfg.synth.taylor_SLL_dB = 30;
cfg.synth.taylor_nbar   = 6;
cfg.synth.base_taper    = 'chebyshev';

% ---------------- interference / nulls ---------------------------------------------------------------
cfg.null.angles_deg = [-40 30];     % [] for none
cfg.null.target_dB  = -60;

% ---------------- optimisation requirements ---------------------------------------------------------------
cfg.opt.seed          = 1;          % reproducible runs
cfg.opt.maxFNBW_deg   = 20;         % sidelobe region starts at steer +/- maxFNBW/2
cfg.opt.maxHPBW_deg   = 8.5;        % half-power beamwidth limit
cfg.opt.optimizePhase = true;
cfg.opt.pso.nIter     = 300;
cfg.opt.ga.nGen       = 300;

% ---------------- output ------------------------------------------------------------------------------------
cfg.out.dir         = fullfile(here, 'results');
cfg.out.visible     = 'on';         % 'off' for batch runs

results = run_project(cfg); %#ok<NASGU>
