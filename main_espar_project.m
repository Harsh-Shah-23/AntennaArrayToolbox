% Parameter-driven entry point of the ESPAR application (independent of the conventional array application).
% Edit the parameters below and run from the project folder. Angles in degrees, reactances in ohm.
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(here);
withComparison = true;                    % the optional ESPAR-vs-array comparison needs the conventional code
if withComparison, setup_paths('all'); else, setup_paths('espar'); end

cfg = espar_default_config();
cfg.espar.f0_Hz = 2.4e9;
cfg.espar.geom.nPar = 6;                  % parasitic elements
cfg.espar.geom.r_lambda = 0.25;           % radial distance [wavelengths]
cfg.espar.geom.L_lambda = 0.48;           % dipole length
cfg.espar.geom.a_lambda = 0.004;          % wire radius
cfg.espar.model.source = 'mom';           % 'mom' or 'imported' (set cfg.espar.model.zFile)
cfg.espar.loads.Xmin = -200;  cfg.espar.loads.Xmax = 200;
cfg.espar.steer.phi0_deg = 0;
cfg.espar.null.angles_deg = [75 -75];
cfg.out.dir = fullfile(here, 'results');
cfg.out.visible = 'on';                   % 'off' for batch runs

results = run_espar_project(cfg); %#ok<NASGU>
