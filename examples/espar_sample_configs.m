function cfg = espar_sample_configs(name)
% Ready-made ESPAR configurations.
%   'default'   one driven + six parasitic dipoles on r = 0.25 lambda, 2.4 GHz
%   'five'      five parasitic elements, r = 0.2 lambda, 5.8 GHz, discrete reactances (8 states)
%   'lossy'     default geometry with finite conductivity and load Q = 30 (efficiency study)
%   'imported'  impedance matrix read from a file (set cfg.espar.model.zFile before use)
% Usage: setup_paths('all'); addpath('examples'); run_espar_project(espar_sample_configs('five'));
    cfg = espar_default_config();
    switch lower(name)
        case 'default'
        case 'five'
            cfg.espar.f0_Hz = 5.8e9;
            cfg.espar.geom.nPar = 5;  cfg.espar.geom.r_lambda = 0.2;
            cfg.espar.loads.discrete = true;  cfg.espar.loads.nStates = 8;
            cfg.espar.steer.angles_deg = [0 36 72 100];
            cfg.espar.null.angles_deg = [150 -150];
        case 'lossy'
            cfg.espar.model.sigma = 5.8e7;  cfg.espar.circuit.loadQ = 30;
        case 'imported'
            cfg.espar.model.source = 'imported';  cfg.espar.model.zFile = 'zmatrix_2p4GHz.s7p';
        otherwise
            error('espar_sample_configs:name', 'Unknown configuration "%s".', name);
    end
end
