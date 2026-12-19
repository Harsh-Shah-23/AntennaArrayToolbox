function cfg = espar_validate_config(cfg)
% Merge a user configuration with the defaults and check every field.
    if nargin < 1, cfg = struct(); end
    cfg = merge_struct(espar_default_config(), cfg);
    e = cfg.espar;  g = e.geom;
    need = @(c, msg) assert_cfg(c, msg);
    need(isnumeric(e.f0_Hz) && isscalar(e.f0_Hz) && e.f0_Hz > 0 && isfinite(e.f0_Hz), 'espar.f0_Hz must be a positive scalar.');
    if isempty(g.angles_deg)
        need(isnumeric(g.nPar) && isscalar(g.nPar) && g.nPar == floor(g.nPar) && g.nPar >= 1 && g.nPar <= 24, ...
             'geom.nPar must be an integer in [1, 24].');
    else
        need(isnumeric(g.angles_deg) && all(isfinite(g.angles_deg(:))), 'geom.angles_deg must be numeric.');
    end
    need(isnumeric(g.r_lambda) && isscalar(g.r_lambda) && g.r_lambda >= 0.05 && g.r_lambda <= 2, ...
         'geom.r_lambda must be in [0.05, 2] wavelengths.');
    need(g.L_lambda > 0.1 && g.L_lambda < 1.0, 'geom.L_lambda must be in (0.1, 1) wavelengths.');
    need(g.a_lambda > 0 && g.a_lambda < g.L_lambda/20, 'geom.a_lambda must satisfy 0 < a < L/20.');
    m = e.model;
    need(any(strcmpi(m.source, {'mom', 'imported'})), 'model.source must be ''mom'' or ''imported''.');
    need(m.nSeg >= 4 && mod(m.nSeg, 2) == 0 && m.nSeg <= 80, 'model.nSeg must be an even integer in [4, 80].');
    need(m.gapWidth_lambda >= 0 && m.gapWidth_lambda < 0.2*g.L_lambda, 'model.gapWidth_lambda must be in [0, 0.2 L).');
    need(m.sigma > 0, 'model.sigma must be positive (Inf for lossless).');
    if strcmpi(m.source, 'imported')
        need(ischar(m.zFile) && ~isempty(m.zFile), 'model.zFile is required for source = ''imported''.');
    end
    need(e.circuit.Zs_ohm > 0 && isfinite(e.circuit.Zs_ohm), 'circuit.Zs_ohm must be positive.');
    need(e.circuit.loadQ > 0, 'circuit.loadQ must be positive (Inf = lossless).');
    l = e.loads;
    need(l.Xmin < l.Xmax && isfinite(l.Xmin) && isfinite(l.Xmax), 'loads.Xmin must be below loads.Xmax.');
    need(l.nStates >= 2 && l.nStates == floor(l.nStates), 'loads.nStates must be an integer >= 2.');
    need(isempty(l.Xstates) || (isnumeric(l.Xstates) && numel(l.Xstates) >= 2 && all(isfinite(l.Xstates))), ...
         'loads.Xstates must contain at least two finite values.');
    need(isnumeric(e.steer.phi0_deg) && isscalar(e.steer.phi0_deg) && isfinite(e.steer.phi0_deg), 'steer.phi0_deg must be a finite scalar.');
    need(isempty(e.null.angles_deg) || all(isfinite(e.null.angles_deg(:))), 'null.angles_deg must be finite.');
    need(e.null.target_dB < 0, 'null.target_dB must be negative.');
    o = e.opt;
    need(any(strcmpi(o.objective, {'direction', 'maxgain', 'sidelobe', 'null', 'unwanted'})), 'opt.objective is not recognised.');
    need(o.mainSector_deg > 10 && o.mainSector_deg < 340, 'opt.mainSector_deg must be in (10, 340).');
    need(o.pointTol_deg >= 0 && o.maxHPBW_deg > 0, 'opt.pointTol_deg >= 0 and opt.maxHPBW_deg > 0 required.');
    need(o.seed >= 0 && o.seed == floor(o.seed), 'opt.seed must be a non-negative integer.');
    need(o.pso.nParticles >= 5 && o.pso.nIter >= 1 && o.ga.popSize >= 6 && o.ga.nGen >= 1, 'Invalid PSO/GA sizes.');
    need(e.grid.dphi_deg > 0 && e.grid.dphi_deg <= 5, 'grid.dphi_deg must be in (0, 5].');
end

function assert_cfg(c, msg)
    if ~c, error('espar_validate_config:invalid', '%s', msg); end
end
