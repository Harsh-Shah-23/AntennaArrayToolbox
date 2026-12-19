function P = espar_build_problem(model, objective, phi0, null_deg)
% Pre-compute the data used by the optimiser cost function for one objective and one target direction.
%
% Cost J (dB, minimised) = -wG*Gain(phi0) [realised gain if opt.realizedGain] + wS*PSLL + wN*sum(max(0, null - target)) + wU*F_out
%                          + wP*max(0, |peak - phi0| - tol) + wB*max(0, HPBW - maxHPBW)
% PSLL and F_out refer to the azimuth region outside the wanted sector (width opt.mainSector_deg centred on phi0);
% F_out is the fraction of the horizontal-plane power outside that sector [dB].
    cfg = model.cfg;  e = cfg.espar;  o = e.opt;
    if nargin < 2 || isempty(objective), objective = o.objective; end
    if nargin < 3 || isempty(phi0), phi0 = e.steer.phi0_deg; end
    if nargin < 4, null_deg = e.null.angles_deg; end
    w = struct('wG', 0, 'wS', 0, 'wN', 0, 'wU', 0, 'wP', 1, 'wB', 5);
    switch lower(objective)
        case 'direction', w.wG = 1;
        case 'maxgain',   w.wG = 1;  w.wP = 0;
        case 'sidelobe',  w.wG = 0.3;  w.wS = 1;
        case 'null',      w.wG = 1;  w.wN = 1;
        case 'unwanted',  w.wG = 0.3;  w.wU = 1;
        otherwise, error('espar_build_problem:objective', 'Unknown objective "%s".', objective);
    end
    f = fieldnames(o.weights);
    for i = 1:numel(f), w.(f{i}) = o.weights.(f{i}); end
    P.w = w;  P.objective = lower(objective);  P.phi0 = phi0;
    P.nPar = model.geom.nPar;  P.nPorts = model.geom.nPorts;
    Zs = zeros(P.nPorts);  Zs(1, 1) = e.circuit.Zs_ohm;
    P.A0 = model.Zant + Zs;
    P.V = [1; zeros(P.nPar, 1)];
    P.Zs = e.circuit.Zs_ohm;
    P.loadQ = e.circuit.loadQ;
    P.Q = model.Q;  P.cP = model.cP;  P.Gaz = model.Gaz;  P.phi = model.phi_deg;
    P.dphi = P.phi(2) - P.phi(1);
    P.G0 = espar_embedded_pattern(model, 90, phi0);
    P.nullDeg = null_deg(:).';
    P.Gn = [];
    if ~isempty(P.nullDeg), P.Gn = espar_embedded_pattern(model, 90, P.nullDeg(:)); end
    P.nullTarget = e.null.target_dB;
    P.sector = abs(wrap180(P.phi - phi0)) <= o.mainSector_deg/2;
    P.realized = o.realizedGain;  P.energyConsistent = model.energyConsistent;
    P.tol = o.pointTol_deg;  P.maxHPBW = o.maxHPBW_deg;
    P.discrete = e.loads.discrete;
    P.states = espar_reactance_states(e.loads);
    P.Xmin = e.loads.Xmin;  P.Xmax = e.loads.Xmax;
    if P.discrete
        P.lb = zeros(P.nPar, 1);  P.ub = numel(P.states) * ones(P.nPar, 1);
    else
        P.lb = P.Xmin * ones(P.nPar, 1);  P.ub = P.Xmax * ones(P.nPar, 1);
    end
    P.nVar = P.nPar;
end

function a = wrap180(a)
    a = mod(a + 180, 360) - 180;
end
