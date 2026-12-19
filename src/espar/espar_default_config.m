function cfg = espar_default_config()
% Default parameters of the ESPAR application (struct cfg.espar plus cfg.out).
%
% Conventions: time dependence exp(+j*w*t); azimuth phi is measured counter-clockwise from the +x axis in the
% horizontal plane; theta is the polar angle from the vertical (z) axis. The dipoles are z-directed.
% Port 1 is the driven (central) element, ports 2..N+1 are the parasitic elements.
% A load Z = j*X is inductive for X > 0 and capacitive for X < 0.
    g.nPar        = 6;          % number of parasitic elements
    g.r_lambda    = 0.25;       % radial distance of the parasitic elements [wavelengths at f0]
    g.startAngle_deg = 0;       % azimuth of parasitic element 1 [deg]
    g.angles_deg  = [];         % explicit azimuths of the parasitic elements (overrides nPar / startAngle)
    g.L_lambda    = 0.48;       % dipole length [wavelengths]
    g.a_lambda    = 0.004;      % wire radius [wavelengths]
    cfg.espar.geom = g;

    cfg.espar.f0_Hz = 2.4e9;

    m.source   = 'mom';         % 'mom' (built-in thin-wire MoM) | 'imported' (impedance matrix from file)
    m.nSeg     = 40;            % MoM segments per dipole (even)
    m.gapWidth_lambda = 0.01;   % feed-gap width [wavelengths], independent of nSeg (0 = delta gap of width L/nSeg)
    m.sigma    = 5.8e7;         % wire conductivity [S/m] (Inf = lossless)
    m.zFile    = '';            % Touchstone (.sNp) or CSV impedance matrix for source = 'imported'
    cfg.espar.model = m;

    c.Zs_ohm   = 50;            % source impedance at the driven port
    c.loadQ    = Inf;           % quality factor of the reactive loads (loss resistance = |X|/Q); Inf = lossless
    cfg.espar.circuit = c;

    l.Xmin     = -200;          % reactance limits [ohm]
    l.Xmax     = 200;
    l.discrete = false;         % true: reactances restricted to nStates equally spaced values in [Xmin, Xmax]
    l.nStates  = 8;
    l.Xstates  = [];            % optional explicit list of available reactances (overrides nStates)
    cfg.espar.loads = l;

    cfg.espar.steer.phi0_deg   = 0;
    cfg.espar.steer.angles_deg = [0 30 60 120 180 240 300];
    cfg.espar.null.angles_deg  = [75 -75];
    cfg.espar.null.target_dB   = -20;

    o.objective    = 'direction';   % 'direction' | 'maxgain' | 'sidelobe' | 'null' | 'unwanted'
    o.weights      = struct();      % optional override of the preset weights (wG, wS, wN, wU, wP, wB)
    o.realizedGain = true;          % gain terms use realised gain (mismatch at the driven port included)
    o.maxHPBW_deg  = Inf;
    o.mainSector_deg = 100;         % full width of the wanted sector (sidelobe and unwanted-radiation objectives)
    o.pointTol_deg = 3;
    o.seed         = 1;
    o.pso = struct('nParticles', 40, 'nIter', 150, 'w_start', 0.9, 'w_end', 0.4, 'c1', 1.8, 'c2', 1.8);
    o.ga  = struct('popSize', 60, 'nGen', 150, 'pCross', 0.9, 'tournament', 3, 'nElite', 2, 'alpha', 0.3);
    cfg.espar.opt = o;

    cfg.espar.grid.dphi_deg = 1;
    cfg.out.dir = 'results';
    cfg.out.saveFigures = true;
    cfg.out.saveData = false;       % also write espar_results.mat
    cfg.out.visible = 'on';
    cfg.out.floor_dB = -30;
end
