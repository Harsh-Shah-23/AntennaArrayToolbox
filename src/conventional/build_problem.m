function P = build_problem(cfg)
% BUILD_PROBLEM  Pre-compute everything the optimisers need (once), as a struct P.
%
%   Decision vector x = [ amplitude variables ; phase variables (optional) ; spacing variables (optional) ]
%     spacing: opt.spacingMode 'uniform' (1 common spacing) or 'nonuniform' (N-1 adjacent spacings), each in [dMin, dMax]
%     amplitudes a_n in [minAmp, 1]  (N variables, or ceil(N/2) when symmetricAmplitude = true)
%     phases phi_n in [-pi, pi]      (N variables, only when optimizePhase = true; added to the
%                                     steering phase so phi = 0 is the plain steered taper)
%   Excitation:  w_n = a_n * exp( j*( phi_n + steering_phase_n ) )
%
%   Cost (to be MINIMISED, all in dB):
%     J = PSLL_dB(outside |theta - theta0| <= maxFNBW/2)           [sidelobe objective]
%         + wNull  * sum_i max(0, null_i_dB - target_dB)            [null constraints]
%         + wBW    * max(0, HPBW - maxHPBW)                         [beamwidth constraint]
%         + wPoint * max(0, |theta_peak - theta0| - pointTol)       [pointing constraint]
    o = cfg.opt;  a = cfg.array;
    P.N = a.N;  P.d = a.d_lambda;  P.theta0 = a.steer_deg;
    P.theta = (-90:o.dtheta_deg:90).';
    if P.theta(end) ~= 90, P.theta(end+1) = 90; end
    u = sind(P.theta);
    x = element_positions(P.N, P.d);
    P.E = exp(1j*2*pi*(u * x.'));                         % M x N steering matrix: AF = E*w
    P.ph0 = steering_phases(P.N, P.d, P.theta0);          % N x 1
    P.slMask = abs(P.theta - P.theta0) > o.maxFNBW_deg/2; % sidelobe region
    if ~any(P.slMask)
        error('build_problem:mask', 'maxFNBW_deg leaves no sidelobe region.');
    end
    P.nullDeg = cfg.null.angles_deg(:).';
    P.En = exp(1j*2*pi*(sind(P.nullDeg(:)) * x.'));       % K x N
    P.nullTarget = cfg.null.target_dB;
    P.maxHPBW = o.maxHPBW_deg;  P.pointTol = o.pointTol_deg;
    P.targetPSLL = o.targetPSLL_dB;
    P.wNull = o.wNull;  P.wBW = o.wBW;  P.wPoint = o.wPoint;
    P.optimizePhase = o.optimizePhase;
    P.symAmp = o.symmetricAmplitude;
    if P.symAmp, P.nAmp = ceil(P.N/2); else, P.nAmp = P.N; end
    P.nPhase = P.optimizePhase * P.N;
    P.spacingMode = lower(o.spacingMode);
    switch P.spacingMode
        case 'uniform',    P.nSpace = 1;
        case 'nonuniform', P.nSpace = P.N - 1;
        otherwise,         P.nSpace = 0;
    end
    P.varSpacing = P.nSpace > 0;
    P.nVar = P.nAmp + P.nPhase + P.nSpace;
    % spacing variables are bounded by [dMin, dMax]: dMin is the minimum-spacing constraint between adjacent elements
    P.lb = [o.minAmp*ones(P.nAmp,1); -pi*ones(P.nPhase,1); o.dMin_lambda*ones(P.nSpace,1)];
    P.ub = [ones(P.nAmp,1);           pi*ones(P.nPhase,1);  o.dMax_lambda*ones(P.nSpace,1)];
    P.u = u;
    P.symIdx = [1:ceil(P.N/2), floor(P.N/2):-1:1].';      % maps half amplitudes to all N
end
