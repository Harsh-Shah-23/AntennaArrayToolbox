function r = espar_analyze(model, X, null_deg)
% Performance of the ESPAR for parasitic reactances X (N x 1 ohm).
%
% Power quantities (peak phasors, V_s = 1 V):  P_acc = 0.5 Re(V_in I_0^*),  V_in = V_s - Z_s I_0 is the voltage at
% the driven antenna port;  P_rad = I' Q I (far-field integral);  eta = P_rad / P_acc (ohmic wire loss and load loss).
% Directivity D = 4 pi U_max / P_rad (pattern only), gain = 4 pi U_max / P_acc = eta D, realised gain additionally
% includes the mismatch at the driven port. For imported impedance matrices the far field is an approximation that is
% not energy-consistent with Z_ant, so efficiency, gain and realised gain are reported as NaN there.
% D is the maximum of the horizontal-plane cut; for z-directed dipoles
% in one plane this is the global maximum (checked against a 3-D search in the validation tests).
    if nargin < 3, null_deg = []; end
    e = model.cfg.espar;  X = X(:);
    [I, ci] = espar_currents(model, X);
    P = model.geom.nPorts;  Zs = e.circuit.Zs_ohm;
    r.X = X;  r.I = I;  r.I_mag = abs(I);  r.I_phase_deg = angle(I)*180/pi;
    Vin = (model.Zant * I);  Vin = Vin(1) ;
    r.Zin = Vin / I(1);
    r.Gamma = (r.Zin - Zs) / (r.Zin + Zs);
    r.mismatch_dB = -10*log10(1 - abs(r.Gamma)^2);
    r.Pacc = 0.5*real(conj(I(1)) * (ci.V(1) - Zs*I(1)));
    r.Prad = real(I' * model.Q * I);
    r.Pload = 0.5*sum(real(diag(ci.Zload)) .* abs(I).^2);
    r.eta_rad = r.Prad / r.Pacc;
    if ~model.energyConsistent, r.eta_rad = NaN; end         % not defined: far field and Z_ant come from different models
    U = model.cP * abs(model.Gaz * I).^2;
    [Umax, ip] = max(U);
    r.phi_deg = model.phi_deg;  r.U = U;  r.pattern_dB = 10*log10(max(U / Umax, 1e-12));
    r.D = 4*pi*Umax / r.Prad;  r.D_dBi = 10*log10(r.D);
    r.gain_dBi = 10*log10(4*pi*Umax / r.Pacc);
    if ~model.energyConsistent, r.gain_dBi = NaN; end
    r.realized_gain_dBi = r.gain_dBi - r.mismatch_dB;
    mt = espar_azimuth_metrics(model.phi_deg, U, null_deg);
    r.peak_deg = mt.peak_deg;  r.HPBW_deg = mt.HPBW_deg;  r.FNBW_deg = mt.FNBW_deg;
    r.PSLL_dB = mt.PSLL_dB;  r.FB_dB = mt.FB_dB;
    r.null_deg = mt.null_deg;
    if isempty(null_deg)
        r.null_dB = [];
    else
        Gn = espar_embedded_pattern(model, 90, null_deg(:));
        r.null_dB = 10*log10(max(model.cP * abs(Gn * I).^2 / Umax, 1e-12)).';
    end
    r.P = P;
end
