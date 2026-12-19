function C = compare_espar_equal_count(model, X, phi0_deg)
% Physically consistent comparison with the SAME elements, positions, frequency and wire model: the seven dipoles of
% the ESPAR ring are used as a conventional phased array with one RF channel per element.
%   ESPAR                       one driven port, reactive loads X, induced currents
%   Phased array, ideal currents 7 ideal current sources with uniform amplitude and steering phases -k r.u(phi0)
%                               (classical beamforming weights, mutual coupling does not change the port currents)
%   Phased array, voltage drive  the same weights applied as source voltages through Z_s: mutual coupling distorts the
%                               currents, I = (Z_ant + Z_s I) \ V (the usual coupling problem of phased arrays)
%   Maximum directivity          best possible 7-port excitation, I = Q^-1 G0^H (superdirective bound for ANY control
%                               scheme of this ring; large currents, narrow bandwidth, not a practical design)
% Assumptions: horizontal-plane target phi0, directivity of the pattern only (losses and mismatch are not included),
% identical MoM element model (use sigma = Inf for strictly lossless wires), no feed network or phase-shifter loss.
    P = model.geom.nPorts;  k = 2*pi/model.geom.lambda;
    G0 = espar_embedded_pattern(model, 90, phi0_deg);
    ux = [cosd(phi0_deg), sind(phi0_deg)];
    wSteer = exp(-1j * k * model.geom.pos * ux.');
    Zs = zeros(P);  Zs(1:P+1:end) = model.cfg.espar.circuit.Zs_ohm;
    names = {'ESPAR (1 RF channel)', 'Phased array, ideal currents', 'Phased array, voltage drive', 'Max. directivity (bound)'};
    I = {espar_currents(model, X), wSteer, (model.Zant + Zs) \ wSteer, model.Q \ G0'};
    chan = [1 P P P];
    C.names = names;  C.channels = chan;  C.I = I;  C.phi = model.phi_deg;
    C.D_dBi = zeros(1, 4);  C.HPBW_deg = zeros(1, 4);  C.PSLL_dB = zeros(1, 4);  C.peak_deg = zeros(1, 4);  C.pattern_dB = zeros(4, numel(model.phi_deg));
    C.D_phi0_dBi = zeros(1, 4);
    for i = 1:4
        Ii = I{i};  U = model.cP * abs(model.Gaz * Ii).^2;
        Prad = real(Ii' * model.Q * Ii);
        mt = espar_azimuth_metrics(model.phi_deg, U, []);
        C.D_dBi(i) = 10*log10(4*pi*max(U) / Prad);
        C.D_phi0_dBi(i) = 10*log10(4*pi*model.cP*abs(G0 * Ii)^2 / Prad);
        C.HPBW_deg(i) = mt.HPBW_deg;  C.PSLL_dB(i) = mt.PSLL_dB;  C.peak_deg(i) = mt.peak_deg;
        C.pattern_dB(i, :) = 10*log10(max(U / max(U), 1e-12)).';
    end
    C.D_bound_dBi = 10*log10(4*pi*model.cP * real(G0 * (model.Q \ G0')));
    C.control = {sprintf('%d reactances', P-1), sprintf('%d amplitudes + %d phases', P, P-1), sprintf('%d amplitudes + %d phases', P, P-1), 'all 7 complex currents'};
end
