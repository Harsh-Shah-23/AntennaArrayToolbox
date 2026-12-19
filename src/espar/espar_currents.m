function [I, info] = espar_currents(model, X)
% Port currents from  (Z_ant + Z_load + Z_source) I = V,  V = [1 V; 0; ...; 0] (only the driven port is excited).
    P = model.geom.nPorts;
    Zs = zeros(P);  Zs(1, 1) = model.cfg.espar.circuit.Zs_ohm;
    Zl = espar_load_impedances(model, X);
    A = model.Zant + Zl + Zs;
    V = zeros(P, 1);  V(1) = 1;
    if rcond(A) < 1e-13, warning('espar_currents:singular', 'Nearly singular system matrix.'); end
    I = A \ V;
    info.A = A;  info.V = V;  info.Zload = Zl;
end
