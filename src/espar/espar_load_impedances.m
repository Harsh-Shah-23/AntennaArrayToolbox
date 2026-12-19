function Zl = espar_load_impedances(model, X)
% Diagonal load matrix of the P ports for parasitic reactances X (N x 1, ohm).
% Z_n = R_n + j*X_n with R_n = |X_n|/Q_load (0 for ideal reactive loads); X > 0 inductive, X < 0 capacitive.
    X = X(:);
    if numel(X) ~= model.geom.nPar, error('espar_load_impedances:size', 'Expected %d reactances.', model.geom.nPar); end
    Q = model.cfg.espar.circuit.loadQ;
    R = zeros(size(X));
    if isfinite(Q), R = abs(X) / Q; end
    Zl = diag([0; R + 1j*X]);
end
