function model = espar_build_model(cfg)
% Build the ESPAR model: geometry, port impedance matrix Z_ant, far-field operator and radiated-power matrix Q.
%   P_rad = I' * Q * I  for port currents I (peak values), U(theta,phi) = cP * |G I|^2 [W/sr].
    cfg = espar_validate_config(cfg);
    e = cfg.espar;
    model.cfg = cfg;
    model.geom = espar_geometry(cfg);
    model.source = lower(e.model.source);
    model.energyConsistent = strcmp(model.source, 'mom');   % imported matrices use an approximate sinusoidal far field
    geom = model.geom;
    if strcmp(model.source, 'mom')
        [model.Zant, model.mom] = espar_mom_impedance(geom.pos, geom.L, geom.a, geom.f, e.model.nSeg, e.model.sigma, e.model.gapWidth_lambda * geom.lambda);
    else
        Z = espar_import_zmatrix(e.model.zFile, geom.f);
        if size(Z, 1) ~= geom.nPorts
            error('espar_build_model:size', 'Imported matrix is %dx%d but the geometry has %d ports.', size(Z, 1), size(Z, 2), geom.nPorts);
        end
        model.Zant = Z;
    end
    eta0 = 120*pi;  k = 2*pi / geom.lambda;
    model.cP = eta0 * k^2 / (32*pi^2);
    [xq, wq] = gauss_legendre_nodes(40);                              % nodes in cos(theta) on [-1, 1]
    xq = 2*xq - 1;  wq = 2*wq;
    nphi = 90;
    [XQ, PH] = ndgrid(xq, (0:nphi-1)*360/nphi);
    WQ = repmat(wq(:), 1, nphi) * (2*pi/nphi);
    Gq = espar_embedded_pattern(model, acosd(XQ(:)), PH(:));
    model.Q = Gq' * (Gq .* WQ(:)) * model.cP;
    model.Q = (model.Q + model.Q') / 2;
    model.phi_deg = (-180:e.grid.dphi_deg:180-e.grid.dphi_deg).';
    model.Gaz = espar_embedded_pattern(model, 90, model.phi_deg);
end
