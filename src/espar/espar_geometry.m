function geom = espar_geometry(cfg)
% Element layout: driven element at the origin, parasitic elements on a circle (all z-directed dipoles).
    g = cfg.espar.geom;  f = cfg.espar.f0_Hz;
    lam = 299792458 / f;
    if isempty(g.angles_deg)
        ang = g.startAngle_deg + (0:g.nPar-1) * 360 / g.nPar;
    else
        ang = g.angles_deg(:).';
    end
    r = g.r_lambda * lam;
    geom.f = f;  geom.lambda = lam;
    geom.nPar = numel(ang);  geom.nPorts = geom.nPar + 1;
    geom.angles_deg = ang;
    geom.pos = [0 0; r*cosd(ang(:)), r*sind(ang(:))];
    geom.L = g.L_lambda * lam;  geom.a = g.a_lambda * lam;
    geom.r = r;
    d = squareform_dist(geom.pos);
    if any(d(~eye(geom.nPorts)) < 4*geom.a)
        error('espar_geometry:overlap', 'Elements are closer than four wire radii.');
    end
end

function d = squareform_dist(p)
    n = size(p, 1);  d = zeros(n);
    for i = 1:n, d(:, i) = sqrt((p(:, 1) - p(i, 1)).^2 + (p(:, 2) - p(i, 2)).^2); end
end
