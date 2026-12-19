function G = espar_embedded_pattern(model, theta_deg, phi_deg)
% Far-field operator G (one row per direction, one column per port) such that
%     E_theta(r, theta, phi) = j*eta0*k*exp(-j*k*r)/(4*pi*r) * G(theta, phi) * I
% where I holds the port currents. G = sin(theta) * integral of the z-directed current along every wire,
% weighted by the spatial phase exp(j*k*(r_hat . r')) (pattern multiplication is NOT used: the currents of the
% parasitic elements follow from the impedance matrix).
%   'mom'      : currents on the wires from the MoM solution (triangle basis transforms in closed form)
%   'imported' : half-wave-type sinusoidal current on every dipole, scaled to the port current (approximation)
    th = theta_deg(:);  ph = phi_deg(:);
    if numel(th) == 1, th = th * ones(size(ph)); end
    if numel(ph) == 1, ph = ph * ones(size(th)); end
    geom = model.geom;  k = 2*pi / geom.lambda;
    ct = cosd(th);  st = sind(th);
    M = numel(th);  P = geom.nPorts;
    spatial = zeros(M, P);
    for p = 1:P
        spatial(:, p) = exp(1j * k * st .* (geom.pos(p, 1)*cosd(ph) + geom.pos(p, 2)*sind(ph)));
    end
    if strcmp(model.source, 'mom')
        mom = model.mom;  nb = mom.nSeg - 1;
        s = k * mom.D * ct / 2;
        tri = mom.D * sinc_safe(s).^2;
        base = tri .* exp(1j * k * ct * mom.nodes.');                % M x nb, one wire centred at the origin
        B = zeros(M, P*nb);
        for p = 1:P
            B(:, (p-1)*nb + (1:nb)) = (st .* spatial(:, p)) .* base;
        end
        G = B * mom.X * model.Zant;
    else
        h = geom.L / 2;
        Fe = zeros(M, 1);
        ok = st > 1e-9;
        Fe(ok) = 2 * (cos(k*h*ct(ok)) - cos(k*h)) ./ (k * st(ok) * sin(k*h));
        G = spatial .* Fe;
    end
end

function y = sinc_safe(x)
    y = ones(size(x));
    nz = abs(x) > 1e-12;
    y(nz) = sin(x(nz)) ./ x(nz);
end
