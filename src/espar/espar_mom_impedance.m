function [Z, mom] = espar_mom_impedance(pos, L, a, f, nSeg, sigma, gapWidth)
% Port impedance matrix of parallel, vertical (z-directed) thin-wire dipoles by the Method of Moments.
%
% Formulation (time convention exp(+j*w*t)): Pocklington equation with the reduced (thin-wire) kernel
% G(R) = exp(-j*k*R)/(4*pi*R), R = sqrt((z-z')^2 + rho^2), where rho = a for self terms and rho = the
% centre-to-centre distance for mutual terms. Galerkin testing with triangular basis functions T_n gives
%     Z_mn = j*w*mu0 * integral integral [ T_m T_n - T_m' T_n' / k^2 ] G dz dz'.
% Every dipole is centre-fed. gapWidth = 0 (default) is the classical delta gap at the middle node (its physical
% width is then the segment length L/nSeg, as in NEC). gapWidth > 0 spreads the source voltage uniformly over a gap
% of that width (E = V/g) independent of the segmentation; the port current is the gap-averaged current, so that
% V*I* is exactly the power delivered by the gap field and Z stays reciprocal. Wire loss is added as a surface resistance
% Rs/(2*pi*a) per unit length (sigma = Inf for lossless wires).
%
% pos    P x 2 wire positions [m]              L, a   wire length and radius [m]
% nSeg   even number of segments per wire      Z      P x P port impedance matrix [ohm]
% mom    quantities needed for the far field of the wire currents
    c0 = 299792458;  mu0 = 4e-7*pi;
    w = 2*pi*f;  k = w / c0;
    if nargin < 7, gapWidth = 0; end
    P = size(pos, 1);  S = nSeg;  D = L / S;
    if mod(S, 2) ~= 0 || S < 4, error('espar_mom_impedance:seg', 'nSeg must be an even integer >= 4.'); end
    if a <= 0 || a >= L/20, error('espar_mom_impedance:radius', 'Thin-wire model requires 0 < a < L/20.'); end
    if D < 1.5*a, error('espar_mom_impedance:gap', 'Segment length L/nSeg must be at least 1.5 wire radii (reduce nSeg).'); end

    lags = -(S-1):(S-1);
    gSelf = lag_integrals(lags, D, a, k, true);
    selfBlock = assemble_block(gSelf, S, D, k, w*mu0);

    nb = S - 1;  K = P*nb;
    Zm = zeros(K);
    idx = @(i) (i-1)*nb + (1:nb);
    for i = 1:P
        Zm(idx(i), idx(i)) = selfBlock;
        for j = i+1:P
            rho = norm(pos(i, :) - pos(j, :));
            if rho < 2*a, error('espar_mom_impedance:overlap', 'Wires %d and %d overlap.', i, j); end
            B = assemble_block(lag_integrals(lags, D, rho, k, false), S, D, k, w*mu0);
            Zm(idx(i), idx(j)) = B;
            Zm(idx(j), idx(i)) = B.';
        end
    end
    if isfinite(sigma)
        Rl = sqrt(pi*f*mu0/sigma) / (2*pi*a);                       % ohm per metre
        T = Rl*D*(diag(2/3*ones(nb, 1)) + diag(ones(nb-1, 1)/6, 1) + diag(ones(nb-1, 1)/6, -1));
        for i = 1:P, Zm(idx(i), idx(i)) = Zm(idx(i), idx(i)) + T; end
    end

    centre = S/2;                                                   % middle node of each wire
    e1 = zeros(nb, 1);
    if gapWidth <= 0
        e1(centre) = 1;
    else
        zn = -L/2 + (1:nb).' * D;
        e1 = (tri_integral(gapWidth/2, zn, D) - tri_integral(-gapWidth/2, zn, D)) / gapWidth;
    end
    E = zeros(K, P);
    for i = 1:P, E((i-1)*nb + (1:nb), i) = e1; end
    X = Zm \ E;                                                     % wire currents for unit gap voltages
    Z = inv(E.' * X);
    Z = (Z + Z.') / 2;

    mom.X = X;  mom.Zmom = Zm;  mom.nSeg = S;  mom.D = D;  mom.L = L;  mom.a = a;
    mom.gapWidth = gapWidth;  mom.pos = pos;  mom.k = k;  mom.nodes = -L/2 + (1:nb).' * D;  mom.centre = centre;
end

function g = lag_integrals(lags, D, rho, k, sameWire)
% Segment-pair integrals for observation segment [0,D] and source segment [lag*D, (lag+1)*D].
%   g.rr, g.rf, g.fr, g.ff : integral of phi_a(z) phi_b(z') G (a = observation, b = source; r = rising, f = falling)
%   g.o                    : integral of G (used for the derivative term)
    nq = 8;  nqo = 24;
    [xq, wq] = gauss_legendre_nodes(nq);
    n = numel(lags);
    g.rr = zeros(1, n);  g.rf = g.rr;  g.fr = g.rr;  g.ff = g.rr;  g.o = g.rr;
    for i = 1:n
        l = lags(i);
        zo = D*xq;  zs = (l + xq.')*D;
        R = sqrt((zo - zs).^2 + rho^2);
        if sameWire
            Gs = (exp(-1j*k*R) - 1) ./ (4*pi*R);                   % smooth remainder, singular 1/(4 pi R) added analytically
        else
            Gs = exp(-1j*k*R) ./ (4*pi*R);
        end
        W = (wq * wq.') * D^2;
        po = [xq, 1-xq];  ps = [xq, 1-xq];                          % [rising falling] shape values
        g.rr(i) = sum(sum(W .* (po(:, 1) * ps(:, 1).') .* Gs));
        g.rf(i) = sum(sum(W .* (po(:, 1) * ps(:, 2).') .* Gs));
        g.fr(i) = sum(sum(W .* (po(:, 2) * ps(:, 1).') .* Gs));
        g.ff(i) = sum(sum(W .* (po(:, 2) * ps(:, 2).') .* Gs));
        g.o(i)  = sum(sum(W .* Gs));
        if sameWire
            [xo, wo] = gauss_legendre_nodes(nqo);
            z = D*xo;  s1 = l*D - z;  s2 = (l+1)*D - z;
            I1 = asinh(s2/rho) - asinh(s1/rho);
            I2 = sqrt(s2.^2 + rho^2) - sqrt(s1.^2 + rho^2);
            inR = (-s1.*I1 + I2) / D;                               % integral of rising source shape / R
            inF = ( s2.*I1 - I2) / D;                               % integral of falling source shape / R
            wz = wo*D/(4*pi);
            g.rr(i) = g.rr(i) + sum(wz .* xo .* inR);
            g.rf(i) = g.rf(i) + sum(wz .* xo .* inF);
            g.fr(i) = g.fr(i) + sum(wz .* (1-xo) .* inR);
            g.ff(i) = g.ff(i) + sum(wz .* (1-xo) .* inF);
            g.o(i)  = g.o(i)  + sum(wz .* I1);
        end
    end
end

function B = assemble_block(g, S, D, k, wmu)
% Assemble the (S-1)x(S-1) impedance block from the lag integrals.
    nb = S - 1;  B = zeros(nb);
    ph = {'r', 'f'};
    for s = 1:S
        om = [s, s-1];  ot = [s <= S-1, s >= 2];                    % observation basis: rising on s, falling on s-1
        for t = 1:S
            sm = [t, t-1];  st = [t <= S-1, t >= 2];
            il = t - s + S;
            for a = 1:2
                if ~ot(a), continue; end
                for b = 1:2
                    if ~st(b), continue; end
                    da = 3 - 2*a;  db = 3 - 2*b;                    % derivative signs: rising +1, falling -1
                    val = g.([ph{a} ph{b}])(il) - da*db/(k^2*D^2) * g.o(il);
                    B(om(a), sm(b)) = B(om(a), sm(b)) + 1j*wmu*val;
                end
            end
        end
    end
end

function v = tri_integral(z, zn, D)
% Integral from -inf to z of the unit triangle centred at zn with half width D.
    u = z - zn;
    v = zeros(size(u));
    m1 = u > -D & u <= 0;   v(m1) = (u(m1) + D).^2 / (2*D);
    m2 = u > 0 & u < D;     v(m2) = D - (D - u(m2)).^2 / (2*D);
    v(u >= D) = D;
end
