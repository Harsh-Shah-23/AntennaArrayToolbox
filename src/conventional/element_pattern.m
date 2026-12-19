function Ee = element_pattern(type, theta_deg)
% ELEMENT_PATTERN  Normalised element field-pattern magnitude in the plane of the array.
%   'isotropic' : Ee = 1.
%   'dipole'    : half-wave dipoles collinear with the array axis (z-directed, array along z),
%                 E(psi) = cos(pi/2*cos(psi)) / sin(psi), psi = angle from the axis, u = cos(psi) = sin(theta):
%                 Ee(u) = cos(pi*u/2)/sqrt(1-u^2), Ee(0)=1, Ee(+-1)=0.
%   Mutual coupling between elements is NOT modelled.
    switch lower(type)
        case 'isotropic'
            Ee = ones(size(theta_deg));
        case 'dipole'
            u = sind(theta_deg);
            Ee = zeros(size(u));
            ok = abs(u) < 1 - 1e-12;
            Ee(ok) = cos(pi*u(ok)/2) ./ sqrt(1 - u(ok).^2);
        otherwise
            error('element_pattern:type', 'Unknown element type "%s".', type);
    end
end
