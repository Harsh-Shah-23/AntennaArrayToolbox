function ph = steering_phases(N, d_lambda, steer_deg)
% STEERING_PHASES  Excitation phases [rad] that point the main beam to steer_deg (from broadside).
%
%   AF = sum a_n exp(j*2*pi*x_n*sin(theta)) * exp(j*ph_n)  is maximal at theta0 when
%   ph_n = -2*pi*x_n*sin(theta0).
%   The progressive phase between adjacent elements is  beta = -2*pi*d*sin(theta0).
%   (Element n+1 LAGS element n by 2*pi*d*sin(theta0) for theta0 > 0 under exp(+jwt).)
    ph = -2*pi * element_positions(N, d_lambda) * sind(steer_deg);
end
