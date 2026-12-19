function E = total_pattern(w, d_lambda, element, theta_deg)
% TOTAL_PATTERN  Complex total pattern = element pattern x array factor (pattern multiplication).
    E = element_pattern(element, theta_deg) .* array_factor(w, d_lambda, theta_deg);
end
