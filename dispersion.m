function k = dispersion(h, T)
%DISPERSION  Wavenumber of a linear wave from the finite-depth dispersion relation.
%   k = DISPERSION(h,T) solves omega^2 = g*k*tanh(k*h) with omega = 2*pi/T.
%   h : water depth [m],  T : wave period [s],  k : wavenumber [rad/m].
%   For vectors h and T, k(i,j) is the wavenumber for h(i) and T(j).

w = 2 * pi ./ T;  % angular frequency
g = 9.81;

% Ensure h and T are column/row compatible
[h_grid, T_grid] = ndgrid(h, T);
omega_grid = 2 * pi ./ T_grid;

k = zeros(size(h_grid));

% Solve dispersion for each (h, T) pair
for i = 1:numel(k)
    omega = omega_grid(i);
    h_val = h_grid(i);
    f = @(k) omega^2 - g * k * tanh(k * h_val);
    k(i) = abs(fzero(f, 0.01));
end

end
