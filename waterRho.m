function [rho]=waterRho(temp)
%WATERRHO  Density of fresh water.
%   rho = WATERRHO(temp) returns rho [kg/m^3] at the temperature temp [deg C].
%   temp must lie between 15 and 30 deg C and be a multiple of 0.1 deg C.
%   For other values the output is empty.

temp_real = 15:0.5:30;
rho_real = [999.1026 999.0258 998.946 998.8634 998.7779 998.6896 998.5986 998.5048 998.4082 998.309 998.2071 998.1026 ...
    997.9955 997.8858 997.7735 997.6587 997.5415 997.4217 997.2995 997.1749 997.0479 996.9185 996.7867 996.6526 996.5162 ...
    996.3775 996.2365 996.0933 995.9478 995.8001 995.6502];

temp_find = 15:0.1:30;
rho_find = interp1(temp_real,rho_real,temp_find,'cubic');
temp_ind = find(abs(temp_find - temp) < 0.001);
rho = rho_find(temp_ind);

end
