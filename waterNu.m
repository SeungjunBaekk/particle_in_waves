function [nu]=waterNu(temp)
%WATERNU  Kinematic viscosity of fresh water.
%   nu = WATERNU(temp) returns nu [m^2/s] at the temperature temp [deg C].
%   temp must lie between 15 and 30 deg C and be a multiple of 0.1 deg C.
%   For other values the output is empty.

temp_real = 15:0.5:30;
nu_real = [1.1385 1.124 1.1093 1.0952 1.081 1.0676 1.054 1.0412 1.0282 1.0158 1.0034 0.9914 0.9795 0.968 0.9565 ...
    0.9455 0.9344 0.9238 0.9132 0.903 0.8927 0.8828 0.8729 0.8634 0.8539 0.8447 0.8356 0.8267 0.8179 0.8093 0.8007]*10^(-6);

temp_find = 15:0.1:30;
nu_find = interp1(temp_real,nu_real,temp_find,'cubic');
temp_ind = find(abs(temp_find - temp) < 0.001);
nu = nu_find(temp_ind);

end
