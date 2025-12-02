function dXdt = TBP_ECI_122(~, X, mu)
% TBP_ECI_122  Two-Body Problem RHS in ECI (Section 1.2.2)
% Inputs:
%   X  = [x; y; z; vx; vy; vz]  (km, km/s)
%   mu = gravitational parameter (km^3/s^2)
% Output:
%   dXdt = [vx; vy; vz; ax; ay; az]

    r = X(1:3);
    rn = norm(r);
    aTB = -mu * r / rn^3;
    dXdt = [X(4:6); aTB];
end
