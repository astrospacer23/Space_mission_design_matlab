% sec_2_1_1.m  -- Section 2.1.1
% Function RV2COE_211 (local) converts inertial state X=[r;v] to COEs
% coe = [a; e; i; RAAN; omega; theta], angles in radians.

clc; clear; close all;

mu = 3.986004418e5;  % km^3/s^2
X  = [4604.49276873138; 1150.81472538679; 4694.55079634563; -5.10903235110107; -2.48824074138143; 5.62098648967432];   

coe = RV2COE_211(X, mu);

fprintf('a     = %.6f km\n',     coe(1));
fprintf('e     = %.12f\n',       coe(2));
fprintf('i     = %.6f deg\n',    rad2deg(coe(3)));
fprintf('RAAN  = %.6f deg\n',    rad2deg(coe(4)));
fprintf('omega = %.6f deg\n',    rad2deg(coe(5)));
fprintf('theta = %.6f deg\n',    rad2deg(coe(6)));

% ================= Local function =================
function coe = RV2COE_211(X, mu)
% Inputs:
%   X  = [x;y;z;vx;vy;vz] (km, km/s)
%   mu = gravitational parameter (km^3/s^2)
% Output:
%   coe = [a; e; i; RAAN; omega; theta] (angles in rad)

    r = X(1:3); v = X(4:6);
    rn = norm(r); vn = norm(v);

    h  = cross(r, v);
    hn = norm(h);
    k  = [0;0;1];

    i   = acos( h(3)/hn );                   % inclination
    n   = cross(k, h);
    nn  = norm(n);

    evec = ( (vn^2 - mu/rn)*r - dot(r,v)*v ) / mu;
    ecc  = norm(evec);

    % RAAN
    if nn < 1e-12
        RAAN = 0;
    else
        RAAN = atan2( n(2), n(1) );
    end

    % Argument of perigee
    if ecc < 1e-12
        omega = 0;
    else
        if nn < 1e-12
            omega = atan2( evec(2), evec(1) );
        else
            omega = atan2( dot(cross(n,evec), h)/hn, dot(n,evec)/nn );
        end
    end

    % True anomaly
    if ecc < 1e-12
        theta = atan2( dot(cross(n,r), h)/hn, dot(n,r)/nn );
        if ~isfinite(theta), theta = atan2(r(2), r(1)); end
    else
        theta = atan2( dot(cross(evec,r), h)/hn, dot(evec,r) );
    end

    % Semi-major axis via vis-viva
    a = 1 / ( 2/rn - vn^2/mu );

    % Wrap angles to [-pi, pi]
    RAAN  = atan2( sin(RAAN),  cos(RAAN) );
    omega = atan2( sin(omega), cos(omega) );
    theta = atan2( sin(theta), cos(theta) );

    coe = [a; ecc; i; RAAN; omega; theta];
end
