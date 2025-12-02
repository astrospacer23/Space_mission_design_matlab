% sec_1_1_2.m  -- Section 1.1.2
% Compute true anomaly theta for ObjData 2 (2024 YR4) at t0 and t0+100 days
% Per assessment: use Sun-centered two-body, n = sqrt(mu/a^3), Tol = 1e-12

clc; clear; close all;

% Sun GM (km^3/s^2)
muS = 1.3271244e11;      % from assessment

% Time units
day = 86400;             % seconds

% ObjData 2 (2024 YR4) orbital elements at t0 (all angles in radians)
Obj2.t0 = 2460705.5;                       % JD 
Obj2.a  = 3.764419202360106E+08;           % km
Obj2.e  = 6.616071771587672E-01;
Obj2.i  = deg2rad(3.408286057191753E+00);  
Obj2.O  = deg2rad(2.713674649188756E+02);  
Obj2.w  = deg2rad(1.343644678984687E+02);  
Obj2.M  = deg2rad(1.693237490356061E+01);  % mean anomaly at t0 [rad]

Tol = 1e-12;             % per assessment

% Mean motion
n = sqrt(muS / Obj2.a^3);   % rad/s

% Mean anomaly at t0 and t0+100 days
M_t0     = Obj2.M;
M_t0_p100= Obj2.M + n*(100*day);

% True anomalies using Kepler solver
theta_t0      = Kepler_local(Obj2.e, M_t0,      Tol);
theta_t0_p100 = Kepler_local(Obj2.e, M_t0_p100, Tol);

% Display results
fprintf('2024 YR4 true anomaly at t0       : %.10f deg\n', rad2deg(theta_t0));
fprintf('2024 YR4 true anomaly at t0+100 d : %.10f deg\n', rad2deg(theta_t0_p100));

% ================== Local Kepler function (1.1.1) ==================
function theta = Kepler_local(e, M, Tol)
    % Wrap M to [-pi, pi]
    M = atan2(sin(M), cos(M));
    % Initial guess
    if e < 0.8, E = M; else, E = pi; end
    % Newton-Raphson
    diff = Inf;
    while abs(diff) > Tol
        f  = E - e*sin(E) - M;
        fp = 1 - e*cos(E);
        diff = f/fp;
        E = E - diff;
    end
    % True anomaly
    theta = 2*atan2( sqrt(1+e)*sin(E/2), sqrt(1-e)*cos(E/2) );
end
