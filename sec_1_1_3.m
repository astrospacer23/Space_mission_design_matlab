% sec_1_1_3.m  -- Section 1.1.3
% Compute r,v at t0 and t0+100 days for ObjData 2 (2024 YR4)
% Sun-centered, n = sqrt(mu/a^3), Tol = 1e-12

clc; clear; close all;

% Sun GM (km^3/s^2)
muS = 1.3271244e11;

% Time
day = 86400;

% ObjData 2 (angles in radians)
Obj2.t0 = 2460705.5;                       
Obj2.a  = 3.764419202360106E+08;           % km
Obj2.e  = 6.616071771587672E-01;
Obj2.i  = deg2rad(3.408286057191753E+00);
Obj2.O  = deg2rad(2.713674649188756E+02);
Obj2.w  = deg2rad(1.343644678984687E+02);
Obj2.M  = deg2rad(1.693237490356061E+01);

Tol = 1e-12;

% Mean motion and mean anomalies
n = sqrt(muS / Obj2.a^3);            % rad/s
M_t0      = Obj2.M;
M_t0p100  = Obj2.M + n*(100*day);

% True anomalies via Kepler
th_t0     = Kepler_local(Obj2.e, M_t0,     Tol);
th_t0p100 = Kepler_local(Obj2.e, M_t0p100, Tol);

% COE vectors at both epochs
oe_t0     = [Obj2.a; Obj2.e; Obj2.i; Obj2.O; Obj2.w; th_t0];
oe_t0p100 = [Obj2.a; Obj2.e; Obj2.i; Obj2.O; Obj2.w; th_t0p100];

% Convert to state vectors
X_t0      = COE2RV_local(oe_t0,     muS);
X_t0p100  = COE2RV_local(oe_t0p100, muS);

format long g
disp('State at t0 (r[km], v[km/s]):'); disp(X_t0');
disp('State at t0 + 100 days (r[km], v[km/s]):'); disp(X_t0p100');
format short

% Print results
fprintf('State at t0 (r[km], v[km/s]):\n');
disp(X_t0');

fprintf('State at t0 + 100 days (r[km], v[km/s]):\n');
disp(X_t0p100');

% ================== Local functions ==================

function theta = Kepler_local(e, M, Tol)
    M = atan2(sin(M), cos(M));
    if e < 0.8, E = M; else, E = pi; end
    diff = Inf;
    while abs(diff) > Tol
        f  = E - e*sin(E) - M;
        fp = 1 - e*cos(E);
        diff = f/fp;
        E = E - diff;
    end
    theta = 2*atan2( sqrt(1+e)*sin(E/2), sqrt(1-e)*cos(E/2) );
end

function X = COE2RV_local(oe, mu)
% oe = [a e i O w th] (angles in radians)
    a=oe(1); e=oe(2); i=oe(3); O=oe(4); w=oe(5); th=oe(6);
    p = a*(1-e^2);
    rpf = [p*cos(th)/(1+e*cos(th)); p*sin(th)/(1+e*cos(th)); 0];
    vpf = [-sqrt(mu/p)*sin(th); sqrt(mu/p)*(e+cos(th)); 0];

    R3O = [cos(O) sin(O) 0; -sin(O) cos(O) 0; 0 0 1];
    R1i = [1 0 0; 0 cos(i) sin(i); 0 -sin(i) cos(i)];
    R3w = [cos(w) sin(w) 0; -sin(w) cos(w) 0; 0 0 1];
    Qx  = R3O' * R1i' * R3w';

    r = Qx*rpf; v = Qx*vpf;
    X = [r; v];
end

