% sec_1_1_5.m  -- Section 1.1.5
% Compute and plot the separation ||r_YR4 - r_Earth|| over 10 years
% Sun-centered two-body model, n = sqrt(mu/a^3), Tol = 1e-12.

clc; clear; close all;

% Constants
muS = 1.3271244e11;    % Sun GM [km^3/s^2]
day = 86400;           % s
year = 365.25*day;
Tol = 1e-12;

% ---- ObjData 1: Earth (angles in radians) ----
Obj1.a = 1.495988209443421E+08; 
Obj1.e = 1.669829008180246E-02;
Obj1.i = deg2rad(3.248050135173038E-03);
Obj1.O = deg2rad(1.744712892867145E+02);
Obj1.w = deg2rad(2.884490093009512E+02);
Obj1.M = deg2rad(2.621190445180298E+01);

% ---- ObjData 2: 2024 YR4 (angles in radians) ----
Obj2.a = 3.764419202360106E+08; 
Obj2.e = 6.616071771587672E-01;
Obj2.i = deg2rad(3.408286057191753E+00);
Obj2.O = deg2rad(2.713674649188756E+02);
Obj2.w = deg2rad(1.343644678984687E+02);
Obj2.M = deg2rad(1.693237490356061E+01);

% Time grid: 10 years
T10 = 10*year;
N   = 4000;                 % resolution
t   = linspace(0, T10, N);  % seconds from epoch

% Preallocate
sep = zeros(1,N);

% Loop and compute separation
for k = 1:N
    XE = Ephemeris_local(t(k), Obj1, muS, Tol);
    XA = Ephemeris_local(t(k), Obj2, muS, Tol);
    sep(k) = norm(XA(1:3) - XE(1:3));   % km
end

% Plot
figure('Name','Earth–2024 YR4 Separation Over 10 Years');
plot(t/day, sep/1e6, 'w', 'LineWidth', 1.2);
grid on;
xlabel('Time [days]');
ylabel('Separation [10^6 km]');
title('||r_{YR4} - r_{Earth}|| over 10 years');
exportgraphics(gcf, 'sec_1_1_5_separation_10y.png', 'Resolution', 300);

[sep_min, kmin] = min(sep);
tmin_days = t(kmin)/day;
hold on;
plot(tmin_days, sep_min/1e6, 'ro', 'MarkerFaceColor','r');
text(tmin_days, sep_min/1e6, sprintf('  Min: %.1f Mkm @ %.0f d', sep_min/1e6, tmin_days), ...
     'Color','w','FontWeight','bold');

% Print summary statistics
format long g
[sep_min, kmin] = min(sep);
[sep_max, kmax] = max(sep);
fprintf('Separation min: %.6e km at t = %.2f days\n', sep_min, t(kmin)/day);
fprintf('Separation max: %.6e km at t = %.2f days\n', sep_max, t(kmax)/day);

% Simple close-approach flags (example thresholds)
thresh1 = 5e7;   % 50 million km
thresh2 = 1e8;   % 100 million km
n50  = sum(sep < thresh1);
n100 = sum(sep < thresh2);
fprintf('Samples with separation < 50e6 km:  %d / %d\n', n50, N);
fprintf('Samples with separation < 100e6 km: %d / %d\n', n100, N);
format short

% ================== Local functions ==================
function X = Ephemeris_local(dt, Obj, mu, Tol)
% Inertial state X=[r;v] at time offset dt (s) from the given epoch COEs
    n  = sqrt(mu/Obj.a^3);
    M  = Obj.M + n*dt;
    th = Kepler_local(Obj.e, M, Tol);
    X  = COE2RV_local([Obj.a; Obj.e; Obj.i; Obj.O; Obj.w; th], mu);
end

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
