% sec_1_1_4.m  -- Section 1.1.4
% Plot |r| and |v| vs percent of Earth's period for Earth and 2024 YR4.
% Sun-centered two-body, n = sqrt(mu/a^3), Tol = 1e-12.

clc; clear; close all;

% Sun GM (km^3/s^2)
muS = 1.3271244e11;
Tol = 1e-12;

% ---- ObjData 1: Earth (angles in radians) ----
Obj1.a = 1.495988209443421E+08;  % km
Obj1.e = 1.669829008180246E-02;
Obj1.i = deg2rad(3.248050135173038E-03);
Obj1.O = deg2rad(1.744712892867145E+02);
Obj1.w = deg2rad(2.884490093009512E+02);
Obj1.M = deg2rad(2.621190445180298E+01);

% ---- ObjData 2: 2024 YR4 (angles in radians) ----
Obj2.a = 3.764419202360106E+08;  % km
Obj2.e = 6.616071771587672E-01;
Obj2.i = deg2rad(3.408286057191753E+00);
Obj2.O = deg2rad(2.713674649188756E+02);
Obj2.w = deg2rad(1.343644678984687E+02);
Obj2.M = deg2rad(1.693237490356061E+01);

% Earth period about Sun
TE = 2*pi*sqrt(Obj1.a^3/muS);

% Sample over one Earth period
N  = 1000;
t  = linspace(0, TE, N);

Epos = zeros(3,N); Evel = zeros(3,N);
Apos = zeros(3,N); Avel = zeros(3,N);

for k = 1:N
    XE = Ephemeris_local(t(k), Obj1, muS, Tol);
    XA = Ephemeris_local(t(k), Obj2, muS, Tol);
    Epos(:,k) = XE(1:3); Evel(:,k) = XE(4:6);
    Apos(:,k) = XA(1:3); Avel(:,k) = XA(4:6);
end

% Magnitudes
rE = vecnorm(Epos); vE = vecnorm(Evel);
rA = vecnorm(Apos); vA = vecnorm(Avel);

% Plots vs percent of Earth's period
xper = 100*t/TE;

figure('Name','Magnitudes vs Earth Period');
subplot(2,1,1);
plot(xper, rE, 'b', 'LineWidth', 1.2); hold on;
plot(xper, rA, 'r', 'LineWidth', 1.2);
grid on; xlabel('% of Earth period'); ylabel('|r| [km]');
legend('Earth','2024 YR4','Location','best');
title('|r| vs % of Earth period');

subplot(2,1,2);
plot(xper, vE, 'b', 'LineWidth', 1.2); hold on;
plot(xper, vA, 'r', 'LineWidth', 1.2);
grid on; xlabel('% of Earth period'); ylabel('|v| [km/s]');
legend('Earth','2024 YR4','Location','best');
title('|v| vs % of Earth period');

% ---- Optional summaries and file export ----
format long g
fprintf('Earth:  |r| min = %.3e km, max = %.3e km | |v| min = %.6f km/s, max = %.6f km/s\n', ...
        min(rE), max(rE), min(vE), max(vE));
fprintf('2024 YR4: |r| min = %.3e km, max = %.3e km | |v| min = %.6f km/s, max = %.6f km/s\n', ...
        min(rA), max(rA), min(vA), max(vA));

TE_days = TE/86400;
fprintf('Earth orbital period used for normalization: TE = %.6f days\n', TE_days);

% Save figure (PNG)
exportgraphics(gcf, 'sec_1_1_4_magnitudes.png', 'Resolution', 300);
format short

% ================== Local functions ==================
function X = Ephemeris_local(dt, Obj, mu, Tol)
% Returns inertial state X=[r;v] at time offset dt (s) from Obj epoch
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
