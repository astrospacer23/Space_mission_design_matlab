% sec_1_2_4.m  -- Section 1.2.4
% Plot specific kinetic, potential, total energy, and |h| vs time
% for the two-body ECI trajectory integrated over two periods.

clc; clear; close all;

% Earth constants
muE = 3.986004418e5;   % km^3/s^2
RE  = 6378.14;         

% Initial ECI state (assessment)
X0 = [ 4604.49276873138;
       1150.81472538679;
       4694.55079634563;
       -5.10903235110107;
       -2.48824074138143;
        5.62098648967432 ];

% Period via vis-viva
r0 = X0(1:3); v0 = X0(4:6);
a  = 1 / ( 2/norm(r0) - (norm(v0)^2)/muE );
T  = 2*pi*sqrt(a^3/muE);

% Integrate with 10 s output, two periods, strict tolerances
tspan = 0:10:2*T;
opts  = odeset('RelTol',1e-12,'AbsTol',1e-12);
[t, y] = ode45(@(t,X) TBP_ECI_122(t, X, muE), tspan, X0, opts);

% Energies and angular momentum
r = y(:,1:3); v = y(:,4:6);
rn = vecnorm(r,2,2); vn = vecnorm(v,2,2);

K = 0.5*vn.^2;     % specific kinetic [km^2/s^2]
U = -muE./rn;      % specific potential [km^2/s^2]
E = K + U;         % total specific energy
hvec = cross(r, v, 2);
hn = vecnorm(hvec,2,2);

% Plots
figure('Name','Section 1.2.4: Energy and Angular Momentum');
yyaxis left;
plot(t/3600, K,'b','LineWidth',1.1); hold on;
plot(t/3600, U,'r','LineWidth',1.1);
plot(t/3600, E,'y','LineWidth',1.1);
ylabel('Specific Energy [km^2/s^2]'); grid on;

yyaxis right;
plot(t/3600, hn,'g','LineWidth',1.1);
ylabel('|h| [km^2/s]');
xlabel('Time [hours]');
legend('Kinetic','Potential','Total','|h|','Location','best');
title('Conservation Over Two Periods');
exportgraphics(gcf, 'sec_1_2_4_energy_h.png', 'Resolution', 300);

% Diagnostics to include in report
format long g
dE  = max(E)  - min(E);
dh  = max(hn) - min(hn);
fprintf('a = %.6f km, T = %.6f hours\n', a, T/3600);
fprintf('Peak-to-peak total energy variation = %.3e km^2/s^2\n', dE);
fprintf('Peak-to-peak |h| variation         = %.3e km^2/s\n',  dh);
format short
