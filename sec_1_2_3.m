% sec_1_2_3.m  -- Section 1.2.3
% Integrate the ECI two-body equations for two periods using ode45 with
% RelTol = AbsTol = 1e-12 and output every 10 s. Plot 3D trajectory + Earth.

clc; clear; close all;

% Earth constants
muE = 3.986004418e5;   % km^3/s^2
RE  = 6378.14;         % km

% Initial ECI state (from assessment)
X0 = [ 4604.49276873138;
       1150.81472538679;
       4694.55079634563;
       -5.10903235110107;
       -2.48824074138143;
        5.62098648967432 ];

% Compute semi-major axis and period for timing
r0 = X0(1:3); v0 = X0(4:6);
a  = 1 / ( 2/norm(r0) - (norm(v0)^2)/muE );
T  = 2*pi*sqrt(a^3/muE);    % seconds

% Integrate with fixed output step of 10 s
tspan = 0:10:2*T;
opts  = odeset('RelTol',1e-12,'AbsTol',1e-12);
[t, y] = ode45(@(t,X) TBP_ECI_122(t, X, muE), tspan, X0, opts);

% 3D trajectory
figure('Name','Section 1.2.3: 3D ECI Trajectory');
plot3(y(:,1), y(:,2), y(:,3), 'b', 'LineWidth', 1.1); hold on;
[xs,ys,zs] = sphere(64);
surf(xs*RE, ys*RE, zs*RE, 'EdgeColor','none', 'FaceAlpha',0.25, 'FaceColor',[0.2 0.5 1]);
axis equal; grid on;
xlabel('x [km]'); ylabel('y [km]'); zlabel('z [km]');
title('Two-Body Trajectory about Earth (2 periods)');
exportgraphics(gcf, 'sec_1_2_3_orbit_3D.png', 'Resolution', 300);

% Print quick diagnostics
format long g
fprintf('a = %.6f km,  T = %.6f hours,  N steps = %d\n', a, T/3600, numel(t));
format short
