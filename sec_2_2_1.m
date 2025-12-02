% sec_2_2_1.m
clc; clear; close all;

muE = 3.986004418e5;     % km^3/s^2
RE  = 6378.14;           % km
rM  = 384400;            % km
day = 86400;             % s

rp = RE + 220;           % km
ra_vals = (1.1:0.01:1.4)*rM;
Na = numel(ra_vals);

th_int = zeros(1,Na);
vr_int = zeros(1,Na);
vt_int = zeros(1,Na);
t_trans= zeros(1,Na);

for k = 1:Na
    ra = ra_vals(k);
    aT = 0.5*(rp + ra);
    eT = (ra - rp)/(ra + rp);
    pT = aT*(1 - eT^2);

    r  = rM;
    c  = (pT/r - 1)/eT;                 % cos(theta)
    c  = max(-1, min(1, c));
    th = acos(c);
    th_int(k) = th;

    vr_int(k) = sqrt(muE/pT)*eT*sin(th);
    vt_int(k) = sqrt(muE/pT)*(1 + eT*cos(th));

    E  = 2*atan( sqrt((1-eT)/(1+eT))*tan(th/2) );
    if E < 0, E = E + 2*pi; end
    M  = E - eT*sin(E);
    nT = sqrt(muE/aT^3);
    t_trans(k) = M/nT;
end

x = ra_vals/rM;

fig1 = figure('Color','b','Position',[120 120 860 420]);
plot(x, rad2deg(th_int), 'y','LineWidth',1.5); grid on; box on;
xlabel('r_a / r_M'); ylabel('\theta_{int} [deg]');
title('Intersection true anomaly at r = r_M');
exportgraphics(fig1,'sec_2_2_1_theta_intersection.png','Resolution',300);

fig2 = figure('Color','b','Position',[120 120 860 420]);
plot(x, vr_int,'r','LineWidth',1.5); hold on;
plot(x, vt_int,'y','LineWidth',1.5); grid on; box on;
xlabel('r_a / r_M'); ylabel('v_r, v_t [km/s]');
legend('v_r','v_t','Location','best');
title('Transfer velocities at intersection');
exportgraphics(fig2,'sec_2_2_1_vr_vt.png','Resolution',300);

fig3 = figure('Color','b','Position',[120 120 860 420]);
plot(x, t_trans/day, 'g','LineWidth',1.5); grid on; box on;
xlabel('r_a / r_M'); ylabel('t_{trans} [days]');
title('Perigee-to-intersection time of flight');
exportgraphics(fig3,'sec_2_2_1_tof_days.png','Resolution',300);

[~,k3] = min(abs(t_trans/day - 3));
fprintf('~3-day transfer near r_a/r_M = %.3f   (t = %.2f days)\n', x(k3), t_trans(k3)/day);
