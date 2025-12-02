% sec_2_2_3.m
clc; clear; close all;

muE = 3.986004418e5;   % km^3/s^2
RE  = 6378.14;         % km
rM  = 384400;          % km
day = 86400;           % s

rp = RE + 220;                         % parking perigee
ra_vals = (1.1:0.01:1.4)*rM;           % transfer apogees
Na = numel(ra_vals);

dv_perigee = zeros(1,Na);
tof_days   = zeros(1,Na);

vcirc_p = sqrt(muE/rp);

for k = 1:Na
    ra = ra_vals(k);
    aT = 0.5*(rp + ra);
    eT = (ra - rp)/(ra + rp);
    pT = aT*(1 - eT^2);

    vper_T = sqrt(muE/pT)*(1 + eT);   % transfer speed at perigee
    dv_perigee(k) = abs(vper_T - vcirc_p);

    % time from perigee to r = rM
    r  = rM;
    c  = (pT/r - 1)/eT; c = max(-1, min(1, c));
    th = acos(c);
    E  = 2*atan( sqrt((1-eT)/(1+eT))*tan(th/2) ); if E < 0, E = E + 2*pi; end
    M  = E - eT*sin(E); nT = sqrt(muE/aT^3);
    tof_days(k) = (M/nT)/day;
end

fig = figure('Color','b','Position',[160 160 880 440]);
plot(tof_days, dv_perigee, 'y','LineWidth',1.6); grid on; box on;
xlabel('Transfer time [days]'); ylabel('\Delta v_{perigee} [km/s]');
title('Perigee burn vs transfer time');

[~,k3] = min(abs(tof_days - 3));
hold on; plot(tof_days(k3), dv_perigee(k3), 'ro','MarkerFaceColor','r','MarkerSize',6);
text(tof_days(k3)+0.03, dv_perigee(k3), ...
     sprintf(' %.2f d, \\Delta v=%.3f km/s', tof_days(k3), dv_perigee(k3)), 'FontWeight','bold');

exportgraphics(fig,'sec_2_2_3_dv_vs_tof.png','Resolution',300);

fprintf('~3-day case: t = %.2f d, perigee \\Delta v = %.3f km/s\n', tof_days(k3), dv_perigee(k3));
