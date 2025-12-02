% sec_2_2_2.m
clc; clear; close all;

% Constants
muE = 3.986004418e5;     % km^3/s^2
muM = 4.902800066e3;     % km^3/s^2
RE  = 6378.14;           % km
RM  = 1737.4;            % km
rM  = 384400;            % km
day = 86400;             % s

% Earth parking and transfer family
rp = RE + 220;                                % km
ra_vals = (1.1:0.01:1.4)*rM;
Na = numel(ra_vals);

th = zeros(1,Na); vr = zeros(1,Na); vt = zeros(1,Na); tof = zeros(1,Na);

for k = 1:Na
    ra = ra_vals(k);
    aT = 0.5*(rp + ra);
    eT = (ra - rp)/(ra + rp);
    pT = aT*(1 - eT^2);

    r  = rM;
    c  = (pT/r - 1)/eT; c = max(-1, min(1, c));  % clamp
    th(k) = acos(c);

    vr(k) = sqrt(muE/pT)*eT*sin(th(k));
    vt(k) = sqrt(muE/pT)*(1 + eT*cos(th(k)));

    E  = 2*atan( sqrt((1-eT)/(1+eT))*tan(th(k)/2) );
    if E < 0, E = E + 2*pi; end
    M  = E - eT*sin(E);
    nT = sqrt(muE/aT^3);
    tof(k) = M/nT;
end

% Moon-relative arrival and required flip
vM     = sqrt(muE/rM);                % Moon circular speed
vt_rel = vt - vM;                     % tangential relative to Moon
vinf   = sqrt(vr.^2 + vt_rel.^2);     % km/s
phi    = atan2(vr, vt_rel);           % angle of v_inf in RT frame
delta  = -2*phi;                      % rotate to flip geocentric v_r
defl   = abs(delta);                  % turning angle magnitude

% Perilune radius from hyperbolic deflection: δ = 2*asin(1/e), e = 1 + r_p v∞^2/μ
rpL = (muM./(vinf.^2)) .* (1./sin(defl/2) - 1);     % km
hpL = rpL - RM;                                      % altitude [km]
hpL(defl == 0) = NaN;                                % undefined if no turn

% Plot: perilune altitude vs transfer time
fig = figure('Color','b','Position',[160 160 880 440]);
plot(tof/day, hpL, 'y','LineWidth',1.5); grid on; box on;
xlabel('Transfer time [days]'); ylabel('Perilune altitude [km]');
title('Perilune altitude for free-return flip of v_r');
% annotate ~3-day point
[~,k3] = min(abs(tof/day - 3));
hold on; plot(tof(k3)/day, hpL(k3), 'ro','MarkerFaceColor','r','MarkerSize',6);
text(tof(k3)/day+0.03, hpL(k3), sprintf(' %.2f d, h_p=%.0f km', tof(k3)/day, hpL(k3)), 'FontWeight','bold');
exportgraphics(fig,'sec_2_2_2_perilune_vs_tof.png','Resolution',300);

% Console summary for the ~3-day case
fprintf('~3-day case: r_a/r_M = %.3f, t = %.2f d, v_inf = %.3f km/s, delta = %.2f deg, r_p = %.0f km, h_p = %.0f km\n', ...
        ra_vals(k3)/rM, tof(k3)/day, vinf(k3), rad2deg(defl(k3)), rpL(k3), hpL(k3));
