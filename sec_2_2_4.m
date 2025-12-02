% sec_2_2_4.m
clc; clear; close all;

% Constants
muE = 3.986004418e5;   % km^3/s^2
RE  = 6378.14;         % km
RM  = 1737.4;          % km
rM  = 384400;          % km
day = 86400;           % s
muM = 4.902800066e3;   % km^3/s^2

% Parking orbit and transfer family
rp = RE + 220;                         % km
ra_vals = (1.1:0.01:1.4)*rM;

tof_days_all = tof_days_precompute(muE, rp, ra_vals, rM, day);
[~,k3] = min(abs(3.00 - tof_days_all));
ra = ra_vals(k3);

% Transfer orbit and state at r = rM
aT = 0.5*(rp + ra);
eT = (ra - rp)/(ra + rp);
pT = aT*(1 - eT^2);

c  = (pT/rM - 1)/eT; c = max(-1, min(1, c));
th = acos(c);

vr_in = sqrt(muE/pT)*eT*sin(th);
vt_in = sqrt(muE/pT)*(1 + eT*cos(th));
vM    = sqrt(muE/rM);

vinf_in_RT = [vr_in; vt_in - vM];
vinf_in    = norm(vinf_in_RT);

phi        = atan2(vinf_in_RT(1), vinf_in_RT(2));    % angle of v∞ in RT
delta_req  = pi - 2*phi;                             % reflect across T-axis

h_min = 50;                                          % km (tunable)
rpmin = RM + h_min;
delta_max = 2*asin( 1 / (1 + rpmin*(vinf_in^2)/muM) );

delta = max(min(delta_req, delta_max), -delta_max);

R2 = [cos(delta) -sin(delta); sin(delta) cos(delta)];
vinf_out_RT = R2 * vinf_in_RT;
vout_RT     = vinf_out_RT + [0; vM];

vr_out = vout_RT(1);  vt_out = vout_RT(2);

% --- Outbound geocentric return ellipse at r = rM ---
v_out   = hypot(vr_out, vt_out);
energy  = 0.5*v_out^2 - muE/rM;
if energy >= 0
    error('Post-encounter still non-elliptic. Increase δ_max (lower h_min) or tweak r_a near the 3-day case.');
end

aR = -muE/(2*energy);
hR = rM*vt_out;
eR = sqrt(1 - hR^2/(aR*muE));
pR = hR^2/muE;

r_peri  = pR/(1 + eR);
h_earth = r_peri - RE;
v_peri  = sqrt(muE*(2/r_peri - 1/aR));

fprintf('Return ellipse: a=%.0f km, e=%.6f, Earth h_p=%.0f km, v_p=%.3f km/s\n', aR, eR, h_earth, v_peri);
fprintf('Chosen inputs: r_a/r_M=%.3f, ToF=%.2f d, |v_inf,in|=%.3f km/s, δ_req=%.2f deg, δ_cap=%.2f deg, δ_used=%.2f deg\n', ...
        ra/rM, tof_days_all(k3), vinf_in, rad2deg(delta_req), rad2deg(delta_max), rad2deg(delta));

% Plot proxy return ellipse
th_grid = linspace(-pi, pi, 1000);
r_ell   = pR ./ (1 + eR*cos(th_grid));
r_ell(r_ell<RE) = NaN;

figure('Color','b','Position',[180 180 860 440]);
plot(r_ell.*cos(th_grid), r_ell.*sin(th_grid), 'k','LineWidth',1.2); hold on; grid on; box on; axis equal;
plot(rM, 0, 'bo','MarkerFaceColor','y');
viscircles([0 0], RE, 'Color',[0.3 0.6 1],'LineWidth',0.8);
xlabel('Proxy x [km]'); ylabel('Proxy y [km]');
title('Outbound free-return ellipse (proxy RT-frame view)');
exportgraphics(gcf,'sec_2_2_4_free_return_ellipse.png','Resolution',300);

function tof_days = tof_days_precompute(muE, rp, ra_vals, rM, day)
    Na = numel(ra_vals); tof_days = zeros(1,Na);
    for k = 1:Na
        ra = ra_vals(k);
        aT = 0.5*(rp + ra);
        eT = (ra - rp)/(ra + rp);
        pT = aT*(1 - eT^2);
        c  = (pT/rM - 1)/eT; c = max(-1, min(1, c));
        th = acos(c);
        E  = 2*atan( sqrt((1-eT)/(1+eT))*tan(th/2) ); if E < 0, E = E + 2*pi; end
        M  = E - eT*sin(E); nT = sqrt(muE/aT^3);
        tof_days(k) = (M/nT)/day;
    end
end
