% sec_2_1_4.m
clc; clear; close all;

% Constants and initial orbit
mu = 3.986004418e5;               % Earth GM [km^3/s^2]
a  = 7000; e = 0.02;              % Semi-major axis, eccentricity
i  = deg2rad(28.5);               % Inclination
O  = deg2rad(40);                 % RAAN
w  = deg2rad(60);                 % Argument of periapsis

% Sweep true anomaly
N = 361; 
thetas = linspace(0, 2*pi, N);
dV = 0.01;                         % Normal impulse magnitude [km/s]

% Compute inclination change at each theta
d_i_en = zeros(1,N);
for k = 1:N
    th  = thetas(k);
    
    % State vector at theta
    X   = COE2RV([a; e; i; O; w; th], mu);
    
    % RTN frame rotation matrix
    A   = RTN2ECI(X(1:3), X(4:6));
    
    % Baseline COE
    base= RV2COE(X, mu);
    
    % Apply normal impulse
    Xp  = [X(1:3); X(4:6) + A*[0;0;dV]];
    
    % Post-maneuver COE
    coe = RV2COE(Xp, mu);
    
    % Inclination change [deg]
    d_i_en(k) = rad2deg(coe(3) - base(3));
end

theta_deg = rad2deg(thetas);

% Find extrema
[di_max, kmax] = max(d_i_en); 
[di_min, kmin] = min(d_i_en);

% Console output
fprintf('Inclination change vs true anomaly for normal impulse (dV = %.2f km/s)\n', dV);
fprintf('Orbit: a = %.0f km, e = %.3f, i = %.1f deg, RAAN = %.0f deg, w = %.0f deg\n\n', ...
        a, e, rad2deg(i), rad2deg(O), rad2deg(w));
fprintf('Max Δi = %+.4f deg at θ = %.0f deg\n', di_max, theta_deg(kmax));
fprintf('Min Δi = %+.4f deg at θ = %.0f deg\n', di_min, theta_deg(kmin));
fprintf('Peak-to-peak range: %.4f deg\n\n', di_max - di_min);

% Plot
figure('Name','Δi vs θ (normal impulse)','Color','w','Position',[200 200 900 520]);
plot(theta_deg, d_i_en, 'Color',[1 0.8 0],'LineWidth',1.8); 
grid on; box on; set(gca,'Color','k');
xlabel('\theta [deg]','FontSize',12); 
ylabel('\Delta i [deg]','FontSize',12);
title('\Delta i(\theta) for normal impulse (\Delta V = 0.01 km/s)','FontSize',14,'Color','w');
yline(0,'--','Color',[0.6 0.6 0.6],'LineWidth',1);
hold on;

% Annotate extrema
plot(theta_deg(kmax), di_max, 'ro','MarkerFaceColor','r','MarkerSize',7);
plot(theta_deg(kmin), di_min, 'co','MarkerFaceColor','c','MarkerSize',7);
text(theta_deg(kmax)+5, di_max+0.002, ...
     sprintf('max: %.4f deg @ %.0f°', di_max, theta_deg(kmax)), ...
     'FontWeight','bold','Color','w','FontSize',10);
text(theta_deg(kmin)+5, di_min-0.005, ...
     sprintf('min: %.4f deg @ %.0f°', di_min, theta_deg(kmin)), ...
     'FontWeight','bold','Color','w','FontSize',10);

% Export figure
exportgraphics(gcf,'sec_2_1_4_delta_i_vs_theta.png','Resolution',300);
fprintf('Figure saved: sec_2_1_4_delta_i_vs_theta.png\n');

% -------- Local utility functions --------
function X = COE2RV(oe, mu)
    a=oe(1); e=oe(2); i=oe(3); O=oe(4); w=oe(5); th=oe(6);
    p=a*(1-e^2);
    rpf=[p*cos(th)/(1+e*cos(th)); p*sin(th)/(1+e*cos(th)); 0];
    vpf=[-sqrt(mu/p)*sin(th); sqrt(mu/p)*(e+cos(th)); 0];
    R3O=[cos(O) sin(O) 0; -sin(O) cos(O) 0; 0 0 1];
    R1i=[1 0 0; 0 cos(i) sin(i); 0 -sin(i) cos(i)];
    R3w=[cos(w) sin(w) 0; -sin(w) cos(w) 0; 0 0 1];
    Q=R3O'*R1i'*R3w';
    X=[Q*rpf; Q*vpf];
end

function coe = RV2COE(X, mu)
    r=X(1:3); v=X(4:6); rn=norm(r); vn=norm(v);
    h=cross(r,v); hn=norm(h); k=[0;0;1]; n=cross(k,h); nn=norm(n);
    evec=((vn^2 - mu/rn).*r - dot(r,v).*v)/mu; ecc=norm(evec);
    i=acos(h(3)/hn);
    O=(nn<1e-12)*0 + (nn>=1e-12)*atan2(n(2),n(1));
    if ecc<1e-12
        w=0; th=atan2(dot(cross(n,r),h)/hn, dot(n,r)/nn); 
        if ~isfinite(th), th=atan2(r(2),r(1)); end
    else
        if nn<1e-12, w=atan2(evec(2),evec(1)); 
        else, w=atan2(dot(cross(n,evec),h)/hn, dot(n,evec)/nn); end
        th=atan2(dot(cross(evec,r),h)/hn, dot(evec,r));
    end
    a=1/(2/rn - vn^2/mu);
    O=atan2(sin(O),cos(O)); w=atan2(sin(w),cos(w)); th=atan2(sin(th),cos(th));
    coe=[a; ecc; i; O; w; th];
end

function A = RTN2ECI(r, v)
    Rhat=r/norm(r);
    That=v - dot(v,Rhat)*Rhat; That=That/norm(That);
    Nhat=cross(Rhat,That);
    A=[Rhat,That,Nhat];
end
