% sec_2_1_3.m

clc; clear; close all;

mu = 3.986004418e5;   % km^3/s^2
a  = 7000; e = 0.02; i = deg2rad(28.5); O = deg2rad(40); w = deg2rad(60); th = 0;

X0   = COE2RV([a; e; i; O; w; th], mu);
coe0 = RV2COE(X0, mu);
A    = RTN2ECI(X0(1:3), X0(4:6));

dVmag = 0.01;  dirs = eye(3);  labels = {'e_r','e_t','e_n'};

for j = 1:3
    dV_ECI = A * (dVmag*dirs(:,j));
    Xp     = [X0(1:3); X0(4:6)+dV_ECI];
    coe_p  = RV2COE(Xp, mu);     dcoe = coe_p - coe0;

    fprintf('\n[%s]  a: %.3f -> %.3f  (Δ %.6f km)\n', labels{j}, coe0(1), coe_p(1), dcoe(1));
    fprintf('      e: %.6f -> %.6f  (Δ %.6e)\n',        coe0(2), coe_p(2), dcoe(2));
    fprintf('      i: %.3f -> %.3f  (Δ %.6e deg)\n',    rad2deg(coe0(3)), rad2deg(coe_p(3)), rad2deg(dcoe(3)));
    fprintf('    RAAN: %.3f -> %.3f  (Δ %.6e deg)\n',   rad2deg(coe0(4)), rad2deg(coe_p(4)), rad2deg(dcoe(4)));
    fprintf('       w: %.3f -> %.3f  (Δ %.6e deg)\n',   rad2deg(coe0(5)), rad2deg(coe_p(5)), rad2deg(dcoe(5)));
    fprintf('      th: %.3f -> %.3f  (Δ %.6e deg)\n',   rad2deg(coe0(6)), rad2deg(coe_p(6)), rad2deg(dcoe(6)));
end

% ---------- local utilities ----------
function X = COE2RV(oe, mu)
    a=oe(1); e=oe(2); i=oe(3); O=oe(4); w=oe(5); th=oe(6);
    p = a*(1-e^2);
    rpf = [p*cos(th)/(1+e*cos(th)); p*sin(th)/(1+e*cos(th)); 0];
    vpf = [-sqrt(mu/p)*sin(th); sqrt(mu/p)*(e+cos(th)); 0];
    R3O=[cos(O) sin(O) 0; -sin(O) cos(O) 0; 0 0 1];
    R1i=[1 0 0; 0 cos(i) sin(i); 0 -sin(i) cos(i)];
    R3w=[cos(w) sin(w) 0; -sin(w) cos(w) 0; 0 0 1];
    Q = R3O' * R1i' * R3w';
    X = [Q*rpf; Q*vpf];
end

function coe = RV2COE(X, mu)
    r=X(1:3); v=X(4:6); rn=norm(r); vn=norm(v);
    h=cross(r,v); hn=norm(h); k=[0;0;1]; n=cross(k,h); nn=norm(n);
    evec=((vn^2 - mu/rn).*r - dot(r,v).*v)/mu; ecc=norm(evec);
    i=acos(h(3)/hn);
    O = (nn<1e-12)*0 + (nn>=1e-12)*atan2(n(2),n(1));
    if ecc<1e-12
        w=0; th=atan2(dot(cross(n,r),h)/hn, dot(n,r)/nn); if ~isfinite(th), th=atan2(r(2),r(1)); end
    else
        if nn<1e-12, w=atan2(evec(2),evec(1)); else, w=atan2(dot(cross(n,evec),h)/hn, dot(n,evec)/nn); end
        th=atan2(dot(cross(evec,r),h)/hn, dot(evec,r));
    end
    a = 1 / (2/rn - vn^2/mu);
    O=atan2(sin(O),cos(O)); w=atan2(sin(w),cos(w)); th=atan2(sin(th),cos(th));
    coe=[a; ecc; i; O; w; th];
end

function A = RTN2ECI(r, v)
    Rhat = r/norm(r);
    That = v - dot(v,Rhat)*Rhat; That = That/norm(That);
    Nhat = cross(Rhat, That);
    A = [Rhat, That, Nhat];
end
