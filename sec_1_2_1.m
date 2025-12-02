% sec_1_2_1.m  -- Section 1.2.1
% Rewrite r¨ = -mu r/r^3 as a first-order system and define the RHS.
% This script includes a local function TBP_ECI_121 that returns dX/dt.

clc; clear; close all;

% Example Earth mu (km^3/s^2) and a sample state X = [r; v]
mu = 3.986004418e5;

% Sample state (arbitrary test): r ~ 7000 km circular, v ~ 7.546 km/s
X = [7000; 0; 0; 0; 7.546; 1];   % replace with any state you want to test

dXdt = TBP_ECI_121(0, X, mu);
disp('dX/dt = [vx vy vz ax ay az]^T');
disp(dXdt);

% ------------- Local RHS function for Two-Body Problem -------------
function dXdt = TBP_ECI_121(~, X, mu)
% Inputs:
%   X  = [x; y; z; vx; vy; vz]  (km, km/s)
%   mu = gravitational parameter (km^3/s^2)
% Output:
%   dXdt = [vx; vy; vz; ax; ay; az]
    r = X(1:3);
    v = X(4:6); %#ok<NASGU>  % not used in acceleration directly
    rn = norm(r);
    aTB = -mu * r / rn^3;
    dXdt = [X(4:6); aTB];
end
