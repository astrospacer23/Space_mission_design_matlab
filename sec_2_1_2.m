% sec_2_1_2.m  -- Section 2.1.2
% Build the RTN->ECI rotation matrix A such that e_RTN = A^T * e_ECI
% Here A has columns [Rhat That Nhat] expressed in ECI.

clc; clear; close all;

% Example test state (Earth mu only for context)
X = [7000; 1000; 200; 0; 7.5; 1.0];  % km, km/s

A = RTN2ECI_212(X(1:3), X(4:6));

disp('RTN basis vectors in ECI (columns): [Rhat That Nhat]');
disp(A);

% Orthonormality checks
fprintf('||Rhat||=%.6f ||That||=%.6f ||Nhat||=%.6f\n', norm(A(:,1)), norm(A(:,2)), norm(A(:,3)));
fprintf('R·T=%.3e, R·N=%.3e, T·N=%.3e\n', dot(A(:,1),A(:,2)), dot(A(:,1),A(:,3)), dot(A(:,2),A(:,3)));

%  Local function 
function A = RTN2ECI_212(r, v)
% Inputs:
%   r, v in ECI (km, km/s)
% Output:
%   A = [Rhat That Nhat] where:
%       Rhat = r/|r|
%       That = (v - (v·Rhat)Rhat)/|v - (v·Rhat)Rhat|
%       Nhat = Rhat x That

    Rhat = r / norm(r);
    v_t  = v - dot(v, Rhat)*Rhat;
    That = v_t / norm(v_t);
    Nhat = cross(Rhat, That);

    A = [Rhat, That, Nhat];
end
