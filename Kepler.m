function theta = Kepler(e, M, Tol)
% Kepler(e, M, Tol) -> true anomaly theta [rad]
% Section 1.1.1: Solve Kepler's equation M = E - e*sin(E) using
% Newton–Raphson to the specified tolerance Tol (e.g., 1e-12),
% then return the true anomaly theta via the half-angle formula.

    % Wrap mean anomaly to [-pi, pi] for robust convergence
    M = atan2(sin(M), cos(M));

    % Initial guess (good across eccentricities)
    if e < 0.8
        E = M;
    else
        E = pi;
    end

    % Newton–Raphson iterations
    diff = Inf;
    while abs(diff) > Tol
        f  = E - e*sin(E) - M;      % Residual of Kepler's equation
        fp = 1 - e*cos(E);          % Derivative
        diff = f/fp;
        E = E - diff;
    end

    % Convert eccentric anomaly to true anomaly
    theta = 2*atan2( sqrt(1+e)*sin(E/2), sqrt(1-e)*cos(E/2) );
end
