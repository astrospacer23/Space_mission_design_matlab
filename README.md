Space Mission Design – MATLAB Tools (Coursework Set)

This repository contains MATLAB scripts for Sun‑centred asteroid motion, ECI two‑body propagation, COE/RTN tools, and Earth–Moon transfer and free‑return analysis.

Repository scope
1.1 Section 1.1.x – Kepler solver and Sun‑centred asteroid/Earth motion
1.2 Section 1.2.x – Two‑body ECI propagation and conservation checks
1.3 Section 2.1.x – State↔COE conversion and RTN geometry
1.4 Section 2.2.x – Earth–Moon transfer families and free‑return studies

Section 1.1 – Sun‑centred asteroid and Earth dynamics
2.1 Kepler.m (Section 1.1.1): Kepler equation solver
a) Solves M = E − e·sin(E) using Newton–Raphson to tolerance Tol.
b) Wraps mean anomaly into the range [−π, π] for robust convergence.
c) Converts eccentric anomaly E to true anomaly using the half‑angle formula.

2.2 sec_1_1_2.m – True anomaly for 2024 YR4
a) Uses Sun GM and the COEs of asteroid 2024 YR4 at epoch t0.
b) Computes mean motion n = sqrt(mu / a^3) and mean anomaly at t0 and at t0 + 100 days.
c) Calls a local Kepler solver to obtain true anomaly at both epochs and prints the angles in degrees.

2.3 sec_1_1_3.m – State vectors of 2024 YR4
a) Recomputes true anomaly at t0 and t0 + 100 days with a local Kepler function.
b) Builds COE vectors at both epochs and converts them to inertial states [r; v] with a local COE2RV routine.
c) Prints position and velocity components at each epoch.

2.4 sec_1_1_4.m – Magnitudes |r| and |v| over one Earth year
a) Defines Sun‑centred COEs for Earth and 2024 YR4.
b) Computes Earth’s orbital period and samples one full period with N time points.
c) Uses a local Ephemeris (Kepler + COE2RV) to generate |r| and |v| for both bodies, then plots them versus percentage of Earth’s period and saves “sec_1_1_4_magnitudes.png”.

2.5 sec_1_1_5.m – Earth–2024 YR4 separation over 10 years
a) Propagates Earth and 2024 YR4 for 10 years with Sun‑centred two‑body dynamics.
b) Computes separation ||r_YR4 − r_Earth|| at each sample, plots separation versus time in days, and saves “sec_1_1_5_separation_10y.png”.
c) Reports the minimum and maximum separation, their times, and simple close‑approach counts below chosen thresholds.

Section 1.2 – Two‑body problem in ECI
3.1 sec_1_2_1.m and TBP_ECI_121.m – First‑order ECI system
a) Shows how r¨ = −mu r / r^3 is written as a first‑order system Xdot = [v; a].
b) Local function TBP_ECI_121 returns Xdot for a sample Earth‑centred state.

3.2 TBP_ECI_122.m – Reusable RHS for integration
a) Stand‑alone ECI two‑body right‑hand side used by later scripts.
b) Takes state [x, y, z, vx, vy, vz] and mu, returns velocity and gravitational acceleration.

3.3 sec_1_2_3.m – ECI trajectory over two periods
a) Uses the given initial ECI state to compute semi‑major axis and orbital period.
b) Integrates the two‑body dynamics for two periods with ode45 (10 s step, tight tolerances) using TBP_ECI_122.
c) Plots the 3D orbit with an Earth sphere and saves “sec_1_2_3_orbit_3D.png”.

3.4 sec_1_2_4.m – Energy and angular momentum conservation
a) Reintegrates the same orbit, computing specific kinetic, potential and total energy plus |h| over time.
b) Plots energies and |h|, saves “sec_1_2_4_energy_h.png”, and prints peak‑to‑peak variations.

Section 2.1 – COEs, RTN frame, and impulse effects
4.1 sec_2_1_1.m and RV2COE_211.m – State to COEs
a) RV2COE_211 converts inertial state [r; v] to [a, e, i, RAAN, omega, theta].
b) Handles near‑circular / near‑equatorial edge cases and wraps all angles into [−π, π].
c) Script evaluates COEs for the assessment state and prints them.

4.2 sec_2_1_2.m and RTN2ECI_212.m – RTN basis
a) RTN2ECI_212 builds the rotation matrix A = [Rhat That Nhat] from position and velocity.
b) Script prints basis vectors and simple orthonormality checks.

4.3 sec_2_1_3.m – Small RTN impulses and COE changes
a) Defines a reference Earth orbit in COEs and converts it to state X0.
b) Builds RTN frame at X0, applies a small dV along each of e_r, e_t, e_n, converts back to COEs.
c) Prints how each impulse direction perturbs a, e, i, RAAN, omega, theta.

4.4 sec_2_1_4.m – Delta‑i as a function of true anomaly
a) Sweeps true anomaly from 0 to 360 deg on the test orbit.
b) At each theta, applies a fixed normal impulse and computes inclination change.
c) Finds max/min Delta‑i, prints their locations, and saves “sec_2_1_4_delta_i_vs_theta.png”.

Section 2.2 – Earth–Moon transfers and free‑return
5.1 sec_2_2_1.m – Geometry at r = r_M
a) Defines a family of transfer ellipses with perigee at 220 km and apogee between 1.1 and 1.4 lunar distances.
b) For each case, finds the true anomaly at r = r_M and the corresponding radial and tangential velocities.
c) Computes time of flight from perigee to r_M and plots intersection angle, v_r, v_t and time versus r_a / r_M.

5.2 sec_2_2_2.m – Perilune altitude for free‑return flip
a) Computes Moon‑relative v_inf and the turning angle needed to flip geocentric radial velocity.
b) Maps required deflection to hyperbolic perilune radius using Moon mu, then to perilune altitude.
c) Plots perilune altitude versus transfer time and marks the ~3 day free‑return case.

5.3 sec_2_2_3.m – Perigee burn versus transfer time
a) Computes transfer perigee speed and compares it with circular speed in the 220 km parking orbit.
b) Calculates perigee Delta‑v for each transfer and plots Delta‑v versus time of flight, highlighting the ~3 day solution.

5.4 sec_2_2_4.m – Outbound free‑return ellipse
a) Selects the ~3 day transfer, constructs incoming v_inf at the Moon, and caps deflection using a minimum perilune altitude.
b) Rotates v_inf, adds lunar circular velocity, and derives the outbound return ellipse (a, e, Earth perigee altitude and speed).
c) Plots a proxy view of the outbound ellipse and saves “sec_2_2_4_free_return_ellipse.png”.

How to run
6.1 MATLAB R2021a or later, no extra toolboxes.
6.2 Run scripts by section:
– For Sun‑centred asteroid work: sec_1_1_2, sec_1_1_3, sec_1_1_4, sec_1_1_5.
– For ECI two‑body: sec_1_2_1, sec_1_2_3, sec_1_2_4.
– For COE / RTN analysis: sec_2_1_1 to sec_2_1_4.
– For Earth–Moon transfers: sec_2_2_1 to sec_2_2_4.
