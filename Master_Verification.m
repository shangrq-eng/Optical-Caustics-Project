%% Master_Verification.m
% =========================================================================
%  Verification Suite for the Paper:
%  "Optical Caustics as Lagrangian Singularities: Classification and 
%   Geometric Structure" by R. Shang and D. Ma
%
%  This script systematically validates the theoretical results derived in 
%  the paper using numerical ray tracing and symplectic optics principles.
%  Each test case corresponds to a specific optical system discussed in 
%  Sections 7–10.
%
%  Dependencies:
%    - OpticalEngine class (must be in MATLAB path) providing methods:
%        TraceSystem(Q_in, P_in, System)
%        SagAndGrad(x, y, Surface)
%      The Surface structure must contain fields: .R (radius), .K (conic),
%      .dist (distance to next surface), .type ('Mirror' or 'Lens'), and
%      optionally .PolyCoef for freeform surfaces.
%
%  Author: Rongqi Shang, Donglin Ma (adapted for publication)
%  Date:   March 2025
% =========================================================================

clear; clc; close all;

fprintf('============================================================\n');
fprintf('   Automated Verification of Symplectic Aberration Theory  \n');
fprintf('============================================================\n\n');

% Optimization options for fminsearch (high precision)
opt_options = optimset('TolX', 1e-12, 'TolFun', 1e-12, 'Display', 'off');

%% ------------------------------------------------------------------------
%  Case 1: Classical Cassegrain Telescope (Aplanatic)
%  ------------------------------------------------------------------------
%  Theory: For a classical Cassegrain with parabolic primary (K1 = -1),
%          the secondary conic constant to eliminate spherical aberration
%          is given by K2 = -((m+1)/(m-1))^2, where m is the magnification.
%  Reference: Eq. (51) in Section 10.2 of the paper.
% -------------------------------------------------------------------------
fprintf('[Case 1] Cassegrain System (Spherical Aberration Correction)\n');

R1 = -800;          % Primary mirror radius (mm)
R2 = -250;          % Secondary mirror radius (mm)
d_sep = 300;        % Separation between mirrors (mm)
BFL = 500;          % Back focal length (mm)
m = 5;              % Magnification (BFL / (d_sep - f1') ) – derived from geometry

% Theoretical secondary conic constant
K1_fixed = -1;      % Parabolic primary
K2_theory = -((m+1)/(m-1))^2;
fprintf('  > Theoretical K2: %.6f\n', K2_theory);

% Run simulation to verify
S1.R = R1; S1.K = K1_fixed; S1.dist = 0;          S1.type = 'Mirror';
S2.R = R2; S2.K = K2_theory; S2.dist = -d_sep;    S2.type = 'Mirror';

% On-axis ray tracing to measure RMS spot radius
rms = run_simulation([S1, S2], 0, 100, 'Axial');

if rms < 1e-6
    fprintf('  > ✅ Verification passed: RMS = %.4e mm (diffraction limited)\n\n', rms);
else
    fprintf('  > ❌ Verification failed: RMS = %.4e mm\n\n', rms);
end

%% ------------------------------------------------------------------------
%  Case 2: Gregorian Telescope (Aplanatic)
%  ------------------------------------------------------------------------
%  Theory: Gregorian system with parabolic primary (K1 = -1) and ellipsoidal
%          secondary that images the primary focus to the final focus.
%          Conic constant for the secondary: K2 = -((m-1)/(m+1))^2.
% -------------------------------------------------------------------------
fprintf('[Case 2] Gregorian System (Spherical Aberration Correction)\n');

R1 = -800;          % Primary mirror radius (mm)
d_sep = 600;        % Mirror separation (mm)
% With R1 = -800, f1 = -400; object distance to secondary = 200 mm;
% image distance = 600 mm => magnification m = 3.
R2 = 300;           % Secondary radius (concave, from geometry)
m_g = 3;

K1_fixed = -1;
K2_theory = -((m_g - 1)/(m_g + 1))^2;   % Ellipsoid (K2 = -0.25)
fprintf('  > Geometrical parameters: R2 = %.1f (concave), m = %.1f\n', R2, m_g);
fprintf('  > Theoretical K2: %.6f (ellipsoid)\n', K2_theory);

S1.R = R1; S1.K = K1_fixed; S1.dist = 0;          S1.type = 'Mirror';
S2.R = R2; S2.K = K2_theory; S2.dist = -d_sep;    S2.type = 'Mirror';

rms_g = run_simulation([S1, S2], 0, 100, 'Axial');
if rms_g < 1e-6
    fprintf('  > ✅ Verification passed: RMS = %.4e mm\n\n', rms_g);
else
    fprintf('  > ❌ Verification failed: RMS = %.4e mm\n\n', rms_g);
end

%% ------------------------------------------------------------------------
%  Case 3: Ritchey–Chrétien (RC) Telescope (Aplanatic)
%  ------------------------------------------------------------------------
%  Theory: RC system corrects both spherical aberration and coma.
%          Third‑order conic constants are given by Seidel formulas.
%          Numerical optimisation refines them to achieve exact correction.
%  Reference: Section 10.3 (Topological Optical Correction) and Eq. (52).
% -------------------------------------------------------------------------
fprintf('[Case 3] Ritchey–Chrétien System (Spherical + Coma Correction)\n');

R1 = -800; R2 = -250; d_sep = 300; BFL = 500;
beta = BFL / d_sep;
m = 5;

% Third‑order Seidel estimates
K1_seidel = -1 - (2 * beta) / m^3;
K2_seidel = -1 - (2 / (m-1)^3) * (m*(2*m-1) + beta);
fprintf('  > Third‑order estimates: K1 = %.4f, K2 = %.4f\n', K1_seidel, K2_seidel);

% Numerical optimisation: minimise cost = spherical + 100 * |coma|
cost_func = @(k) get_rc_metric(k(1), k(2), R1, R2, d_sep);
k_opt = fminsearch(cost_func, [K1_seidel, K2_seidel], opt_options);

fprintf('  > Optimised exact values: K1 = %.6f, K2 = %.6f\n', k_opt(1), k_opt(2));

% Final verification
S1.R = R1; S1.K = k_opt(1); S1.dist = 0;        S1.type = 'Mirror';
S2.R = R2; S2.K = k_opt(2); S2.dist = -d_sep;   S2.type = 'Mirror';

% On‑axis RMS (spherical aberration)
rms_sph = run_simulation([S1, S2], 0, 100, 'Axial');

% Pure coma measurement (field angle 0.1°, excluding field curvature)
coma_magnitude = measure_pure_coma([S1, S2], 0.1, 100);

fprintf('  > Spherical verification: RMS = %.4e mm\n', rms_sph);
fprintf('  > Coma verification:      CT  = %.4e mm (field‑curvature excluded)\n', coma_magnitude);

if rms_sph < 1e-6 && abs(coma_magnitude) < 1e-6
    fprintf('  > ✅ Verification passed: perfect RC solution (zero spherical & coma)\n\n');
else
    fprintf('  > ❌ Verification failed\n\n');
end

%% ------------------------------------------------------------------------
%  Case 4: Off‑axis Freeform System (Coma Compensation)
%  ------------------------------------------------------------------------
%  Theory: A freeform surface (Zernike term Z31) on the secondary mirror
%          can compensate coma introduced by a misalignment or a primary
%          surface error. The required coefficient is derived from the
%          condition that the net coma vanishes.
%  Reference: Section 10.5 (Diffractive Optical Correction) and Eq. (57).
% -------------------------------------------------------------------------
fprintf('[Case 4] Off‑axis Freeform System (Coma Compensation)\n');

R1_f = -800; R2_f = -250; d_f = 300;
q_d = 80;                       % Off‑axis distance (mm)
a31_1 = 1e-7;                   % Primary mirror Z31 coefficient (perturbation)

% Theoretical estimate: a31_2 ≈ -(R2/R1)^3 * a31_1
term1 = -(R2_f / R1_f)^3 * a31_1;
a31_2_guess = term1;

% Numerical optimisation to minimise residual coma
cost_func_free = @(a2) get_freeform_metric(a31_1, a2, R1_f, R2_f, d_f, q_d);
a31_2_opt = fminsearch(cost_func_free, a31_2_guess, opt_options);

fprintf('  > Primary coefficient:          %.3e\n', a31_1);
fprintf('  > Optimised secondary coefficient: %.3e\n', a31_2_opt);

% Build surface structures (with freeform coefficients)
S1f.R = R1_f; S1f.K = -1; S1f.dist = 0;       S1f.type = 'Mirror';
S1f.PolyCoef = [0, 3, a31_1];                  % Zernike (3,1) term
S2f.R = R2_f; S2f.K = -1; S2f.dist = -d_f;     S2f.type = 'Mirror';
S2f.PolyCoef = [0, 3, a31_2_opt];

% Measure coma for a local beam centred at the off‑axis height q_d
coma_val = measure_freeform_coma([S1f, S2f], q_d);
fprintf('  > Residual coma: %.4e mm\n', coma_val);

if abs(coma_val) < 1e-7
    fprintf('  > ✅ Verification passed: freeform compensation successful\n\n');
else
    fprintf('  > ❌ Verification failed\n\n');
end

%% ========================================================================
%  Auxiliary Functions
%  ========================================================================

function val = measure_pure_coma(System, angle_deg, EPD)
% measure_pure_coma  Computes tangential coma for a given optical system.
%   val = measure_pure_coma(System, angle_deg, EPD) traces three rays:
%   upper marginal, lower marginal, and chief ray. The intersection point
%   of the upper and lower rays is found, and the difference between the
%   chief ray height and that intersection gives the tangential coma.
%
%   Inputs:
%       System     - cell array of surface structures
%       angle_deg  - field angle in degrees
%       EPD        - entrance pupil diameter (mm)
%   Output:
%       val        - tangential coma magnitude (mm)

    u = angle_deg * pi / 180;          % field angle in radians
    % Ray heights at entrance pupil: upper (+EPD/2), lower (-EPD/2), chief (0)
    y_in = [EPD/2, -EPD/2, 0];
    Q_in = [zeros(1,3); y_in];          % positions (x,y)
    P_in = repmat([0; sin(u)], 1, 3);   % direction cosines (px, py)

    [Q_out, P_out] = OpticalEngine.TraceSystem(Q_in, P_in, System);
    [z_sag, ~] = OpticalEngine.SagAndGrad(Q_out(1,:), Q_out(2,:), System(end));
    pz = sqrt(1 - sum(P_out.^2, 1));    % z‑direction cosine
    slopes = P_out(2,:) ./ pz;           % dy/dz

    % Intersection z of upper and lower rays
    % y1 + s1*(z - z1) = y2 + s2*(z - z2)  =>  z = (y2 - y1 + s1*z1 - s2*z2)/(s1 - s2)
    num = Q_out(2,2) - Q_out(2,1) - (slopes(2)*z_sag(2) - slopes(1)*z_sag(1));
    den = slopes(1) - slopes(2);
    z_cross = num / den;

    % Ray heights at intersection plane
    y_cross_plane = Q_out(2,:) + slopes .* (z_cross - z_sag);

    % Tangential coma = (y_up + y_low)/2 - y_chief.
    % At the intersection, y_up == y_low, so coma = y_cross - y_chief.
    val = y_cross_plane(1) - y_cross_plane(3);
end

% -------------------------------------------------------------------------
function val = measure_freeform_coma(System, q_d)
% measure_freeform_coma  Measures coma for an off‑axis freeform system.
%   Similar to measure_pure_coma but uses a local beam centred at y = q_d.
%
%   Inputs:
%       System  - cell array of surface structures
%       q_d     - off‑axis height (mm)
%   Output:
%       val     - residual coma (mm)

    y_rays = q_d + [5, -5, 0];          % local beam: two marginal, one chief
    Q_in = [zeros(1,3); y_rays];
    P_in = zeros(2,3);                   % parallel light (collimated)

    [Q_out, P_out] = OpticalEngine.TraceSystem(Q_in, P_in, System);
    [z_sag, ~] = OpticalEngine.SagAndGrad(Q_out(1,:), Q_out(2,:), System(end));
    pz = sqrt(1 - sum(P_out.^2, 1));
    slopes = P_out(2,:) ./ pz;

    num = Q_out(2,2) - Q_out(2,1) - (slopes(2)*z_sag(2) - slopes(1)*z_sag(1));
    den = slopes(1) - slopes(2);
    z_cross = num / den;

    y_plane = Q_out(2,:) + slopes .* (z_cross - z_sag);
    val = y_plane(1) - y_plane(3);
end

% -------------------------------------------------------------------------
function cost = get_rc_metric(k1, k2, R1, R2, d)
% get_rc_metric  Cost function for Ritchey–Chrétien optimisation.
%   cost = spherical RMS + 100 * |coma|.
    S1.R = R1; S1.K = k1; S1.dist = 0;          S1.type = 'Mirror';
    S2.R = R2; S2.K = k2; S2.dist = -d;          S2.type = 'Mirror';
    rms_sph = run_simulation([S1, S2], 0, 100, 'Axial');
    coma = measure_pure_coma([S1, S2], 0.1, 100);
    cost = rms_sph + 100 * abs(coma);
end

% -------------------------------------------------------------------------
function cost = get_freeform_metric(a1, a2, R1, R2, d, q_d)
% get_freeform_metric  Cost function for freeform coma compensation.
%   cost = absolute residual coma.
    S1.R = R1; S1.K = -1; S1.dist = 0;          S1.type = 'Mirror';
    S1.PolyCoef = [0, 3, a1];
    S2.R = R2; S2.K = -1; S2.dist = -d;          S2.type = 'Mirror';
    S2.PolyCoef = [0, 3, a2];
    cost = abs(measure_freeform_coma([S1, S2], q_d));
end

% -------------------------------------------------------------------------
function rms = run_simulation(System, angle_deg, EPD, type)
% run_simulation  Evaluates RMS spot radius for a given system.
%   rms = run_simulation(System, angle_deg, EPD, type) traces a set of
%   rays and computes the RMS of their transverse coordinates at the best
%   focal plane (least‑squares fit).
%
%   Inputs:
%       System     - cell array of surfaces
%       angle_deg  - field angle (degrees); used only if type == 'OffAxis'
%       EPD        - entrance pupil diameter (mm)
%       type       - 'Axial' (on‑axis) or 'OffAxis'
%   Output:
%       rms        - RMS spot radius in mm

    N = 50;                                 % number of rays
    if strcmp(type, 'Axial')
        y = linspace(0, EPD/2, N);          % sample heights (symmetric)
        Q_in = [zeros(1,N); y];
        P_in = zeros(2,N);
    else
        % Off‑axis: full aperture, chief ray inclined
        y = linspace(-EPD/2, EPD/2, N);
        Q_in = [zeros(1,N); y];
        u = angle_deg * pi / 180;
        P_in = repmat([0; sin(u)], 1, N);
    end

    [Q_out, P_out] = OpticalEngine.TraceSystem(Q_in, P_in, System);
    pz = sqrt(1 - sum(P_out.^2, 1));
    slopes = P_out(2,:) ./ pz;               % dy/dz
    [z_sag, ~] = OpticalEngine.SagAndGrad(Q_out(1,:), Q_out(2,:), System(end));

    % Least‑squares focal plane (best axial focus)
    A = slopes';
    b = -(Q_out(2,:) - slopes .* z_sag)';
    z_f = A \ b;                              % focal plane position

    % Spot coordinates at this plane
    y_spot = Q_out(2,:) + slopes .* (z_f - z_sag);
    if strcmp(type, 'OffAxis')
        y_spot = y_spot - mean(y_spot);       % remove field shift
    end
    rms = sqrt(mean(y_spot.^2));
end