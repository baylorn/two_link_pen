% ME 8200: Modern Control Engineering — Course Project
% Two-Link Pendulum: Dynamics, Simulation, and Control

%% HOUSEKEEPING
clear; clc; close all;

SCRIPT_DIR          = fileparts(mfilename('fullpath'));
PROJECT_ROOT        = fileparts(SCRIPT_DIR);
PYTHON_DIR          = fullfile(PROJECT_ROOT, 'python');
DATA_HANDOFF_DIR    = fullfile(PROJECT_ROOT, 'data', 'handoff');
DATA_CACHE_DIR      = fullfile(PROJECT_ROOT, 'data', 'cache');
OUTPUT_FIGURES_DIR  = fullfile(PROJECT_ROOT, 'outputs', 'figures');
OUTPUT_ANIM_DIR     = fullfile(PROJECT_ROOT, 'outputs', 'animations');


ensure_dir(DATA_HANDOFF_DIR);
ensure_dir(DATA_CACHE_DIR);
ensure_dir(OUTPUT_FIGURES_DIR);
ensure_dir(OUTPUT_ANIM_DIR);


fig_file  = @(name) fullfile(OUTPUT_FIGURES_DIR, name);
anim_file = @(name) fullfile(OUTPUT_ANIM_DIR, name);
table_file = @(name) fullfile(OUTPUT_TABLES_DIR, name);
diag_file = @(name) fullfile(OUTPUT_DIAG_DIR, name);

%% RUN OPTIONS
BUILD_ANIMATIONS = false; % expensive animation generations
RUN_PART4_ROA_APPROX   = false;            % set true to run expensive search

PART4_ROA_DATA_FILE    = fullfile(DATA_CACHE_DIR, 'part4_roa_data.mat');
AUTO_SAVE_PART4_ROA_DATA = true;
EXPORT_PART6_PYTHON_INPUT = true;
PART6_PYTHON_INPUT_FILE = fullfile(DATA_HANDOFF_DIR, 'part6_python_input.mat');
RUN_PART6_PYTHON_COLLOCATION = true;
PART6_PYTHON_SCRIPT = fullfile(PYTHON_DIR, 'part7_segment_planner.py');
PART6_PYTHON_OUTPUT_PREFIX = fullfile(DATA_HANDOFF_DIR, 'part6_python_collocation');
PART6_PYTHON_NODES = 31;
PART6_PYTHON_HORIZON = 4.5;
PART6_PYTHON_U_MAX = 100.0;
PART6_PYTHON_USE_PYRUNFILE = false;
PART6_PYTHON_USE_WSL = true;
PART6_WSL_DISTRO = 'Ubuntu-24.04';
PART6_WSL_PYTHON = '~/drake-part6/bin/python';
RUN_PART7_EQUILIBRIA_TOUR = true;
PART7_PYTHON_SCRIPT = fullfile(PYTHON_DIR, 'part7_segment_planner.py');
PART7_PYTHON_INPUT_FILE = fullfile(DATA_HANDOFF_DIR, 'part7_python_input.mat');
PART7_PYTHON_OUTPUT_PREFIX = fullfile(DATA_HANDOFF_DIR, 'part7_equilibria_tour');
PART7_PYTHON_NODES = 25;
PART7_PYTHON_HORIZON = 3.5;
PART7_PYTHON_U_MAX = 100.0;

part4_roa_data = struct();

%% SYSTEM PARAMETERS
p.m1    = 1.0;          % Mass of link 1 [kg]
p.m2    = 1.5;          % Mass of link 2 [kg]
p.l1    = 0.5;          % Length of link 1 [m]
p.l2    = 1.0;          % Length of link 2 [m]
p.g     = 9.81;         % Gravitational acceleration [m/s^2]
p.r1    = p.l1 / 2;     % CoM of link 1 (uniform rod)
p.r2    = p.l2 / 2;     % CoM of link 2

% Moments of inertia about each link's own CoM (I = m*l^2/12)
p.I1    = p.m1 * p.l1^2 / 12;
p.I2    = p.m2 * p.l2^2 / 12;

% Scalar groupings from the Appendix
p.alpha = p.I1 + p.I2 + p.m1*p.r1^2 + p.m2*(p.l1^2 + p.r2^2);
p.beta  = p.m2 * p.l1 * p.r2;
p.delta = p.I2 + p.m2 * p.r2^2;

% Input mapping — torque applied at joint 1 only
p.B = [1; 0];

fprintf('=================================================================\n');
fprintf('SYSTEM PARAMETERS\n');
fprintf('=================================================================\n');
fprintf('  m1=%.1f kg,  m2=%.1f kg\n',        p.m1, p.m2);
fprintf('  l1=%.1f m,   l2=%.1f m\n',          p.l1, p.l2);
fprintf('  r1=%.2f m,   r2=%.2f m\n',          p.r1, p.r2);
fprintf('  I1=%.5f kg*m^2,  I2=%.5f kg*m^2\n', p.I1, p.I2);
fprintf('  alpha=%.5f,  beta=%.5f,  delta=%.5f\n', p.alpha, p.beta, p.delta);


%% PART 2: Free-Swing Simulation (u = 0)
fprintf('\n=================================================================\n');
fprintf('PART 2: FREE-SWING SIMULATION \n');
fprintf('=================================================================\n');

x0_fs = [pi/3; pi/6; 0; 0.02];   % [th1; th2; dth1; dth2]  IC per spec
T_fs  = 20.0;

fprintf('  IC: th1=%.1f deg, th2=%.1f deg, dth1=%.3f rad/s, dth2=%.3f rad/s\n', ...
    rad2deg(x0_fs(1)), rad2deg(x0_fs(2)), x0_fs(3), x0_fs(4));

opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-9);
[t_fs, y_fs] = ode45(@(t,x) rhs(x, 0, p), [0, T_fs], x0_fs, opts);
fprintf('  Solver completed successfully.\n');

th1_fs = rad2deg(wrapToPi(y_fs(:,1)));
th2_fs = rad2deg(wrapToPi(y_fs(:,2)));
th1_fs_unwrapped = rad2deg(y_fs(:,1));
th2_fs_unwrapped = rad2deg(y_fs(:,2));

figure('Name', 'Part 2: Free Swing');
subplot(2,1,1);
plot(t_fs, th1_fs, 'b-', 'LineWidth', 1.5);
ylabel('Angle (deg)');
title('Two-Link Pendulum — Free Swing Motion  (u = 0)');
legend('\theta_1  (link 1 abs. angle)'); grid on;

subplot(2,1,2);
plot(t_fs, th2_fs, 'r-', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Angle (deg)');
legend('\theta_2  (link 2 relative angle)'); grid on;

saveas(gcf, fig_file('part2_free_swing.png'));
fprintf('  Saved -> %s\n', fig_file('part2_free_swing.png'));

figure('Name', 'Part 2: Free Swing (Unwrapped)');
subplot(2,1,1);
plot(t_fs, th1_fs_unwrapped, 'b-', 'LineWidth', 1.5);
ylabel('Angle (deg)');
title('Two-Link Pendulum - Free Swing Motion  (u = 0)');
legend('\theta_1  (link 1 abs. angle)'); grid on;

subplot(2,1,2);
plot(t_fs, th2_fs_unwrapped, 'r-', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Angle (deg)');
legend('\theta_2  (link 2 relative angle)'); grid on;

saveas(gcf, fig_file('part2_free_swing_unwrapped.png'));
fprintf('  Saved -> %s\n', fig_file('part2_free_swing_unwrapped.png'));

if BUILD_ANIMATIONS
    animate_pendulum(t_fs, y_fs, p, anim_file('part2_free_swing_anim'), 'Free Swing  (u = 0)');
end

%% PART 3: Equilibrium Points and Linearization
fprintf('\n=================================================================\n');
fprintf('PART 3: EQUILIBRIUM POINTS AND LINEARIZATION\n');
fprintf('=================================================================\n');

eq_names = {'A (upright)', 'B (link1^, link2v)', 'C (hanging)', 'D (link1v, link2^)'};
eq_th1   = [ pi/2,  pi/2, -pi/2, -pi/2];
eq_th2   = [ 0.0,  -pi,    0.0,   pi  ];

fprintf('  Equilibrium configurations (qdot = 0):\n');
for i = 1:4
    Gv = G_vec(eq_th1(i), eq_th2(i), p);
    fprintf('    %-28s  th1=%6.1f deg  th2=%6.1f deg  G=[%.4f, %.4f]\n', ...
        eq_names{i}, rad2deg(eq_th1(i)), rad2deg(eq_th2(i)), Gv(1), Gv(2));
end

% Linearize about upright equilibrium: th1=pi/2, th2=0
th1_eq = pi/2;
th2_eq = 0.0;

M_eq    = M_mat(th2_eq, p);
Minv_eq = inv(M_eq);

% Jacobian of G w.r.t. q at the upright equilibrium
% At (pi/2, 0): sin(th1)=1, sin(th1+th2)=1
s1  = sin(th1_eq);
s12 = sin(th1_eq + th2_eq);

Kq = [-(p.m1*p.r1 + p.m2*p.l1)*p.g*s1 - p.m2*p.g*p.r2*s12,  -p.m2*p.g*p.r2*s12;
                                          -p.m2*p.g*p.r2*s12,  -p.m2*p.g*p.r2*s12];

A_lin = [zeros(2,2),  eye(2);
         -Minv_eq*Kq, zeros(2,2)];

B_lin       = zeros(4,1);
B_lin(3:4)  = Minv_eq * p.B;

fprintf('\n  M at upright equilibrium:\n');   disp(round(M_eq,   4));
fprintf('  Gravity Jacobian Kq:\n');          disp(round(Kq,     4));
fprintf('  A_lin:\n');                        disp(round(A_lin,  4));
fprintf('  B_lin^T: ');                       disp(round(B_lin', 4));

eig_ol = eig(A_lin);
fprintf('  Open-loop eigenvalues of A_lin:\n');  disp(round(eig_ol, 4));
fprintf('  (Positive real parts => upright equilibrium is unstable)\n');

Ctrb_mat = ctrb(A_lin, B_lin);
rk = rank(Ctrb_mat);
if rk == 4
    fprintf('  Controllability matrix rank: 4/4  ->  CONTROLLABLE\n');
else
    fprintf('  Controllability matrix rank: %d/4  ->  NOT controllable\n', rk);
end


%% PART 4: LQR Controller Design and Closed-Loop Simulation
fprintf('\n=================================================================\n');
fprintf('PART 4: LQR STABILIZATION AT UPRIGHT EQUILIBRIUM\n');
fprintf('=================================================================\n');

Q_lqr = diag([500, 200, 10, 10]);
R_lqr = 0.1;

% V(e) = e'*P_lqr*e.  Matches DFKI's lqr_controller.py approach.
[K_lqr, P_lqr] = lqr(A_lin, B_lin, Q_lqr, R_lqr);

fprintf('  LQR gain K = [%.4f, %.4f, %.4f, %.4f]\n', K_lqr);

A_cl   = A_lin - B_lin*K_lqr;
eig_cl = eig(A_cl);
fprintf('  Closed-loop eigenvalues:\n'); disp(round(eig_cl, 4));
fprintf('  (All negative real parts => stable)\n');

% Defined here so Parts 5 and 6 share a single set of values.
% V_thresh = V(e) at the geometric tolerance boundary: ensures the ellipsoid
TOL_TH1  = deg2rad(15);
TOL_TH2  = deg2rad(15);
TOL_VEL  = 1.5;
e_thresh = [TOL_TH1; TOL_TH2; TOL_VEL; TOL_VEL];
V_thresh = e_thresh' * P_lqr * e_thresh;
fprintf('  Tolerance-calibrated Lyapunov threshold V_thresh = %.2f\n', V_thresh);

% Simulate from a small perturbation near the upright
x0_lqr    = [th1_eq - 0.15; th2_eq + 0.10; 0; 0];
T_lqr     = 10.0;
U_LQR_MAX = 80.0;

fprintf('  IC: th1=%.2f deg (D=%.2f deg),  th2=%.2f deg\n', ...
    rad2deg(x0_lqr(1)), rad2deg(x0_lqr(1)-th1_eq), rad2deg(x0_lqr(2)));

[t_lqr, y_lqr] = ode45(@(t,x) rhs(x, lqr_ctrl(x, K_lqr, th1_eq, th2_eq, U_LQR_MAX), p), ...
    [0, T_lqr], x0_lqr, opts);
fprintf('  Solver completed successfully.\n');

u_lqr_hist = arrayfun(@(i) lqr_ctrl(y_lqr(i,:)', K_lqr, th1_eq, th2_eq, U_LQR_MAX), ...
    1:size(y_lqr,1));

figure('Name', 'Part 4: LQR Control');
subplot(3,1,1);
plot(t_lqr, rad2deg(y_lqr(:,1)), 'b-', 'LineWidth', 2); hold on;
plot(t_lqr, rad2deg(y_lqr(:,2)), 'r-', 'LineWidth', 2);
yline(rad2deg(th1_eq), 'b--', 'Alpha', 0.45);
yline(rad2deg(th2_eq), 'r--', 'Alpha', 0.45);
ylabel('Angle (deg)'); title('LQR Stabilization at Upright Equilibrium');
legend('\theta_1', '\theta_2', '\theta_1^* = 90°', '\theta_2^* = 0°');
grid on;

subplot(3,1,2);
plot(t_lqr, rad2deg(y_lqr(:,3)), 'b-', 'LineWidth', 2); hold on;
plot(t_lqr, rad2deg(y_lqr(:,4)), 'r-', 'LineWidth', 2);
yline(0, 'k--', 'Alpha', 0.3);
ylabel('Angular Velocity (deg/s)');
legend({'$\dot{\theta}_1$', '$\dot{\theta}_2$'}, 'Interpreter', 'latex'); grid on;

subplot(3,1,3);
plot(t_lqr, u_lqr_hist, 'g-', 'LineWidth', 2);
yline(0, 'k--', 'Alpha', 0.3);
xlabel('Time (s)'); ylabel('Torque (N·m)');
legend('Control torque  u'); grid on;

saveas(gcf, fig_file('part4_lqr_control.png'));
fprintf('  Saved -> %s\n', fig_file('part4_lqr_control.png'));

if BUILD_ANIMATIONS
    animate_pendulum(t_lqr, y_lqr, p, anim_file('part4_lqr_anim'), 'LQR Stabilization');
end

if ~RUN_PART4_ROA_APPROX && isfile(PART4_ROA_DATA_FILE)
    loaded_roa = load(PART4_ROA_DATA_FILE, 'part4_roa_data');
    if isfield(loaded_roa, 'part4_roa_data')
        part4_roa_data = loaded_roa.part4_roa_data;
        if isfield(part4_roa_data, 'c_roa')
            c_roa = part4_roa_data.c_roa;
        end
        fprintf('\n  Loaded saved Part 4 ROA data from %s\n', PART4_ROA_DATA_FILE);
    end
end

if RUN_PART4_ROA_APPROX
    fprintf('\n  Basin boundary search on the zero-velocity angle slice:\n');

    search_cfg.n_dirs        = 72;
    search_cfg.r_start       = deg2rad(4.0);
    search_cfg.r_growth      = 1.6;
    search_cfg.r_max         = deg2rad(220.0);
    search_cfg.bisect_iters  = 8;
    search_cfg.t_final       = 10.0;
    search_cfg.show_progress = true;
    search_cfg.use_parallel  = true;

    search_cfg.angle_tol = deg2rad(5.0);
    search_cfg.vel_tol   = deg2rad(12.0);
    search_cfg.max_speed = deg2rad(1200.0);
    search_cfg.max_dev1  = deg2rad(170.0);
    search_cfg.max_dev2  = deg2rad(340.0);

    ray_angles = linspace(-pi, pi, search_cfg.n_dirs + 1);
    ray_angles(end) = [];

    boundary_radius = zeros(search_cfg.n_dirs, 1);
    boundary_known  = false(search_cfg.n_dirs, 1);
    n_trials        = 0;

    fprintf('    directions tested: %d\n', search_cfg.n_dirs);
    fprintf('    initial radius: %.1f deg, growth factor: %.2f, max radius: %.1f deg\n', ...
        rad2deg(search_cfg.r_start), search_cfg.r_growth, rad2deg(search_cfg.r_max));
    fprintf('    bisection refinements per direction: %d\n', search_cfg.bisect_iters);
    fprintf('    parallel execution requested: %s\n', ...
        mat2str(search_cfg.use_parallel));

    if search_cfg.show_progress
        roa_progress('reset', search_cfg.n_dirs);
    end

    dir_offsets_cell = cell(search_cfg.n_dirs, 1);
    dir_success_cell = cell(search_cfg.n_dirs, 1);
    dir_trials       = zeros(search_cfg.n_dirs, 1);

    if search_cfg.use_parallel
        try
            if license('test', 'Distrib_Computing_Toolbox')
                pool = gcp('nocreate');
                if isempty(pool)
                    parpool('threads');
                end
                q_progress = parallel.pool.DataQueue;
                if search_cfg.show_progress
                    afterEach(q_progress, @(n_local) roa_progress(n_local));
                end
                parfor i_dir = 1:search_cfg.n_dirs
                    [boundary_radius(i_dir), boundary_known(i_dir), dir_offsets_cell{i_dir}, ...
                        dir_success_cell{i_dir}, dir_trials(i_dir)] = ...
                        lqr_boundary_ray(ray_angles(i_dir), th1_eq, th2_eq, K_lqr, U_LQR_MAX, ...
                        search_cfg, p, opts);
                    if search_cfg.show_progress
                        send(q_progress, dir_trials(i_dir));
                    end
                end
            else
                fprintf('    Parallel Computing Toolbox not available, using serial search\n');
                search_cfg.use_parallel = false;
            end
        catch ME
            fprintf('    parallel boundary search fallback -> serial (%s)\n', ME.message);
            search_cfg.use_parallel = false;
        end
    end

    if ~search_cfg.use_parallel
        for i_dir = 1:search_cfg.n_dirs
            [boundary_radius(i_dir), boundary_known(i_dir), dir_offsets_cell{i_dir}, ...
                dir_success_cell{i_dir}, dir_trials(i_dir)] = ...
                lqr_boundary_ray(ray_angles(i_dir), th1_eq, th2_eq, K_lqr, U_LQR_MAX, ...
                search_cfg, p, opts);

            n_trials = n_trials + dir_trials(i_dir);
            if search_cfg.show_progress
                roa_progress(dir_trials(i_dir));
            end
        end
    else
        n_trials = sum(dir_trials);
    end

    if search_cfg.show_progress
        roa_progress('finish');
    end

    tested_offsets = vertcat(dir_offsets_cell{:});
    tested_success = vertcat(dir_success_cell{:});

    boundary_offsets_deg = rad2deg([boundary_radius .* cos(ray_angles(:)), ...
                                    boundary_radius .* sin(ray_angles(:))]);
    boundary_abs_deg = [rad2deg(th1_eq) + boundary_offsets_deg(:,1), ...
                        rad2deg(th2_eq) + boundary_offsets_deg(:,2)];

    fprintf('    total ODE solves: %d\n', n_trials);
    fprintf('    approximate stabilizable th1 range: [%.1f, %.1f] deg\n', ...
        min(boundary_abs_deg(:,1)), max(boundary_abs_deg(:,1)));
    fprintf('    approximate stabilizable th2 range: [%.1f, %.1f] deg\n', ...
        min(boundary_abs_deg(:,2)), max(boundary_abs_deg(:,2)));
    fprintf('    directions bracketed before r_max: %d / %d\n', ...
        nnz(boundary_known), search_cfg.n_dirs);

    boundary_plot = [boundary_offsets_deg; boundary_offsets_deg(1,:)];

    figure('Name', 'Part 4: LQR Basin Boundary Search');
    tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    nexttile;
    scatter(tested_offsets(~tested_success,1), tested_offsets(~tested_success,2), ...
        16, [0.85 0.2 0.2], 'filled'); hold on;
    scatter(tested_offsets(tested_success,1), tested_offsets(tested_success,2), ...
        16, [0.2 0.6 0.2], 'filled');
    plot(boundary_plot(:,1), boundary_plot(:,2), 'k-', 'LineWidth', 2);
    plot(0, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    xlabel('\Delta\theta_1(0)  [deg]'); ylabel('\Delta\theta_2(0)  [deg]');
    title('Approximate LQR Basin Boundary');
    legend('failed trial', 'stabilized trial', 'boundary estimate', 'equilibrium', ...
        'Location', 'best');
    axis equal; grid on;

    nexttile;
    polarplot([ray_angles, ray_angles(1)], ...
              [rad2deg(boundary_radius(:))', rad2deg(boundary_radius(1))], ...
              'k-', 'LineWidth', 2);
    title('Boundary Radius by Direction');

    saveas(gcf, fig_file('part4_lqr_basin_boundary.png'));
    fprintf('  Saved -> %s\n', fig_file('part4_lqr_basin_boundary.png'));

    fprintf('\n  Ellipsoidal ROA estimate from V(e) = e''P_lqr e:\n');

    boundary_err = [deg2rad(boundary_offsets_deg), zeros(search_cfg.n_dirs, 2)];
    boundary_V = sum((boundary_err * P_lqr) .* boundary_err, 2);

    if any(boundary_radius > 0)
        c_slice = min(boundary_V(boundary_radius > 0));
    else
        e0_lqr = lqr_error(x0_lqr, th1_eq, th2_eq);
        c_slice = e0_lqr' * P_lqr * e0_lqr;
    end

    rng(1);
    surface_dirs = randn(4, 300);
    surface_dirs = surface_dirs ./ vecnorm(surface_dirs);

    c_lo = 0.0;
    c_hi = c_slice;
    for i = 1:12
        c_mid = 0.5 * (c_lo + c_hi);
        if ellipsoid_surface_decreases(c_mid, P_lqr, surface_dirs, ...
                K_lqr, th1_eq, th2_eq, U_LQR_MAX, p)
            c_lo = c_mid;
        else
            c_hi = c_mid;
        end
    end
    c_roa = c_lo;

    fprintf('    slice-seeded level c_slice = %.4f\n', c_slice);
    fprintf('    verified ellipsoid level  c_roa   = %.4f\n', c_roa);
    fprintf('    (V_thresh from tolerances           = %.4f  for reference)\n', V_thresh);

    cb = rad2deg(sqrt(c_roa * diag(inv(P_lqr))'));
    fprintf('    conservative component bounds from e''Pe <= c_roa:\n');
    fprintf('      |theta1| <= %.2f deg   |theta2| <= %.2f deg\n', cb(1), cb(2));
    fprintf('      |dtheta1| <= %.2f deg/s  |dtheta2| <= %.2f deg/s\n', cb(3), cb(4));

    E2 = P_lqr(1:2, 1:2);
    psi   = linspace(0, 2*pi, 361);
    dirs2 = [cos(psi); sin(psi)];
    radii = sqrt(c_roa ./ sum((E2 * dirs2) .* dirs2, 1));
    ellipse_xy = rad2deg((dirs2 .* radii)');

    figure('Name', 'Part 4: Boundary vs Ellipsoidal ROA');
    scatter(tested_offsets(~tested_success,1), tested_offsets(~tested_success,2), ...
        16, [0.85 0.2 0.2], 'filled'); hold on;
    scatter(tested_offsets(tested_success,1), tested_offsets(tested_success,2), ...
        16, [0.2 0.6 0.2], 'filled');
    plot(boundary_plot(:,1), boundary_plot(:,2), 'k-', 'LineWidth', 2);
    plot(ellipse_xy(:,1), ellipse_xy(:,2), 'b--', 'LineWidth', 2);
    plot(0, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    xlabel('\Delta\theta_1(0)  [deg]'); ylabel('\Delta\theta_2(0)  [deg]');
    title('Empirical Boundary vs Lyapunov Ellipsoid');
    legend('failed trial', 'stabilized trial', 'empirical boundary', ...
        'ellipsoidal ROA', 'equilibrium', 'Location', 'best');
    axis equal; grid on;
    saveas(gcf, fig_file('part4_lqr_roa_ellipsoid.png'));
    fprintf('  Saved -> %s\n', fig_file('part4_lqr_roa_ellipsoid.png'));

    fprintf('\n  Boundary validation on the zero-velocity slice:\n');
    val_idx = unique(round(linspace(1, search_cfg.n_dirs, min(12, search_cfg.n_dirs))));
    n_val = numel(val_idx);
    val_inside_pts     = zeros(n_val, 2);
    val_outside_pts    = zeros(n_val, 2);
    val_inside_success = false(n_val, 1);
    val_outside_success = false(n_val, 1);

    for k = 1:n_val
        i_dir = val_idx(k);
        dir2  = [cos(ray_angles(i_dir)); sin(ray_angles(i_dir))];
        r_b   = boundary_radius(i_dir);

        x_inside  = [th1_eq; th2_eq; 0; 0] + [0.95 * r_b * dir2; 0; 0];
        x_outside = [th1_eq; th2_eq; 0; 0] + [1.05 * r_b * dir2; 0; 0];

        [val_inside_success(k), ~]  = lqr_basin_trial(x_inside,  K_lqr, th1_eq, th2_eq, U_LQR_MAX, ...
            search_cfg.t_final, search_cfg.angle_tol, search_cfg.vel_tol, ...
            search_cfg.max_speed, search_cfg.max_dev1, search_cfg.max_dev2, p, opts);
        [val_outside_success(k), ~] = lqr_basin_trial(x_outside, K_lqr, th1_eq, th2_eq, U_LQR_MAX, ...
            search_cfg.t_final, search_cfg.angle_tol, search_cfg.vel_tol, ...
            search_cfg.max_speed, search_cfg.max_dev1, search_cfg.max_dev2, p, opts);

        val_inside_pts(k, :)  = rad2deg([x_inside(1)  - th1_eq, x_inside(2)  - th2_eq]);
        val_outside_pts(k, :) = rad2deg([x_outside(1) - th1_eq, x_outside(2) - th2_eq]);
    end

    fprintf('    inside-point success rate:  %d / %d\n', nnz(val_inside_success), n_val);
    fprintf('    outside-point success rate: %d / %d\n', nnz(val_outside_success), n_val);

    figure('Name', 'Part 4: Boundary Validation');
    scatter(tested_offsets(~tested_success,1), tested_offsets(~tested_success,2), ...
        12, [0.85 0.2 0.2], 'filled'); hold on;
    scatter(tested_offsets(tested_success,1),  tested_offsets(tested_success,2),  ...
        12, [0.8 0.8 0.8], 'filled');
    plot(boundary_plot(:,1), boundary_plot(:,2), 'k-', 'LineWidth', 2);
    scatter(val_inside_pts( val_inside_success,1),  val_inside_pts( val_inside_success,2),  40, [0.1 0.55 0.1], 'filled');
    scatter(val_inside_pts(~val_inside_success,1),  val_inside_pts(~val_inside_success,2),  40, [0.0 0.0 0.0],  'filled');
    scatter(val_outside_pts( val_outside_success,1),val_outside_pts( val_outside_success,2),45, [0.2 0.4 0.9], 'd', 'filled');
    scatter(val_outside_pts(~val_outside_success,1),val_outside_pts(~val_outside_success,2),45, [0.9 0.5 0.0], 'd', 'filled');
    plot(ellipse_xy(:,1), ellipse_xy(:,2), 'b--', 'LineWidth', 2);
    xlabel('\Delta\theta_1(0)  [deg]'); ylabel('\Delta\theta_2(0)  [deg]');
    title('Boundary Validation on Zero-Velocity Slice');
    legend('failed trials', 'stabilized trials', 'empirical boundary', ...
        'inside validated stable', 'inside validated fail', ...
        'outside validated stable', 'outside validated fail', ...
        'ellipsoidal ROA', 'Location', 'best');
    axis equal; grid on;
    saveas(gcf, fig_file('part4_lqr_boundary_validation.png'));
    fprintf('  Saved -> %s\n', fig_file('part4_lqr_boundary_validation.png'));

    part4_roa_data.search_cfg              = search_cfg;
    part4_roa_data.ray_angles              = ray_angles;
    part4_roa_data.boundary_radius         = boundary_radius;
    part4_roa_data.boundary_known          = boundary_known;
    part4_roa_data.boundary_offsets_deg    = boundary_offsets_deg;
    part4_roa_data.boundary_abs_deg        = boundary_abs_deg;
    part4_roa_data.boundary_plot           = boundary_plot;
    part4_roa_data.tested_offsets          = tested_offsets;
    part4_roa_data.tested_success          = tested_success;
    part4_roa_data.n_trials                = n_trials;
    part4_roa_data.P_lqr                   = P_lqr;
    part4_roa_data.c_slice                 = c_slice;
    part4_roa_data.c_roa                   = c_roa;
    part4_roa_data.component_bounds_deg    = cb;
    part4_roa_data.ellipse_xy              = ellipse_xy;
    part4_roa_data.validation_idx          = val_idx;
    part4_roa_data.validation_inside_pts   = val_inside_pts;
    part4_roa_data.validation_outside_pts  = val_outside_pts;
    part4_roa_data.validation_inside_success  = val_inside_success;
    part4_roa_data.validation_outside_success = val_outside_success;
    part4_roa_data.data_file               = PART4_ROA_DATA_FILE;
    fprintf('  ROA data available in variable: part4_roa_data\n');
    if AUTO_SAVE_PART4_ROA_DATA
        save(PART4_ROA_DATA_FILE, 'part4_roa_data');
        fprintf('  Auto-saved -> %s\n', PART4_ROA_DATA_FILE);
    end
else
    fprintf('\n  Part 4 basin/ROA approximation skipped  (RUN_PART4_ROA_APPROX = false)\n');
end

% Display saved ROA data when not re-running
if ~RUN_PART4_ROA_APPROX && ~isempty(fieldnames(part4_roa_data))
    fprintf('  Using saved Part 4 ROA data for Lyapunov/validation outputs.\n');

    if isfield(part4_roa_data, 'c_roa')
        c_roa = part4_roa_data.c_roa;
        fprintf('\n  Ellipsoidal ROA from saved data:\n');
        fprintf('    verified ellipsoid level c_roa = %.4f\n', c_roa);
    end
    if isfield(part4_roa_data, 'component_bounds_deg')
        cb = part4_roa_data.component_bounds_deg;
        fprintf('    conservative component bounds from e''Pe <= c_roa:\n');
        fprintf('      |theta1| <= %.2f deg   |theta2| <= %.2f deg\n', cb(1), cb(2));
        fprintf('      |dtheta1| <= %.2f deg/s  |dtheta2| <= %.2f deg/s\n', cb(3), cb(4));
    end
    if isfield(part4_roa_data, 'validation_inside_success')
        n_in  = numel(part4_roa_data.validation_inside_success);
        n_out = numel(part4_roa_data.validation_outside_success);
        fprintf('    inside-point success rate:  %d / %d\n', ...
            nnz(part4_roa_data.validation_inside_success), n_in);
        fprintf('    outside-point success rate: %d / %d\n', ...
            nnz(part4_roa_data.validation_outside_success), n_out);
    end
    if isfield(part4_roa_data, 'tested_offsets') && isfield(part4_roa_data, 'ellipse_xy')
        figure('Name', 'Part 4: Boundary vs Ellipsoidal ROA');
        scatter(part4_roa_data.tested_offsets(~part4_roa_data.tested_success,1), ...
                part4_roa_data.tested_offsets(~part4_roa_data.tested_success,2), ...
                16, [0.85 0.2 0.2], 'filled'); hold on;
        scatter(part4_roa_data.tested_offsets(part4_roa_data.tested_success,1), ...
                part4_roa_data.tested_offsets(part4_roa_data.tested_success,2), ...
                16, [0.2 0.6 0.2], 'filled');
        plot(part4_roa_data.boundary_plot(:,1), part4_roa_data.boundary_plot(:,2), 'k-', 'LineWidth', 2);
        plot(part4_roa_data.ellipse_xy(:,1),    part4_roa_data.ellipse_xy(:,2),    'b--','LineWidth', 2);
        plot(0, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
        xlabel('\Delta\theta_1(0)  [deg]'); ylabel('\Delta\theta_2(0)  [deg]');
        title('Empirical Boundary vs Lyapunov Ellipsoid');
        legend('failed trial', 'stabilized trial', 'empirical boundary', ...
            'ellipsoidal ROA', 'equilibrium', 'Location', 'best');
        axis equal; grid on;
        saveas(gcf, fig_file('part4_lqr_roa_ellipsoid.png'));
        fprintf('  Saved -> %s  (from saved data)\n', fig_file('part4_lqr_roa_ellipsoid.png'));
    end
elseif ~RUN_PART4_ROA_APPROX
    fprintf('  No saved Part 4 ROA data found at %s\n', PART4_ROA_DATA_FILE);
end

% Use the ROA-verified level (c_roa) when available — it is physically
use_roa_ellipsoid = isfinite(c_roa) && (c_roa > 0);
if use_roa_ellipsoid
    c_switch     = c_roa;
    switch_label = sprintf('ROA-verified ellipsoid  (c_roa=%.2f)', c_roa);
else
    c_switch     = V_thresh;
    switch_label = sprintf('tolerance-calibrated ellipsoid  (V_thresh=%.2f)', V_thresh);
end
fprintf('\n  LQR handoff ellipsoid level: %s\n', switch_label);


%% PART 5: Energy-Based Swing-Up + LQR Switching
fprintf('\n=================================================================\n');
fprintf('PART 5 (BONUS): SWING-UP CONTROLLER + LQR SWITCHING\n');
fprintf('=================================================================\n');

% Link-1 energy
E1_star = (p.m1*p.r1 + p.m2*p.l1) * p.g;
fprintf('  Link-1 E1* target  = %.4f J\n', E1_star);

k_sw     = 20.0;
k_th2    =  3.0;
k_dth2   =  1.0;
u_max_es = 70.0;
EPS      = 0.08;

x0_sw5 = [-pi/2; 0; 0.05; 0];
T_sw5  = 60.0;
fprintf('  IC: th1=%.1f deg (hanging straight down)\n', rad2deg(x0_sw5(1)));

sw5_ctrl = @(x) swingup_ctrl_link1(x, k_sw, k_th2, k_dth2, u_max_es, EPS, E1_star, p);
ev5      = @(t,x) basin_event(t, x, th1_eq, th2_eq, TOL_TH1, TOL_TH2, TOL_VEL, TOL_VEL);

opts5 = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'Events', ev5);
[t5_1, y5_1, te5, ye5, ~] = ode45(@(t,x) rhs(x, sw5_ctrl(x), p), ...
    [0, T_sw5], x0_sw5, opts5);

if ~isempty(te5)
    t_sw5 = te5(1);
    fprintf('  *** Switched to LQR at t = %.3f s ***\n', t_sw5);
    [t5_2, y5_2] = ode45(@(t,x) rhs(x, lqr_ctrl(x, K_lqr, th1_eq, th2_eq, U_LQR_MAX), p), ...
        [t_sw5, T_sw5], ye5(1,:)', opts);
    t5 = [t5_1;      t5_2(2:end)  ];
    y5 = [y5_1;      y5_2(2:end,:)];
else
    t_sw5 = [];
    t5 = t5_1;  y5 = y5_1;
    fprintf('  (LQR basin not reached within simulation window)\n');
end
fprintf('  Solver completed successfully.\n');

in_lqr5 = false;
u5 = zeros(size(t5));
for i = 1:length(t5)
    if ~in_lqr5 && ~isempty(t_sw5) && t5(i) >= t_sw5, in_lqr5 = true; end
    if in_lqr5
        u5(i) = lqr_ctrl(y5(i,:)', K_lqr, th1_eq, th2_eq, U_LQR_MAX);
    else
        u5(i) = sw5_ctrl(y5(i,:)');
    end
end

t_end5 = min(25, t5(end));
m5     = t5 <= t_end5;

figure('Name', 'Part 5: Energy Swing-Up');
subplot(3,1,1);
plot(t5(m5), rad2deg(wrapToPi(y5(m5,1))), 'b-', 'LineWidth', 1.8); hold on;
plot(t5(m5), rad2deg(wrapToPi(y5(m5,2))), 'r-', 'LineWidth', 1.8);
yline(rad2deg(th1_eq), 'b--', 'Alpha', 0.4);
yline(rad2deg(th2_eq), 'r--', 'Alpha', 0.4);
ylabel('Angle (deg)'); title('Energy-Based Swing-Up + LQR Switching Control');
subtitle(sprintf('Switch → LQR  (t=%.2f s)', t_sw5));
xline(t_sw5, 'k:', 'LineWidth', 2);
legend('\theta_1', '\theta_2'); grid on;

subplot(3,1,2);
plot(t5(m5), rad2deg(y5(m5,3)), 'b-', 'LineWidth', 1.8); hold on;
plot(t5(m5), rad2deg(y5(m5,4)), 'r-', 'LineWidth', 1.8);
xline(t_sw5, 'k:', 'LineWidth', 2);
yline(0, 'k--', 'Alpha', 0.3);
ylabel('Angular Velocity (deg/s)');
legend({'$\dot{\theta}_1$', '$\dot{\theta}_2$'}, 'Interpreter', 'latex'); grid on;

subplot(3,1,3);
plot(t5(m5), u5(m5), 'g-', 'LineWidth', 1.8);
xline(t_sw5, 'k:', 'LineWidth', 2);
yline(0, 'k--', 'Alpha', 0.3);
xlabel('Time (s)'); ylabel('Torque (N·m)');
legend('Control torque  u'); grid on;

saveas(gcf, fig_file('part5_swingup_control.png'));
fprintf('  Saved -> %s\n', fig_file('part5_swingup_control.png'));

figure('Name', 'Part 5: Energy Swing-Up (Unwrapped)');
subplot(3,1,1);
plot(t5(m5), rad2deg(y5(m5,1)), 'b-', 'LineWidth', 1.8); hold on;
plot(t5(m5), rad2deg(y5(m5,2)), 'r-', 'LineWidth', 1.8);
yline(rad2deg(th1_eq), 'b--', 'Alpha', 0.3);
yline(rad2deg(th2_eq), 'r--', 'Alpha', 0.3);
ylabel('Angle (deg)'); title('Energy-Based Swing-Up + LQR Switching');
subtitle(sprintf('Switch → LQR  (t=%.2f s)', t_sw5));
xline(t_sw5, 'k:', 'LineWidth', 2);
legend('\theta_1', '\theta_2', '\theta_1^* = 90°', '\theta_2^* = 0°'); grid on;

subplot(3,1,2);
plot(t5(m5), rad2deg(y5(m5,3)), 'b-', 'LineWidth', 1.8); hold on;
plot(t5(m5), rad2deg(y5(m5,4)), 'r-', 'LineWidth', 1.8);
xline(t_sw5, 'k:', 'LineWidth', 2);

yline(0, 'k--', 'Alpha', 0.3);
ylabel('Angular Velocity (deg/s)');
legend({'$\dot{\theta}_1$', '$\dot{\theta}_2$'}, 'Interpreter', 'latex'); grid on;

subplot(3,1,3);
plot(t5(m5), u5(m5), 'g-', 'LineWidth', 1.8);
xline(t_sw5, 'k:', 'LineWidth', 2);

yline(0, 'k--', 'Alpha', 0.3);
xlabel('Time (s)'); ylabel('Torque (N·m)');
legend('Control torque  u'); grid on;

saveas(gcf, fig_file('part5_swingup_control_unwrapped.png'));
fprintf('  Saved -> %s\n', fig_file('part5_swingup_control_unwrapped.png'));

% if BUILD_ANIMATIONS
    animate_pendulum(t5(m5), y5(m5,:), p, anim_file('part5_swingup_anim'), 'Energy Swing-Up + LQR');
% end

%% PART 6: PFL Swing-Up + LQR Switching
fprintf('\n=================================================================\n');
fprintf('PART 6: TRAJECTORY-OPTIMIZED SWING-UP + LQR SWITCHING\n');
fprintf('=================================================================\n');

x0_sw6 = [-pi/2; 0; 0; 0];
T_sw6  = 20.0;
fprintf('  IC: th1=%.1f deg, th2=%.1f deg (hanging)\n', ...
    rad2deg(x0_sw6(1)), rad2deg(x0_sw6(2)));

fprintf('  Planner backend: Python generalized segment planner\n');
fprintf('  Python script: %s\n', PART6_PYTHON_SCRIPT);
fprintf('  Mesh: %d nodes over %.2f s\n', PART6_PYTHON_NODES, PART6_PYTHON_HORIZON);
fprintf('  Torque limit: %.1f N*m\n', PART6_PYTHON_U_MAX);
fprintf('  LQR handoff: %s\n', switch_label);
if PART6_PYTHON_USE_WSL
    fprintf('  Python runtime: WSL (%s, %s)\n', PART6_WSL_DISTRO, PART6_WSL_PYTHON);
end

run_python_segment_planner(PART6_PYTHON_SCRIPT, PART7_PYTHON_INPUT_FILE, ...
    PART6_PYTHON_OUTPUT_PREFIX, PART6_PYTHON_NODES, PART6_PYTHON_HORIZON, ...
    PART6_PYTHON_U_MAX, 'C_hanging', 'A_upright', 'A_upright', ...
    PART6_PYTHON_USE_WSL, PART6_WSL_DISTRO, PART6_WSL_PYTHON);

py_out_file = [PART6_PYTHON_OUTPUT_PREFIX, '.mat'];
if ~isfile(py_out_file)
    error('Python Part 6 output file not found: %s', py_out_file);
end
py_out = load(py_out_file);

t_nodes = py_out.t_nodes(:);
y_nom = force_state_history_shape(py_out.X_opt);
u_opt = py_out.U_opt(:)';
t_nom = t_nodes;

t6 = py_out.t_sim(:);
y6 = force_state_history_shape(py_out.X_sim);
u6 = py_out.u_sim(:);

if isfield(py_out, 't_switch') && ~isempty(py_out.t_switch) && isfinite(py_out.t_switch)
    t_sw6 = double(py_out.t_switch);
    idx_sw = find(t6 >= t_sw6, 1, 'first');
    if isempty(idx_sw), idx_sw = length(t6); end
    x_sw6 = y6(idx_sw,:)';
    fprintf('  *** Switched to LQR at t = %.3f s ***  (th1=%.1f deg, th2=%.1f deg)\n', ...
        t_sw6, rad2deg(wrapToPi(x_sw6(1))), rad2deg(wrapToPi(x_sw6(2))));
else
    t_sw6 = [];
    fprintf('  (LQR basin not reached within Python-planned simulation window)\n');
end
fprintf('  Python generalized segment completed successfully.\n');

th1_ref_hist = rad2deg(interp1(t_nom, wrapToPi(y_nom(:,1)), t6, 'linear', 'extrap'));
th1_ref_hist_unwrapped = rad2deg(interp1(t_nom, y_nom(:,1), t6, 'linear', 'extrap'));
part6_plot_name = 'Part 6: Python Generalized Segment Planner';
part6_plot_title = 'Python Generalized Segment Swing-Up + LQR Switching';
part6_plot_file = fig_file('part6_python_collocation.png');
part6_plot_file_unwrapped = fig_file('part6_python_collocation_unwrapped.png');
part6_anim_file = anim_file('part6_python_collocation_anim');

t_end6 = min(18, t6(end));
m6     = t6 <= t_end6;

figure('Name', part6_plot_name);
subplot(3,1,1);
plot(t6(m6), rad2deg(wrapToPi(y6(m6,1))), 'b-', 'LineWidth', 2); hold on;
plot(t6(m6), rad2deg(wrapToPi(y6(m6,2))), 'r-', 'LineWidth', 2);
plot(t6(m6), th1_ref_hist(m6),            'b:', 'LineWidth', 1.5);
yline(rad2deg(th1_eq), 'b--', 'Alpha', 0.3);
yline(rad2deg(th2_eq), 'r--', 'Alpha', 0.3);
ylabel('Angle (deg)'); title(part6_plot_title);
subtitle(sprintf('Switch → LQR  (t=%.2f s)', t_sw6));
xline(t_sw6, 'k:', 'LineWidth', 2);
legend('\theta_1', '\theta_2', '\theta_1 nominal'); grid on;

subplot(3,1,2);
plot(t6(m6), rad2deg(y6(m6,3)), 'b-', 'LineWidth', 2); hold on;
plot(t6(m6), rad2deg(y6(m6,4)), 'r-', 'LineWidth', 2);
xline(t_sw6, 'k:', 'LineWidth', 2);
yline(0, 'k--', 'Alpha', 0.3);
ylabel('Angular Velocity (deg/s)');
legend({'$\dot{\theta}_1$', '$\dot{\theta}_2$'}, 'Interpreter', 'latex'); grid on;

subplot(3,1,3);
plot(t6(m6), u6(m6), 'g-', 'LineWidth', 2);
xline(t_sw6, 'k:', 'LineWidth', 2);
yline(0, 'k--', 'Alpha', 0.3);
xlabel('Time (s)'); ylabel('Torque (N·m)');
legend('Control torque  u'); grid on;

saveas(gcf, part6_plot_file);
fprintf('  Saved -> %s\n', part6_plot_file);

figure('Name', [part6_plot_name, ' (Unwrapped)']);
subplot(3,1,1);
plot(t6(m6), rad2deg(y6(m6,1)), 'b-', 'LineWidth', 2); hold on;
plot(t6(m6), rad2deg(y6(m6,2)), 'r-', 'LineWidth', 2);
plot(t6(m6), th1_ref_hist_unwrapped(m6), 'b:', 'LineWidth', 1.5);
yline(rad2deg(th1_eq), 'b--', 'Alpha', 0.3);
yline(rad2deg(th2_eq), 'r--', 'Alpha', 0.3);
ylabel('Angle (deg)'); title(part6_plot_title);
subtitle(sprintf('Switch → LQR  (t=%.2f s)', t_sw6));
xline(t_sw6, 'k:', 'LineWidth', 2);
legend('\theta_1', '\theta_2', '\theta_1 nominal'); grid on;

subplot(3,1,2);
plot(t6(m6), rad2deg(y6(m6,3)), 'b-', 'LineWidth', 2); hold on;
plot(t6(m6), rad2deg(y6(m6,4)), 'r-', 'LineWidth', 2);
xline(t_sw6, 'k:', 'LineWidth', 2);
yline(0, 'k--', 'Alpha', 0.3);
ylabel('Angular Velocity (deg/s)');
legend({'$\dot{\theta}_1$', '$\dot{\theta}_2$'}, 'Interpreter', 'latex'); grid on;

subplot(3,1,3);
plot(t6(m6), u6(m6), 'g-', 'LineWidth', 2);
if ~isempty(t_sw6) && t_sw6 <= t_end6, xline(t_sw6, 'k:', 'LineWidth', 2); end
yline(0, 'k--', 'Alpha', 0.3);
xlabel('Time (s)'); ylabel('Torque (N·m)');
legend('Control torque  u'); grid on;

saveas(gcf, part6_plot_file_unwrapped);
fprintf('  Saved -> %s\n', part6_plot_file_unwrapped);

if BUILD_ANIMATIONS
    animate_pendulum(t6(m6), y6(m6,:), p, part6_anim_file, part6_plot_title);
end


%% PART 7 PREP: Local LQR Designs for All Equilibria
fprintf('\n=================================================================\n');
fprintf('PART 7 PREP: LOCAL LQR DESIGNS FOR EQUILIBRIA TOUR\n');
fprintf('=================================================================\n');

part7_eq = struct();
part7_eq.A_upright = [ pi/2;    0;   0; 0];
part7_eq.B_updown  = [ pi/2; -pi;   0; 0];
part7_eq.C_hanging = [-pi/2;    0;   0; 0];
part7_eq.D_downup  = [-pi/2;  pi;   0; 0];

Q_part7_local = diag([300, 250, 20, 20]);
R_part7_local = 0.2;
part7_local_lqr = struct();
part7_lqr_names = {'A_upright', 'B_updown', 'C_hanging', 'D_downup'};
part7_ang_tol_deg = 12.0;
part7_vel_tol = 1.0;

for i_eq = 1:numel(part7_lqr_names)
    eq_name = part7_lqr_names{i_eq};
    x_eq_i  = part7_eq.(eq_name);
    [A_i, B_i, K_i, P_i, rank_i] = local_lqr_design_matlab(x_eq_i, p, Q_part7_local, R_part7_local);
    basin_level_i = local_lqr_basin_level(P_i, part7_ang_tol_deg, part7_vel_tol);
    part7_local_lqr.(eq_name).x_eq = x_eq_i;
    part7_local_lqr.(eq_name).A = A_i;
    part7_local_lqr.(eq_name).B = B_i;
    part7_local_lqr.(eq_name).K = K_i;
    part7_local_lqr.(eq_name).P = P_i;
    part7_local_lqr.(eq_name).ctrb_rank = rank_i;
    part7_local_lqr.(eq_name).basin_ang_tol_deg = part7_ang_tol_deg;
    part7_local_lqr.(eq_name).basin_vel_tol = part7_vel_tol;
    part7_local_lqr.(eq_name).basin_level = basin_level_i;
    fprintf('  %-10s: controllability rank %d/4, basin level %.4f\n', ...
        eq_name, rank_i, basin_level_i);
end

if EXPORT_PART6_PYTHON_INPUT
    part6_python_input = struct();
    part6_python_input.m1 = p.m1;
    part6_python_input.m2 = p.m2;
    part6_python_input.l1 = p.l1;
    part6_python_input.l2 = p.l2;
    part6_python_input.g  = p.g;
    part6_python_input.r1 = p.r1;
    part6_python_input.r2 = p.r2;
    part6_python_input.I1 = p.I1;
    part6_python_input.I2 = p.I2;
    part6_python_input.alpha = p.alpha;
    part6_python_input.beta  = p.beta;
    part6_python_input.delta = p.delta;
    part6_python_input.B = p.B;
    part6_python_input.th1_eq = th1_eq;
    part6_python_input.th2_eq = th2_eq;
    part6_python_input.x0_sw6 = [-pi/2; 0; 0; 0];
    part6_python_input.Q_lqr = Q_lqr;
    part6_python_input.R_lqr = R_lqr;
    part6_python_input.K_lqr = K_lqr;
    part6_python_input.P_lqr = P_lqr;
    part6_python_input.U_LQR_MAX = U_LQR_MAX;
    part6_python_input.TOL_TH1 = TOL_TH1;
    part6_python_input.TOL_TH2 = TOL_TH2;
    part6_python_input.TOL_VEL = TOL_VEL;
    part6_python_input.V_thresh = V_thresh;
    part6_python_input.c_switch = c_switch;
    part6_python_input.c_roa = c_roa;
    save(PART6_PYTHON_INPUT_FILE, '-struct', 'part6_python_input');
    fprintf('  Exported Python planner input -> %s\n', PART6_PYTHON_INPUT_FILE);
    part7_python_input = part6_python_input;
    part7_python_input.part7_eq = part7_eq;
    part7_python_input.part7_local_lqr = part7_local_lqr;
    part7_python_input.part7_ang_tol_deg = part7_ang_tol_deg;
    part7_python_input.part7_vel_tol = part7_vel_tol;
    save(PART7_PYTHON_INPUT_FILE, '-struct', 'part7_python_input');
    fprintf('  Exported Python Part 7 input -> %s\n', PART7_PYTHON_INPUT_FILE);
end

%% PART 7: Tour Through All Four Equilibria
if RUN_PART7_EQUILIBRIA_TOUR
    fprintf('\n=================================================================\n');
    fprintf('PART 7: EQUILIBRIA TOUR ANIMATION\n');
    fprintf('=================================================================\n');
    fprintf('  Planner backend: Python generalized segment planner\n');
    fprintf('  Python script: %s\n', PART7_PYTHON_SCRIPT);
    fprintf('  Mesh: %d nodes per segment, base horizon %.2f s\n', PART7_PYTHON_NODES, PART7_PYTHON_HORIZON);
    fprintf('  Torque limit: %.1f N*m\n', PART7_PYTHON_U_MAX);
    if PART6_PYTHON_USE_WSL
        fprintf('  Python runtime: WSL (%s, %s)\n', PART6_WSL_DISTRO, PART6_WSL_PYTHON);
    end

    part7_segments = { ...
        struct('start_name', 'C_hanging', 'target_name', 'A_upright', 'target_lqr_name', 'A_upright', 'horizon_scale', 1.0), ...
        struct('start_name', 'A_upright', 'target_name', 'B_updown',  'target_lqr_name', 'B_updown',  'horizon_scale', 1.0), ...
        struct('start_name', 'B_updown',  'target_name', 'D_downup',  'target_lqr_name', 'D_downup',  'horizon_scale', 1.0), ...
        struct('start_name', 'D_downup',  'target_name', 'C_hanging', 'target_lqr_name', 'C_hanging', 'horizon_scale', 1.0) ...
    };

    t7_cells = cell(numel(part7_segments), 1);
    y7_cells = cell(numel(part7_segments), 1);
    u7_cells = cell(numel(part7_segments), 1);
    offset_t = 0.0;
    for i_seg = 1:numel(part7_segments)
        seg = part7_segments{i_seg};
        seg_prefix = sprintf('%s_seg%d', PART7_PYTHON_OUTPUT_PREFIX, i_seg);
        fprintf('\n  Segment %d: %s -> %s\n', i_seg, seg.start_name, seg.target_name);
        if i_seg == 1 && isfile([PART6_PYTHON_OUTPUT_PREFIX, '.mat'])
            fprintf('  Reusing Part 6 collocation result (C_hanging -> A_upright).\n');
            seg_out_file = [PART6_PYTHON_OUTPUT_PREFIX, '.mat'];
        else
            run_python_segment_planner(PART7_PYTHON_SCRIPT, PART7_PYTHON_INPUT_FILE, ...
                seg_prefix, PART7_PYTHON_NODES, PART7_PYTHON_HORIZON * seg.horizon_scale, ...
                PART7_PYTHON_U_MAX, seg.start_name, seg.target_name, seg.target_lqr_name, ...
                PART6_PYTHON_USE_WSL, PART6_WSL_DISTRO, PART6_WSL_PYTHON);
            seg_out_file = [seg_prefix, '.mat'];
            if ~isfile(seg_out_file)
                error('Python Part 7 segment output file not found: %s', seg_out_file);
            end
        end
        seg_out = load(seg_out_file);
        t_seg = double(seg_out.t_sim(:));
        y_seg = force_state_history_shape(seg_out.X_sim);
        u_seg = double(seg_out.u_sim(:));

        seg_title = sprintf('Part 7 Segment %d: %s -> %s', i_seg, seg.start_name, seg.target_name);
        seg_fig_file = fig_file(sprintf('part7_equilibria_tour_seg%d.png', i_seg));
        figure('Name', seg_title, 'Visible', 'off');
        subplot(3,1,1);
        plot(t_seg, rad2deg(wrapToPi(y_seg(:,1))), 'b-', 'LineWidth', 2); hold on;
        plot(t_seg, rad2deg(wrapToPi(y_seg(:,2))), 'r-', 'LineWidth', 2);
        ylabel('Angle (deg)'); title(seg_title);
        legend('\theta_1', '\theta_2'); grid on;
        subplot(3,1,2);
        plot(t_seg, rad2deg(y_seg(:,3)), 'b-', 'LineWidth', 2); hold on;
        plot(t_seg, rad2deg(y_seg(:,4)), 'r-', 'LineWidth', 2);
        ylabel('Angular Velocity (deg/s)');
        legend({'$\dot{\theta}_1$', '$\dot{\theta}_2$'}, 'Interpreter', 'latex'); grid on;
        subplot(3,1,3);
        plot(t_seg, u_seg, 'g-', 'LineWidth', 2);
        xlabel('Time (s)'); ylabel('Torque (N·m)'); grid on;
        saveas(gcf, seg_fig_file);
        fprintf('  Saved -> %s\n', seg_fig_file);
        close(gcf);

        if i_seg > 1
            t_seg = t_seg(2:end);
            y_seg = y_seg(2:end, :);
            u_seg = u_seg(2:end);
        end
        t7_cells{i_seg} = t_seg + offset_t;
        y7_cells{i_seg} = y_seg;
        u7_cells{i_seg} = u_seg;
        offset_t = t7_cells{i_seg}(end);
    end

    t7 = vertcat(t7_cells{:});
    y7 = vertcat(y7_cells{:});
    u7 = vertcat(u7_cells{:});
    [t7, keep7] = sanitize_time_history(t7);
    y7 = y7(keep7, :);
    u7 = u7(keep7);

    figure('Name', 'Part 7: Equilibria Tour');
    subplot(3,1,1);
    plot(t7, rad2deg(wrapToPi(y7(:,1))), 'b-', 'LineWidth', 2); hold on;
    plot(t7, rad2deg(wrapToPi(y7(:,2))), 'r-', 'LineWidth', 2);
    ylabel('Angle (deg)'); title('Part 7: Tour Through All Four Equilibria');
    legend('\theta_1', '\theta_2'); grid on;

    subplot(3,1,2);
    plot(t7, rad2deg(y7(:,3)), 'b-', 'LineWidth', 2); hold on;
    plot(t7, rad2deg(y7(:,4)), 'r-', 'LineWidth', 2);
    ylabel('Angular Velocity (deg/s)');
    legend({'$\dot{\theta}_1$', '$\dot{\theta}_2$'}, 'Interpreter', 'latex'); grid on;

    subplot(3,1,3);
    plot(t7, u7, 'g-', 'LineWidth', 2);
    xlabel('Time (s)'); ylabel('Torque (N*m)');
    legend('Control torque  u'); grid on;

    saveas(gcf, fig_file('part7_equilibria_tour.png'));
    fprintf('  Saved -> %s\n', fig_file('part7_equilibria_tour.png'));

    figure('Name', 'Part 7: Equilibria Tour (Unwrapped)');
    subplot(3,1,1);
    plot(t7, rad2deg(y7(:,1)), 'b-', 'LineWidth', 2); hold on;
    plot(t7, rad2deg(y7(:,2)), 'r-', 'LineWidth', 2);
    ylabel('Angle (deg)'); title('Part 7: Tour Through All Four Equilibria');
    legend('\theta_1', '\theta_2'); grid on;

    subplot(3,1,2);
    plot(t7, rad2deg(y7(:,3)), 'b-', 'LineWidth', 2); hold on;
    plot(t7, rad2deg(y7(:,4)), 'r-', 'LineWidth', 2);
    ylabel('Angular Velocity (deg/s)');
    legend({'$\dot{\theta}_1$', '$\dot{\theta}_2$'}, 'Interpreter', 'latex'); grid on;

    subplot(3,1,3);
    plot(t7, u7, 'g-', 'LineWidth', 2);
    xlabel('Time (s)'); ylabel('Torque (N*m)');
    legend('Control torque  u'); grid on;

    saveas(gcf, fig_file('part7_equilibria_tour_unwrapped.png'));
    fprintf('  Saved -> %s\n', fig_file('part7_equilibria_tour_unwrapped.png'));

    if BUILD_ANIMATIONS
        animate_pendulum(t7, y7, p, anim_file('part7_equilibria_tour_anim'), 'Tour Through All Four Equilibria');
    end
end


fprintf('\n=================================================================\n');
fprintf('ALL SIMULATIONS COMPLETE\n');
fprintf('=================================================================\n');


%% LOCAL FUNCTIONS

function M = M_mat(th2, p)
    c2 = cos(th2);
    M  = [p.alpha + 2*p.beta*c2,  p.delta + p.beta*c2;
          p.delta + p.beta*c2,    p.delta             ];
end

function C = C_mat(th2, dth1, dth2, p)
    s2 = sin(th2);
    C  = [-p.beta*s2*dth2,  -p.beta*s2*(dth1+dth2);
           p.beta*s2*dth1,   0                     ];
end

function G = G_vec(th1, th2, p)
    c12 = cos(th1 + th2);
    G   = [(p.m1*p.r1 + p.m2*p.l1)*p.g*cos(th1) + p.m2*p.g*p.r2*c12;
            p.m2*p.g*p.r2*c12];
end

function xdot = rhs(x, u, p)
    th1  = x(1); th2  = x(2);
    dth1 = x(3); dth2 = x(4);
    qdot  = [dth1; dth2];
    M     = M_mat(th2, p);
    C     = C_mat(th2, dth1, dth2, p);
    G     = G_vec(th1, th2, p);
    qddot = M \ (-C*qdot - G + p.B*u);
    xdot  = [dth1; dth2; qddot(1); qddot(2)];
end

function u = lqr_ctrl(x, K, th1_eq, th2_eq, u_max)
    e = [wrapToPi(x(1) - th1_eq);
         wrapToPi(x(2) - th2_eq);
         x(3); x(4)];
    u = max(-u_max, min(u_max, -K * e));
end

function e = lqr_error(x, th1_eq, th2_eq)
    e = [wrapToPi(x(1) - th1_eq);
         wrapToPi(x(2) - th2_eq);
         x(3); x(4)];
end

function x = lqr_state_from_error(e, th1_eq, th2_eq)
    x = [th1_eq + e(1); th2_eq + e(2); e(3); e(4)];
end

function [A, B, K, P, ctrb_rank] = local_lqr_design_matlab(x_eq, p, Q, R)
    A = numerical_state_jacobian(x_eq, 0, p);
    B = numerical_input_jacobian(x_eq, 0, p);
    ctrb_rank = rank(ctrb(A, B));
    [K, P, ~] = lqr(A, B, Q, R);
end

function A = numerical_state_jacobian(x_eq, u_eq, p)
    n = numel(x_eq);
    eps_x = 1e-6;
    A = zeros(n);
    for i = 1:n
        dx = zeros(n,1);
        dx(i) = eps_x;
        fp = rhs(x_eq + dx, u_eq, p);
        fm = rhs(x_eq - dx, u_eq, p);
        A(:, i) = (fp - fm) / (2 * eps_x);
    end
end

function B = numerical_input_jacobian(x_eq, u_eq, p)
    eps_u = 1e-6;
    fp = rhs(x_eq, u_eq + eps_u, p);
    fm = rhs(x_eq, u_eq - eps_u, p);
    B = (fp - fm) / (2 * eps_u);
end

function c_level = local_lqr_basin_level(P, ang_tol_deg, vel_tol)
    e_bound = [deg2rad(ang_tol_deg); deg2rad(ang_tol_deg); vel_tol; vel_tol];
    c_level = e_bound' * P * e_bound;
end

function E1 = energy_link1(x, p)
    th1  = x(1); th2 = x(2); dth1 = x(3);
    M11  = M_mat(th2, p); M11 = M11(1,1);
    E1   = 0.5*M11*dth1^2 + (p.m1*p.r1 + p.m2*p.l1)*p.g*sin(th1);
end

function u = swingup_ctrl_link1(x, k_sw, k_th2, k_dth2, u_max, EPS, E1_star, p)
    E1  = energy_link1(x, p);
    u_e = k_sw * (E1_star - E1) * tanh(x(3) / EPS);
    u_c = k_th2 * wrapToPi(x(2)) + k_dth2 * x(4);
    u   = max(-u_max, min(u_max, u_e + u_c));
end

function [val, isterminal, direction] = basin_event(~, x, th1_eq, th2_eq, ...
        TOL_TH1, TOL_TH2, TOL_VEL1, TOL_VEL2)
    e1  = abs(wrapToPi(x(1) - th1_eq)) / TOL_TH1;
    e2  = abs(wrapToPi(x(2) - th2_eq)) / TOL_TH2;
    dv1 = abs(x(3)) / TOL_VEL1;
    dv2 = abs(x(4)) / TOL_VEL2;
    val        = max([e1, e2, dv1, dv2]) - 1.0;
    isterminal = 1;
    direction  = -1;
end

function tf = ellipsoid_surface_decreases(c_level, P, sample_dirs, ...
        K, th1_eq, th2_eq, u_max, p)
    if c_level <= 0
        tf = false;
        return;
    end
    tf = true;
    L  = chol(P, 'lower');
    for i = 1:size(sample_dirs, 2)
        z    = sample_dirs(:, i);
        e    = L' \ (sqrt(c_level) * z);
        x    = lqr_state_from_error(e, th1_eq, th2_eq);
        u    = lqr_ctrl(x, K, th1_eq, th2_eq, u_max);
        xdot = rhs(x, u, p);
        vdot = 2 * e' * P * xdot;
        if vdot >= -1e-8
            tf = false;
            return;
        end
    end
end

function [success, final_err_norm] = lqr_basin_trial(x0, K, th1_eq, th2_eq, ...
        u_max, T_final, angle_tol, vel_tol, max_speed, max_dev1, max_dev2, p, opts)
    try
        [~, y] = ode45(@(t,x) rhs(x, lqr_ctrl(x, K, th1_eq, th2_eq, u_max), p), ...
            [0, T_final], x0, opts);
    catch
        success = false;
        final_err_norm = inf;
        return;
    end
    e_final = [wrapToPi(y(end,1) - th1_eq);
               wrapToPi(y(end,2) - th2_eq);
               y(end,3); y(end,4)];
    final_err_norm = norm(e_final);
    err1 = abs(wrapToPi(y(:,1) - th1_eq));
    err2 = abs(wrapToPi(y(:,2) - th2_eq));
    spd1 = abs(y(:,3));
    spd2 = abs(y(:,4));
    bounded    = all(isfinite(y(:))) && max(err1) <= max_dev1 && max(err2) <= max_dev2 ...
                 && max(spd1) <= max_speed && max(spd2) <= max_speed;
    terminal_ok = err1(end) <= angle_tol && err2(end) <= angle_tol ...
                  && spd1(end) <= vel_tol && spd2(end) <= vel_tol;
    success = bounded && terminal_ok;
end

function [r_lo, boundary_known, tested_offsets_deg, tested_success, n_trials] = ...
        lqr_boundary_ray(phi, th1_eq, th2_eq, K, u_max, search_cfg, p, opts)
    dir = [cos(phi); sin(phi); 0; 0];
    r_lo = 0.0;  r_hi = NaN;  r_try = search_cfg.r_start;
    boundary_known = false;
    tested_offsets_deg = zeros(0, 2);
    tested_success = false(0, 1);
    n_trials = 0;

    while true
        x0_try = [th1_eq; th2_eq; 0; 0] + r_try * dir;
        [is_ok, ~] = lqr_basin_trial(x0_try, K, th1_eq, th2_eq, u_max, ...
            search_cfg.t_final, search_cfg.angle_tol, search_cfg.vel_tol, ...
            search_cfg.max_speed, search_cfg.max_dev1, search_cfg.max_dev2, p, opts);
        n_trials = n_trials + 1;
        tested_offsets_deg(end+1, :) = rad2deg([r_try*dir(1), r_try*dir(2)]); %#ok<AGROW>
        tested_success(end+1, 1) = is_ok; %#ok<AGROW>
        if is_ok
            r_lo = r_try;
            if r_try >= search_cfg.r_max, break; end
            r_next = min(search_cfg.r_max, search_cfg.r_growth * r_try);
            if r_next <= r_try + 1e-12, break; end
            r_try = r_next;
        else
            r_hi = r_try;  break;
        end
    end

    if ~isnan(r_hi)
        for j = 1:search_cfg.bisect_iters
            r_mid  = 0.5 * (r_lo + r_hi);
            x0_mid = [th1_eq; th2_eq; 0; 0] + r_mid * dir;
            [is_ok, ~] = lqr_basin_trial(x0_mid, K, th1_eq, th2_eq, u_max, ...
                search_cfg.t_final, search_cfg.angle_tol, search_cfg.vel_tol, ...
                search_cfg.max_speed, search_cfg.max_dev1, search_cfg.max_dev2, p, opts);
            n_trials = n_trials + 1;
            tested_offsets_deg(end+1, :) = rad2deg([r_mid*dir(1), r_mid*dir(2)]); %#ok<AGROW>
            tested_success(end+1, 1) = is_ok; %#ok<AGROW>
            if is_ok, r_lo = r_mid; else, r_hi = r_mid; end
        end
        boundary_known = true;
    end
end

function roa_progress(mode_or_delta, total_dirs)
    % roa_progress('reset', n_dirs)  — initialise before the search loop
    % roa_progress(delta_solves)     — tick one completed direction (also used as DataQueue callback)
    % roa_progress('finish')         — print the final completed line
    if ischar(mode_or_delta)
        switch mode_or_delta
            case 'reset'
                ps = struct('total', total_dirs, 'count', 0, 'solves', 0);
                setappdata(0, 'roa_ps', ps);
                fprintf('    Part 4 boundary search:   0.0%% [%s] solves=0', repmat('-', 1, 50));
            case 'finish'
                if ~isappdata(0, 'roa_ps'), fprintf('\n'); return; end
                ps = getappdata(0, 'roa_ps');
                fprintf('\r    Part 4 boundary search: 100.0%% [%s] solves=%d\n', repmat('#', 1, 50), ps.solves);
                rmappdata(0, 'roa_ps');
        end
        return;
    end
    if ~isappdata(0, 'roa_ps'), return; end
    ps = getappdata(0, 'roa_ps');
    ps.count  = ps.count + 1;
    ps.solves = ps.solves + mode_or_delta;
    setappdata(0, 'roa_ps', ps);
    filled = round(50 * ps.count / ps.total);
    fprintf('\r    Part 4 boundary search: %5.1f%% [%-50s] solves=%d', ...
        100 * ps.count / ps.total, repmat('#', 1, filled), ps.solves);
end

function animate_pendulum(t, y, p, filename, title_str)
    fps    = 30;
    dt_out = 1 / fps;
    t_out  = t(1) : dt_out : t(end);

    th1 = interp1(t, y(:,1), t_out);
    th2 = interp1(t, y(:,2), t_out);

    x1 =  p.l1 * cos(th1);
    y1 =  p.l1 * sin(th1);
    x2 = x1 + p.l2 * cos(th1 + th2);
    y2 = y1 + p.l2 * sin(th1 + th2);

    L   = p.l1 + p.l2;
    lim = L * 1.15;

    fig = figure('Visible', 'off', 'Position', [100 100 560 560],'color','w');
    v   = VideoWriter(filename, 'MPEG-4');
    v.FrameRate = fps;
    v.Quality   = 85;
    open(v);

    nFrames = length(t_out);
    for k = 1 : nFrames
        fprintf('  Rendering: [%-50s] %3d%%\r', ...
            repmat('#', 1, round(50*k/nFrames)), round(100*k/nFrames));
        clf;
        hold on;  axis equal;
        xlim([-lim, lim]);  ylim([-lim, lim]);
        plot([-lim, lim], [0, 0], 'k--', 'Color', [0.7 0.7 0.7]);
        plot([0, 0], [-lim, lim], 'k--', 'Color', [0.7 0.7 0.7]);
        plot([0, x1(k)],     [0, y1(k)],     'b-', 'LineWidth', 3);
        plot([x1(k), x2(k)], [y1(k), y2(k)], 'r-', 'LineWidth', 3);
        plot(0,     0,     'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
        plot(x1(k), y1(k), 'bo', 'MarkerSize',  8, 'MarkerFaceColor', 'b');
        plot(x2(k), y2(k), 'ro', 'MarkerSize',  6, 'MarkerFaceColor', 'r');
        xlabel('x (m)');  ylabel('y (m)');
        title(sprintf('%s   t = %.2f s', title_str, t_out(k)));
        grid on;
        writeVideo(v, getframe(fig));
    end

    fprintf('\n');
    close(v);
    close(fig);
    fprintf('  Animation saved -> %s.mp4\n', filename);
end

function run_python_segment_planner(script_file, input_file, output_prefix, nodes, horizon, u_max, ...
        start_name, target_name, target_lqr_name, use_wsl, wsl_distro, wsl_python)
    script_path = resolve_local_path(script_file);
    input_path = resolve_local_path(input_file);
    output_path = resolve_local_path(output_prefix);
    if ~isfile(script_path)
        error('Python Part 7 segment script not found: %s', script_path);
    end

    if use_wsl
        script_wsl = windows_to_wsl_path(script_path);
        input_wsl = windows_to_wsl_path(input_path);
        output_wsl = windows_to_wsl_path(output_path);
        cmd_inner = sprintf(['%s -u "%s" --input "%s" --output-prefix "%s" --nodes %d ' ...
            '--horizon %.8g --u-max %.8g --start-name "%s" --target-name "%s" --target-lqr-name "%s"'], ...
            wsl_python, script_wsl, input_wsl, output_wsl, nodes, horizon, u_max, ...
            start_name, target_name, target_lqr_name);
        cmd = sprintf('wsl -d %s bash -lc "%s"', wsl_distro, escape_for_bash_double_quotes(cmd_inner));
        fprintf('  Launching Python segment planner via WSL with live console output...\n');
    else
        cmd = sprintf(['python -u "%s" --input "%s" --output-prefix "%s" --nodes %d ' ...
            '--horizon %.8g --u-max %.8g --start-name "%s" --target-name "%s" --target-lqr-name "%s"'], ...
            script_path, input_path, output_path, nodes, horizon, u_max, ...
            start_name, target_name, target_lqr_name);
        fprintf('  Launching Python segment planner via system() with live console output...\n');
    end

    fprintf('  Python progress will stream below.\n');
    [status, cmdout] = system(cmd, '-echo');
    if ~isempty(cmdout)
        fprintf('%s', cmdout);
    end
    if status ~= 0
        error('Python Part 7 segment planner failed with exit code %d.', status);
    end
end

function Y = force_state_history_shape(X)
    X = double(X);
    if size(X, 2) == 4
        Y = X;
    elseif size(X, 1) == 4
        Y = X';
    else
        error('Unexpected state-history shape: expected Nx4 or 4xN, got %dx%d.', size(X,1), size(X,2));
    end
end

function [t_clean, keep] = sanitize_time_history(t)
    t = double(t(:));
    finite_mask = isfinite(t);
    keep = finite_mask;
    idx = find(finite_mask);
    if isempty(idx)
        error('Time history contains no finite entries.');
    end
    t_valid = t(idx);
    dt = [true; diff(t_valid) > 0];
    keep(idx(~dt)) = false;
    t_clean = t(keep);
end

function p_wsl = windows_to_wsl_path(p_win)
    p_win = strrep(p_win, '\', '/');
    if length(p_win) >= 2 && p_win(2) == ':'
        drive = lower(p_win(1));
        rest = p_win(3:end);
        if ~isempty(rest) && rest(1) ~= '/'
            rest = ['/', rest];
        end
        p_wsl = ['/mnt/', drive, rest];
    else
        p_wsl = p_win;
    end
end

function p_abs = resolve_local_path(p_in)
    p_abs = char(string(p_in));
    if ~is_absolute_path(p_abs)
        p_abs = fullfile(pwd, p_abs);
    end
end

function tf = is_absolute_path(p)
    tf = ~isempty(regexp(p, '^[A-Za-z]:[\\/]|^\\\\|^/', 'once'));
end

function ensure_dir(d)
    if ~exist(d, 'dir')
        mkdir(d);
    end
end

function s = escape_for_bash_double_quotes(s)
    s = strrep(s, '\', '\\');
    s = strrep(s, '"', '\"');
end
