"""
part6_direct_collocation.py

Drake-based direct collocation planner for Part 6 of the two-link pendulum
project. This script is designed to be launched by MATLAB after exporting
the exact project parameters into part6_python_input.mat.

Outputs:
  <prefix>.mat   - optimized state/control trajectory and simulated rollout
  <prefix>.csv   - node-wise optimized trajectory
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.io import loadmat, savemat

from pydrake.all import (
    MathematicalProgram,
    SnoptSolver,
    Solve,
)
from pydrake.math import cos as drake_cos
from pydrake.math import sin as drake_sin

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DATA_HANDOFF_DIR = PROJECT_ROOT / "data" / "handoff"


@dataclass
class PendulumConfig:
    m1: float = 1.0
    m2: float = 1.5
    l1: float = 0.5
    l2: float = 1.0
    g: float = 9.81
    r1: float = 0.25
    r2: float = 0.5
    I1: float = 0.020833333333333332
    I2: float = 0.125
    alpha: float = 0.9583333333333334
    beta: float = 0.375
    delta: float = 0.5
    th1_eq: float = np.pi / 2.0
    th2_eq: float = 0.0
    x0_sw6: np.ndarray = field(default_factory=lambda: np.array([-np.pi / 2.0, 0.0, 0.0, 0.0], dtype=float))
    K_lqr: np.ndarray = field(default_factory=lambda: np.zeros((1, 4), dtype=float))
    P_lqr: np.ndarray = field(default_factory=lambda: np.eye(4, dtype=float))
    U_LQR_MAX: float = 80.0
    TOL_TH1: float = np.deg2rad(15.0)
    TOL_TH2: float = np.deg2rad(15.0)
    TOL_VEL: float = 1.5
    c_switch: float = 1.0


def matstruct_to_dict(obj):
    if hasattr(obj, "_fieldnames"):
        return {name: matstruct_to_dict(getattr(obj, name)) for name in obj._fieldnames}
    if isinstance(obj, np.ndarray):
        return np.asarray(obj, dtype=float)
    if isinstance(obj, (float, int, np.floating, np.integer)):
        return float(obj)
    return obj


def _scalar(data, key: str, default: float) -> float:
    if key not in data:
        return default
    return float(np.asarray(data[key]).squeeze())


def _array(data, key: str, default: np.ndarray) -> np.ndarray:
    if key not in data:
        return default.copy()
    return np.asarray(data[key], dtype=float).squeeze()


def load_matlab_input(path: Path) -> PendulumConfig:
    data = loadmat(path, squeeze_me=True)
    cfg = PendulumConfig()
    cfg.m1 = _scalar(data, "m1", cfg.m1)
    cfg.m2 = _scalar(data, "m2", cfg.m2)
    cfg.l1 = _scalar(data, "l1", cfg.l1)
    cfg.l2 = _scalar(data, "l2", cfg.l2)
    cfg.g = _scalar(data, "g", cfg.g)
    cfg.r1 = _scalar(data, "r1", cfg.r1)
    cfg.r2 = _scalar(data, "r2", cfg.r2)
    cfg.I1 = _scalar(data, "I1", cfg.I1)
    cfg.I2 = _scalar(data, "I2", cfg.I2)
    cfg.alpha = _scalar(data, "alpha", cfg.alpha)
    cfg.beta = _scalar(data, "beta", cfg.beta)
    cfg.delta = _scalar(data, "delta", cfg.delta)
    cfg.th1_eq = _scalar(data, "th1_eq", cfg.th1_eq)
    cfg.th2_eq = _scalar(data, "th2_eq", cfg.th2_eq)
    cfg.x0_sw6 = _array(data, "x0_sw6", cfg.x0_sw6)
    cfg.K_lqr = np.atleast_2d(_array(data, "K_lqr", cfg.K_lqr))
    cfg.P_lqr = np.atleast_2d(_array(data, "P_lqr", cfg.P_lqr))
    cfg.U_LQR_MAX = _scalar(data, "U_LQR_MAX", cfg.U_LQR_MAX)
    cfg.TOL_TH1 = _scalar(data, "TOL_TH1", cfg.TOL_TH1)
    cfg.TOL_TH2 = _scalar(data, "TOL_TH2", cfg.TOL_TH2)
    cfg.TOL_VEL = _scalar(data, "TOL_VEL", cfg.TOL_VEL)
    cfg.c_switch = _scalar(data, "c_switch", cfg.c_switch)
    return cfg


def wrap_angle(a):
    return (a + np.pi) % (2.0 * np.pi) - np.pi


def canonicalize_state(x: np.ndarray) -> np.ndarray:
    xc = np.asarray(x, dtype=float).copy()
    xc[0] = wrap_angle(xc[0])
    xc[1] = wrap_angle(xc[1])
    return xc


def wrap_goal_near_start(x_start: np.ndarray, x_goal: np.ndarray) -> np.ndarray:
    x_goal_adj = np.asarray(x_goal, dtype=float).copy()
    x_start = np.asarray(x_start, dtype=float)
    for idx in [0, 1]:
        while x_goal_adj[idx] - x_start[idx] > np.pi:
            x_goal_adj[idx] -= 2.0 * np.pi
        while x_goal_adj[idx] - x_start[idx] < -np.pi:
            x_goal_adj[idx] += 2.0 * np.pi
    return x_goal_adj


def M_mat(th2: float, cfg: PendulumConfig) -> np.ndarray:
    c2 = drake_cos(th2)
    return np.array([
        [cfg.alpha + 2.0 * cfg.beta * c2, cfg.delta + cfg.beta * c2],
        [cfg.delta + cfg.beta * c2, cfg.delta],
    ], dtype=object)


def C_mat(th2: float, dth1: float, dth2: float, cfg: PendulumConfig) -> np.ndarray:
    s2 = drake_sin(th2)
    return np.array([
        [-cfg.beta * s2 * dth2, -cfg.beta * s2 * (dth1 + dth2)],
        [cfg.beta * s2 * dth1, 0.0],
    ], dtype=object)


def G_vec(th1: float, th2: float, cfg: PendulumConfig) -> np.ndarray:
    c12 = drake_cos(th1 + th2)
    return np.array([
        (cfg.m1 * cfg.r1 + cfg.m2 * cfg.l1) * cfg.g * drake_cos(th1) + cfg.m2 * cfg.g * cfg.r2 * c12,
        cfg.m2 * cfg.g * cfg.r2 * c12,
    ], dtype=object)


def solve_2x2(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    a11 = A[0, 0]
    a12 = A[0, 1]
    a21 = A[1, 0]
    a22 = A[1, 1]
    b1 = b[0]
    b2 = b[1]
    det = a11 * a22 - a12 * a21
    x1 = (a22 * b1 - a12 * b2) / det
    x2 = (-a21 * b1 + a11 * b2) / det
    return np.array([x1, x2], dtype=object)


def rhs(x: np.ndarray, u: float, cfg: PendulumConfig) -> np.ndarray:
    th1, th2, dth1, dth2 = x
    qdot = np.array([dth1, dth2], dtype=object)
    forcing = -C_mat(th2, dth1, dth2, cfg) @ qdot - G_vec(th1, th2, cfg) + np.array([u, 0.0], dtype=object)
    qddot = solve_2x2(M_mat(th2, cfg), forcing)
    out = np.array([dth1, dth2, qddot[0], qddot[1]], dtype=object)
    try:
        return np.asarray(out, dtype=float)
    except Exception:
        return out


def rhs_numeric(x: np.ndarray, u: float, cfg: PendulumConfig) -> np.ndarray:
    return np.asarray(rhs(np.asarray(x, dtype=float), float(u), cfg), dtype=float)


def lqr_error(x: np.ndarray, cfg: PendulumConfig) -> np.ndarray:
    return np.array([wrap_angle(x[0] - cfg.th1_eq), wrap_angle(x[1] - cfg.th2_eq), x[2], x[3]])


def local_lqr_error(x: np.ndarray, x_eq: np.ndarray) -> np.ndarray:
    return np.array([wrap_angle(x[0] - x_eq[0]), wrap_angle(x[1] - x_eq[1]), x[2] - x_eq[2], x[3] - x_eq[3]], dtype=float)


def u_lqr(x: np.ndarray, cfg: PendulumConfig) -> float:
    u = float(np.asarray(-cfg.K_lqr @ lqr_error(x, cfg)).squeeze())
    return float(np.clip(u, -cfg.U_LQR_MAX, cfg.U_LQR_MAX))


def tip_height(x: np.ndarray, cfg: PendulumConfig) -> float:
    return cfg.l1 * np.sin(x[0]) + cfg.l2 * np.sin(x[0] + x[1])


def make_target_pack(x_eq: np.ndarray, K: np.ndarray, P: np.ndarray, ang_tol_deg: float, vel_tol: float,
                     basin_level: float, u_lqr_max: float, basin_mode: str = "ellipsoid_or_box"):
    return {
        "x_eq": np.asarray(x_eq, dtype=float).reshape(-1),
        "K": np.asarray(K, dtype=float).reshape(1, -1),
        "P": np.asarray(P, dtype=float),
        "ang_tol_deg": float(ang_tol_deg),
        "vel_tol": float(vel_tol),
        "basin_level": float(basin_level),
        "u_lqr_max": float(u_lqr_max),
        "basin_mode": str(basin_mode),
    }


def load_part7_aux(path: Path):
    raw = loadmat(path, squeeze_me=True, struct_as_record=False)
    eqs = matstruct_to_dict(raw["part7_eq"])
    local_lqr = matstruct_to_dict(raw["part7_local_lqr"])
    eqs = {k: np.asarray(v, dtype=float).reshape(-1) for k, v in eqs.items()}
    for key, value in local_lqr.items():
        value["x_eq"] = np.asarray(value["x_eq"], dtype=float).reshape(-1)
        value["K"] = np.asarray(value["K"], dtype=float).reshape(1, -1)
        value["P"] = np.asarray(value["P"], dtype=float)
        value["basin_ang_tol_deg"] = float(value["basin_ang_tol_deg"])
        value["basin_vel_tol"] = float(value["basin_vel_tol"])
        value["basin_level"] = float(value["basin_level"])
    if "A_upright" in local_lqr:
        local_lqr["A_upright"]["x_eq"] = np.array([
            float(np.asarray(raw["th1_eq"]).squeeze()),
            float(np.asarray(raw["th2_eq"]).squeeze()),
            0.0,
            0.0,
        ])
        local_lqr["A_upright"]["K"] = np.asarray(raw["K_lqr"], dtype=float).reshape(1, -1)
        local_lqr["A_upright"]["P"] = np.asarray(raw["P_lqr"], dtype=float)
        local_lqr["A_upright"]["basin_level"] = float(np.asarray(raw["c_switch"]).squeeze())
        local_lqr["A_upright"]["basin_ang_tol_deg"] = float(np.rad2deg(np.asarray(raw["TOL_TH1"]).squeeze()))
        local_lqr["A_upright"]["basin_vel_tol"] = float(np.asarray(raw["TOL_VEL"]).squeeze())
    return eqs, local_lqr


def tracking_error(x: np.ndarray, x_nom: np.ndarray) -> np.ndarray:
    return np.array([
        wrap_angle(x[0] - x_nom[0]),
        wrap_angle(x[1] - x_nom[1]),
        x[2] - x_nom[2],
        x[3] - x_nom[3],
    ], dtype=float)


def linearize_numeric(x: np.ndarray, u: float, cfg: PendulumConfig, eps_x: float = 1e-6, eps_u: float = 1e-6):
    x = np.asarray(x, dtype=float)
    A = np.zeros((4, 4))
    for i in range(4):
        dx = np.zeros(4)
        dx[i] = eps_x
        fp = rhs_numeric(x + dx, u, cfg)
        fm = rhs_numeric(x - dx, u, cfg)
        A[:, i] = (fp - fm) / (2.0 * eps_x)
    B = ((rhs_numeric(x, u + eps_u, cfg) - rhs_numeric(x, u - eps_u, cfg)) / (2.0 * eps_u)).reshape(-1, 1)
    return A, B


def compute_tvlqr_gains(X_nodes: np.ndarray, U_nodes: np.ndarray, T: float, cfg: PendulumConfig,
                        Q: np.ndarray | None = None, R: np.ndarray | None = None, Qf: np.ndarray | None = None):
    N = len(U_nodes)
    h = T / (N - 1)
    Q = np.diag([80.0, 80.0, 10.0, 10.0]) if Q is None else Q
    R = np.array([[0.02]]) if R is None else R
    Qf = np.diag([350.0, 350.0, 35.0, 35.0]) if Qf is None else Qf

    K_nodes = np.zeros((N, 1, 4))
    P = Qf.copy()
    for k in range(N - 1, -1, -1):
        A, B = linearize_numeric(X_nodes[k], U_nodes[k], cfg)
        Ad = np.eye(4) + h * A
        Bd = h * B
        S = R + Bd.T @ P @ Bd
        K = np.linalg.solve(S, Bd.T @ P @ Ad)
        K_nodes[k, :, :] = K
        P = Q + Ad.T @ P @ (Ad - Bd @ K)
    return K_nodes


def make_nominal_trajectory(X_nodes: np.ndarray, U_nodes: np.ndarray, T: float, cfg: PendulumConfig):
    t_nodes = np.linspace(0.0, T, len(U_nodes))
    X_nom = np.asarray(X_nodes, dtype=float).copy()
    X_nom[:, 0] = np.unwrap(X_nom[:, 0])
    X_nom[:, 1] = np.unwrap(X_nom[:, 1])
    F_nodes = np.vstack([rhs_numeric(X_nodes[k], U_nodes[k], cfg) for k in range(len(U_nodes))])
    K_nodes = compute_tvlqr_gains(X_nodes, U_nodes, T, cfg)

    def segment_index(t: float) -> int:
        return int(np.clip(np.searchsorted(t_nodes, t, side="right") - 1, 0, len(t_nodes) - 2))

    def x_nom(t: float) -> np.ndarray:
        if t <= t_nodes[0]:
            return X_nom[0].copy()
        if t >= t_nodes[-1]:
            return X_nom[-1].copy()
        k = segment_index(t)
        h = t_nodes[k + 1] - t_nodes[k]
        s = (t - t_nodes[k]) / h
        h00 = 2 * s**3 - 3 * s**2 + 1
        h10 = s**3 - 2 * s**2 + s
        h01 = -2 * s**3 + 3 * s**2
        h11 = s**3 - s**2
        x = (
            h00 * X_nom[k]
            + h10 * h * F_nodes[k]
            + h01 * X_nom[k + 1]
            + h11 * h * F_nodes[k + 1]
        )
        return x

    def u_nom(t: float) -> float:
        return float(np.interp(t, t_nodes, U_nodes))

    def k_nom(t: float) -> np.ndarray:
        if t <= t_nodes[0]:
            return K_nodes[0, 0, :]
        if t >= t_nodes[-1]:
            return K_nodes[-1, 0, :]
        k = segment_index(t)
        s = (t - t_nodes[k]) / (t_nodes[k + 1] - t_nodes[k])
        return (1.0 - s) * K_nodes[k, 0, :] + s * K_nodes[k + 1, 0, :]

    return t_nodes, x_nom, u_nom, k_nom


def seed_controls(name: str, N: int, u_max: float) -> np.ndarray:
    s = np.linspace(0.0, 1.0, N)
    if name == "zero":
        return np.zeros(N)
    if name == "sine":
        return 0.8 * u_max * np.sin(2.0 * np.pi * 1.2 * s)
    if name == "sine_fast":
        return 0.9 * u_max * np.sin(2.0 * np.pi * 2.0 * s)
    if name == "bangbang":
        return u_max * np.piecewise(
            s,
            [s < 0.22, (s >= 0.22) & (s < 0.52), (s >= 0.52) & (s < 0.78), s >= 0.78],
            [0.95, -1.0, 0.7, -0.2],
        )
    if name == "bangbang_rev":
        return -seed_controls("bangbang", N, u_max)
    if name == "biased_sine":
        return np.clip(seed_controls("sine", N, u_max) + 0.2 * u_max, -u_max, u_max)
    raise ValueError(name)


def rollout_seed(U: np.ndarray, T: float, cfg: PendulumConfig):
    N = len(U)
    t_nodes = np.linspace(0.0, T, N)

    def u_of_t(t: float) -> float:
        return float(np.interp(t, t_nodes, U))

    sol = solve_ivp(lambda t, x: rhs(x, u_of_t(t), cfg), (0.0, T), cfg.x0_sw6, t_eval=t_nodes, rtol=1e-6, atol=1e-8)
    return sol.t, sol.y.T


def rollout_seed_segment(x_start: np.ndarray, U: np.ndarray, T: float, cfg: PendulumConfig):
    N = len(U)
    t_nodes = np.linspace(0.0, T, N)

    def u_of_t(t: float) -> float:
        return float(np.interp(t, t_nodes, U))

    sol = solve_ivp(lambda t, x: rhs(x, u_of_t(t), cfg), (0.0, T), np.asarray(x_start, dtype=float), t_eval=t_nodes, rtol=1e-6, atol=1e-8)
    return sol.t, sol.y.T


def choose_seed(N: int, T: float, u_max: float, cfg: PendulumConfig):
    candidates = ["zero", "sine_fast", "sine", "bangbang", "bangbang_rev", "biased_sine"]
    best = None
    best_score = np.inf
    best_data = None
    for name in candidates:
        U = seed_controls(name, N, u_max)
        _, X = rollout_seed(U, T, cfg)
        eN = lqr_error(X[-1], cfg)
        VN = float(eN.T @ cfg.P_lqr @ eN)
        height_cost = (cfg.l1 + cfg.l2 - tip_height(X[-1], cfg)) ** 2
        score = VN + 50.0 * height_cost
        print(f"  Seed {name:12s} score={score:12.3f}  terminal_V={VN:10.3f}  tip_h={tip_height(X[-1], cfg):8.3f}")
        if score < best_score:
            best_score = score
            best = name
            best_data = (X, U)
    print(f"  Best seed: {best}  (score={best_score:.3f})")
    return best, best_data[0], best_data[1]


def choose_seed_segment(x_start: np.ndarray, x_goal: np.ndarray, N: int, T: float, u_max: float, cfg: PendulumConfig, target_pack: dict):
    candidates = ["zero", "sine_fast", "sine", "bangbang", "bangbang_rev", "biased_sine"]
    best = None
    best_score = np.inf
    best_data = None
    goal_tip = tip_height(x_goal, cfg)
    for name in candidates:
        U = seed_controls(name, N, u_max)
        _, X = rollout_seed_segment(x_start, U, T, cfg)
        eN = local_lqr_error(X[-1], target_pack["x_eq"])
        VN = float(eN.T @ target_pack["P"] @ eN)
        height_cost = (goal_tip - tip_height(X[-1], cfg)) ** 2
        score = VN + 25.0 * height_cost
        print(f"  Seed {name:12s} score={score:12.3f}  terminal_V={VN:10.3f}  tip_h={tip_height(X[-1], cfg):8.3f}")
        if score < best_score:
            best_score = score
            best = name
            best_data = (X, U)
    print(f"  Best seed: {best}  (score={best_score:.3f})")
    return best, best_data[0], best_data[1]


def build_program(N: int, T: float, u_max: float, cfg: PendulumConfig):
    prog = MathematicalProgram()
    X = prog.NewContinuousVariables(N, 4, "x")
    U = prog.NewContinuousVariables(N, 1, "u")
    h = T / (N - 1)

    prog.AddBoundingBoxConstraint(cfg.x0_sw6, cfg.x0_sw6, X[0, :])
    prog.AddBoundingBoxConstraint(-u_max, u_max, U)
    prog.AddBoundingBoxConstraint(-2.0 * np.pi, 2.0 * np.pi, X[:, 0:2])
    prog.AddBoundingBoxConstraint(-12.0, 12.0, X[:, 2:4])

    prog.AddBoundingBoxConstraint(cfg.th1_eq - np.deg2rad(25.0), cfg.th1_eq + np.deg2rad(25.0), X[-1, 0])
    prog.AddBoundingBoxConstraint(-np.deg2rad(35.0), np.deg2rad(35.0), X[-1, 1])
    prog.AddBoundingBoxConstraint(-3.0, 3.0, X[-1, 2:4])

    for k in range(N - 1):
        xk = X[k, :]
        xkp1 = X[k + 1, :]
        uk = U[k, 0]
        ukp1 = U[k + 1, 0]

        def defect_fn(vars_, cfg=cfg, h=h):
            xk_ = vars_[0:4]
            xkp1_ = vars_[4:8]
            uk_ = vars_[8]
            ukp1_ = vars_[9]
            fk = rhs(xk_, uk_, cfg)
            fkp1 = rhs(xkp1_, ukp1_, cfg)
            xmid = 0.5 * (xk_ + xkp1_) + (h / 8.0) * (fk - fkp1)
            umid = 0.5 * (uk_ + ukp1_)
            fmid = rhs(xmid, umid, cfg)
            return xkp1_ - xk_ - (h / 6.0) * (fk + 4.0 * fmid + fkp1)

        vars_k = np.hstack([xk, xkp1, uk, ukp1])
        prog.AddConstraint(defect_fn, lb=np.zeros(4), ub=np.zeros(4), vars=vars_k)

    for k in range(N - 1):
        prog.AddQuadraticCost(1e-3 * h * (U[k, 0] ** 2 + U[k + 1, 0] ** 2))
        prog.AddQuadraticCost(5e-3 * (U[k + 1, 0] - U[k, 0]) ** 2)

    for k in range(N):
        xk = X[k, :]
        ek = np.array([
            xk[0] - cfg.th1_eq,
            xk[1] - cfg.th2_eq,
            xk[2],
            xk[3],
        ])
        prog.AddQuadraticCost(1e-2 * ek.dot(ek))

    eN = np.array([X[-1, 0] - cfg.th1_eq, X[-1, 1] - cfg.th2_eq, X[-1, 2], X[-1, 3]])
    prog.AddQuadraticCost(200.0 * eN[0] ** 2 + 120.0 * eN[1] ** 2 + 20.0 * eN[2] ** 2 + 20.0 * eN[3] ** 2)
    return prog, X, U


def build_program_segment(x_start: np.ndarray, x_goal: np.ndarray, N: int, T: float, u_max: float, cfg: PendulumConfig,
                          ang_tol_deg: float, vel_tol: float):
    prog = MathematicalProgram()
    X = prog.NewContinuousVariables(N, 4, "x")
    U = prog.NewContinuousVariables(N, 1, "u")
    h = T / (N - 1)
    x_goal_adj = wrap_goal_near_start(x_start, x_goal)

    prog.AddBoundingBoxConstraint(np.asarray(x_start, dtype=float), np.asarray(x_start, dtype=float), X[0, :])
    prog.AddBoundingBoxConstraint(-u_max, u_max, U)
    prog.AddBoundingBoxConstraint(-2.0 * np.pi, 2.0 * np.pi, X[:, 0:2])
    prog.AddBoundingBoxConstraint(-12.0, 12.0, X[:, 2:4])

    ang_tol = np.deg2rad(ang_tol_deg)
    prog.AddBoundingBoxConstraint(x_goal_adj[0] - ang_tol, x_goal_adj[0] + ang_tol, X[-1, 0])
    prog.AddBoundingBoxConstraint(x_goal_adj[1] - ang_tol, x_goal_adj[1] + ang_tol, X[-1, 1])
    prog.AddBoundingBoxConstraint(-vel_tol, vel_tol, X[-1, 2:4])

    for k in range(N - 1):
        xk = X[k, :]
        xkp1 = X[k + 1, :]
        uk = U[k, 0]
        ukp1 = U[k + 1, 0]

        def defect_fn(vars_, cfg=cfg, h=h):
            xk_ = vars_[0:4]
            xkp1_ = vars_[4:8]
            uk_ = vars_[8]
            ukp1_ = vars_[9]
            fk = rhs(xk_, uk_, cfg)
            fkp1 = rhs(xkp1_, ukp1_, cfg)
            xmid = 0.5 * (xk_ + xkp1_) + (h / 8.0) * (fk - fkp1)
            umid = 0.5 * (uk_ + ukp1_)
            fmid = rhs(xmid, umid, cfg)
            return xkp1_ - xk_ - (h / 6.0) * (fk + 4.0 * fmid + fkp1)

        vars_k = np.hstack([xk, xkp1, uk, ukp1])
        prog.AddConstraint(defect_fn, lb=np.zeros(4), ub=np.zeros(4), vars=vars_k)

    for k in range(N - 1):
        prog.AddQuadraticCost(1e-3 * h * (U[k, 0] ** 2 + U[k + 1, 0] ** 2))
        prog.AddQuadraticCost(5e-3 * (U[k + 1, 0] - U[k, 0]) ** 2)

    for k in range(N):
        xk = X[k, :]
        ek = np.array([xk[0] - x_goal_adj[0], xk[1] - x_goal_adj[1], xk[2] - x_goal_adj[2], xk[3] - x_goal_adj[3]])
        prog.AddQuadraticCost(1e-2 * ek.dot(ek))

    eN = np.array([X[-1, 0] - x_goal_adj[0], X[-1, 1] - x_goal_adj[1], X[-1, 2] - x_goal_adj[2], X[-1, 3] - x_goal_adj[3]])
    prog.AddQuadraticCost(200.0 * eN[0] ** 2 + 120.0 * eN[1] ** 2 + 20.0 * eN[2] ** 2 + 20.0 * eN[3] ** 2)
    return prog, X, U, x_goal_adj


def solve_collocation(N: int, T: float, u_max: float, cfg: PendulumConfig):
    _, X_seed, U_seed = choose_seed(N, T, u_max, cfg)
    prog, X, U = build_program(N, T, u_max, cfg)

    prog.SetInitialGuess(X, X_seed)
    prog.SetInitialGuess(U[:, 0], U_seed)

    solver = SnoptSolver()
    if solver.available():
        result = solver.Solve(prog)
    else:
        print("  SNOPT unavailable, falling back to generic Solve()")
        result = Solve(prog)

    X_opt = result.GetSolution(X)
    U_opt = result.GetSolution(U).reshape(-1)
    return X_opt, U_opt, result


def solve_collocation_segment(x_start: np.ndarray, target_pack: dict, N: int, T: float, u_max: float, cfg: PendulumConfig):
    x_start = canonicalize_state(x_start)
    x_goal = canonicalize_state(target_pack["x_eq"])
    _, X_seed, U_seed = choose_seed_segment(x_start, x_goal, N, T, u_max, cfg, target_pack)
    prog, X, U, x_goal_adj = build_program_segment(
        x_start, x_goal, N, T, u_max, cfg,
        ang_tol_deg=float(target_pack["ang_tol_deg"]),
        vel_tol=float(target_pack["vel_tol"]),
    )

    X_guess = np.linspace(x_start, x_goal_adj, N)
    X_guess[0, :] = x_start
    X_guess[-1, :] = x_goal_adj
    X_guess[:, 0:2] = np.clip(X_guess[:, 0:2], -2.0 * np.pi, 2.0 * np.pi)
    X_guess[:, 2:4] = np.clip(X_guess[:, 2:4], -12.0, 12.0)
    U_guess = np.clip(U_seed, -u_max, u_max)
    prog.SetInitialGuess(X, X_guess)
    prog.SetInitialGuess(U[:, 0], U_guess)

    solver = SnoptSolver()
    if solver.available():
        result = solver.Solve(prog)
    else:
        print("  SNOPT unavailable, falling back to generic Solve()")
        result = Solve(prog)

    X_opt = result.GetSolution(X)
    U_opt = result.GetSolution(U).reshape(-1)
    return X_opt, U_opt, result


def simulate_open_loop_and_lqr(X: np.ndarray, U: np.ndarray, T: float, cfg: PendulumConfig, u_track_max: float):
    _, x_nom, u_nom, k_nom = make_nominal_trajectory(X, U, T, cfg)

    def tracked_u(t: float, x: np.ndarray) -> float:
        xref = x_nom(t)
        uff = u_nom(t)
        K = k_nom(t)
        e = tracking_error(x, xref)
        return float(np.clip(uff - float(K @ e), -u_track_max, u_track_max))

    switched = {"flag": False, "time": np.nan}

    def event_basin(t: float, x: np.ndarray) -> float:
        e = lqr_error(x, cfg)
        box_val = max(abs(e[0]) / cfg.TOL_TH1, abs(e[1]) / cfg.TOL_TH2, abs(e[2]) / cfg.TOL_VEL, abs(e[3]) / cfg.TOL_VEL) - 1.0
        ell_val = float(e.T @ cfg.P_lqr @ e - cfg.c_switch)
        return min(box_val, ell_val)

    event_basin.terminal = True
    event_basin.direction = -1

    sol_ol = solve_ivp(
        lambda t, x: rhs_numeric(x, tracked_u(t, x), cfg),
        (0.0, T),
        cfg.x0_sw6,
        events=event_basin,
        dense_output=True,
        max_step=min(0.01, T / 400.0),
        rtol=1e-7,
        atol=1e-9,
    )
    if sol_ol.t_events[0].size > 0:
        switched["flag"] = True
        switched["time"] = float(sol_ol.t_events[0][0])
        x_sw = sol_ol.y_events[0][0]
        sol_lqr = solve_ivp(
            lambda t, x: rhs_numeric(x, u_lqr(x, cfg), cfg),
            (switched["time"], T + 8.0),
            x_sw,
            dense_output=True,
            max_step=0.01,
            rtol=1e-7,
            atol=1e-9,
        )
        t_hist = np.concatenate([sol_ol.t, sol_lqr.t[1:]])
        x_hist = np.column_stack([sol_ol.y, sol_lqr.y[:, 1:]])
    else:
        t_hist = sol_ol.t
        x_hist = sol_ol.y

    u_hist = np.zeros_like(t_hist)
    for i, t in enumerate(t_hist):
        if switched["flag"] and t >= switched["time"]:
            u_hist[i] = u_lqr(x_hist[:, i], cfg)
        else:
            u_hist[i] = tracked_u(min(t, T), x_hist[:, i])

    return {"t": t_hist, "x": x_hist, "u": u_hist, "switched": switched["flag"], "t_switch": switched["time"]}


def simulate_open_loop_to_target_basin(x_start: np.ndarray, X: np.ndarray, U: np.ndarray, T: float,
                                       cfg: PendulumConfig, target_pack: dict, u_max: float,
                                       extra_lqr_time: float = 3.0):
    x_start = np.asarray(x_start, dtype=float)
    X = np.asarray(X, dtype=float)
    x_eq = np.asarray(target_pack["x_eq"], dtype=float)
    K = np.asarray(target_pack["K"], dtype=float).reshape(1, -1)
    P = np.asarray(target_pack["P"], dtype=float)
    ang_tol = np.deg2rad(float(target_pack["ang_tol_deg"]))
    vel_tol = float(target_pack["vel_tol"])
    c_level = float(target_pack["basin_level"])
    u_lqr_max = float(target_pack.get("u_lqr_max", cfg.U_LQR_MAX))
    basin_mode = str(target_pack.get("basin_mode", "ellipsoid_or_box"))
    _, x_nom, u_nom, k_nom = make_nominal_trajectory(X, U, T, cfg)

    def tracked_u(t: float, x: np.ndarray) -> float:
        xref = x_nom(t)
        uff = u_nom(t)
        Ktrk = k_nom(t)
        e = tracking_error(x, xref)
        return float(np.clip(uff - float(Ktrk @ e), -u_max, u_max))

    def local_ctrl(x: np.ndarray) -> float:
        e = local_lqr_error(x, x_eq)
        return float(np.clip(float(np.asarray(-K @ e).squeeze()), -u_lqr_max, u_lqr_max))

    switched = {"flag": False, "time": np.nan}

    def event_basin(t: float, x: np.ndarray) -> float:
        e = local_lqr_error(x, x_eq)
        box_val = max(abs(e[0]) / ang_tol, abs(e[1]) / ang_tol, abs(e[2]) / vel_tol, abs(e[3]) / vel_tol) - 1.0
        ell_val = float(e.T @ P @ e - c_level)
        if basin_mode == "box_only":
            return box_val
        if basin_mode == "ellipsoid_only":
            return ell_val
        return min(box_val, ell_val)

    event_basin.terminal = True
    event_basin.direction = -1

    sol_ol = solve_ivp(
        lambda t, x: rhs_numeric(x, tracked_u(t, x), cfg),
        (0.0, T),
        x_start,
        events=event_basin,
        dense_output=True,
        max_step=min(0.01, T / 400.0),
        rtol=1e-7,
        atol=1e-9,
    )
    if sol_ol.t_events[0].size > 0:
        switched["flag"] = True
        switched["time"] = float(sol_ol.t_events[0][0])
        x_sw = sol_ol.y_events[0][0]
        sol_lqr = solve_ivp(
            lambda t, x: rhs_numeric(x, local_ctrl(x), cfg),
            (switched["time"], T + extra_lqr_time),
            x_sw,
            dense_output=True,
            max_step=0.01,
            rtol=1e-7,
            atol=1e-9,
        )
        t_hist = np.concatenate([sol_ol.t, sol_lqr.t[1:]])
        x_hist = np.column_stack([sol_ol.y, sol_lqr.y[:, 1:]])
    else:
        t_hist = sol_ol.t
        x_hist = sol_ol.y

    u_hist = np.zeros_like(t_hist)
    for i, t in enumerate(t_hist):
        if switched["flag"] and t >= switched["time"]:
            u_hist[i] = local_ctrl(x_hist[:, i])
        else:
            u_hist[i] = tracked_u(min(t, T), x_hist[:, i])

    return {"t": t_hist, "x": x_hist, "u": u_hist, "switched": switched["flag"], "t_switch": switched["time"]}


def save_outputs(prefix: Path, t_nodes: np.ndarray, X: np.ndarray, U: np.ndarray, sim, result, cfg: PendulumConfig):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    csv_path = prefix.with_suffix(".csv")
    mat_path = prefix.with_suffix(".mat")

    np.savetxt(csv_path, np.column_stack([t_nodes, X, U]), delimiter=",", header="t,th1,th2,dth1,dth2,u", comments="")
    savemat(mat_path, {
        "t_nodes": t_nodes,
        "X_opt": X,
        "U_opt": U,
        "t_sim": sim["t"],
        "X_sim": sim["x"],
        "u_sim": sim["u"],
        "success": bool(result.is_success()),
        "objective": float(result.get_optimal_cost()),
        "message": str(result.get_solution_result()),
        "switched_to_lqr": bool(sim["switched"]),
        "t_switch": float(sim["t_switch"]) if np.isfinite(sim["t_switch"]) else np.nan,
    })
    print(f"Saved -> {csv_path}")
    print(f"Saved -> {mat_path}")


def save_segment_outputs(prefix: Path, t_nodes: np.ndarray, X: np.ndarray, U: np.ndarray, sim, result,
                         x_start: np.ndarray, target_pack: dict, start_name: str, target_name: str):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    csv_path = prefix.with_suffix(".csv")
    mat_path = prefix.with_suffix(".mat")

    np.savetxt(csv_path, np.column_stack([t_nodes, X, U]), delimiter=",", header="t,th1,th2,dth1,dth2,u", comments="")
    savemat(mat_path, {
        "t_nodes": t_nodes,
        "X_opt": X,
        "U_opt": U,
        "t_sim": sim["t"],
        "X_sim": sim["x"],
        "u_sim": sim["u"],
        "success": bool(result.is_success()),
        "objective": float(result.get_optimal_cost()),
        "message": str(result.get_solution_result()),
        "switched_to_lqr": bool(sim["switched"]),
        "t_switch": float(sim["t_switch"]) if np.isfinite(sim["t_switch"]) else np.nan,
        "x_start": np.asarray(x_start, dtype=float),
        "x_target": np.asarray(target_pack["x_eq"], dtype=float),
        "start_name": start_name,
        "target_name": target_name,
    })
    print(f"Saved -> {csv_path}")
    print(f"Saved -> {mat_path}")


def run_planner(input_path_str=str(DATA_HANDOFF_DIR / "part6_python_input.mat"),
                output_prefix_str=str(DATA_HANDOFF_DIR / "part6_collocation_output"),
                nodes=31, horizon=6.0, u_max=100.0):
    cfg = load_matlab_input(Path(input_path_str))
    print("=" * 72)
    print("PYTHON PART 6 DRAKE DIRECT COLLOCATION")
    print("=" * 72)
    print(f"Input file:   {input_path_str}")
    print(f"Nodes:        {nodes}")
    print(f"Horizon:      {horizon:.2f} s")
    print(f"Torque bound: {u_max:.1f} N*m")
    print(f"c_switch:     {cfg.c_switch:.4f}")

    t_nodes = np.linspace(0.0, horizon, nodes)
    X_opt, U_opt, result = solve_collocation(nodes, horizon, u_max, cfg)

    eN = lqr_error(X_opt[-1], cfg)
    V_N = float(eN.T @ cfg.P_lqr @ eN)
    print(f"Optimization success: {result.is_success()}")
    print(f"Solver result:        {result.get_solution_result()}")
    print(f"Optimal cost:         {result.get_optimal_cost():.3f}")
    print(f"Terminal V(e):        {V_N:.3f}")
    print(f"Terminal state:       {np.round(X_opt[-1], 4)}")

    sim = simulate_open_loop_and_lqr(X_opt, U_opt, horizon, cfg, u_max)
    if sim["switched"]:
        print(f"LQR handoff reached at t = {float(sim['t_switch']):.3f} s")
    else:
        print("LQR handoff not reached during open-loop horizon")

    save_outputs(Path(output_prefix_str), t_nodes, X_opt, U_opt, sim, result, cfg)


def run_generalized_segment(input_path_str=str(DATA_HANDOFF_DIR / "part7_python_input.mat"),
                            output_prefix_str=str(DATA_HANDOFF_DIR / "part7_segment_output"),
                            nodes=31, horizon=4.5, u_max=100.0,
                            start_name="C_hanging", target_name="A_upright", target_lqr_name="A_upright"):
    input_path = Path(input_path_str)
    cfg = load_matlab_input(input_path)
    eqs, local_lqr = load_part7_aux(input_path)
    x_start = canonicalize_state(eqs[start_name])
    lqr_src = local_lqr[target_lqr_name]
    basin_mode = "ellipsoid_or_box" if target_lqr_name == "A_upright" else "box_only"
    target_pack = make_target_pack(
        lqr_src["x_eq"],
        lqr_src["K"],
        lqr_src["P"],
        lqr_src["basin_ang_tol_deg"],
        lqr_src["basin_vel_tol"],
        lqr_src["basin_level"],
        cfg.U_LQR_MAX,
        basin_mode=basin_mode,
    )

    print("=" * 72)
    print("PYTHON PART 7 GENERALIZED SEGMENT")
    print("=" * 72)
    print(f"Input file:   {input_path_str}")
    print(f"Start eq:     {start_name}")
    print(f"Target eq:    {target_name}")
    print(f"Target LQR:   {target_lqr_name}")
    print(f"Nodes:        {nodes}")
    print(f"Horizon:      {horizon:.2f} s")
    print(f"Torque bound: {u_max:.1f} N*m")

    t_nodes = np.linspace(0.0, horizon, nodes)
    X_opt, U_opt, result = solve_collocation_segment(x_start, target_pack, nodes, horizon, u_max, cfg)
    eN = local_lqr_error(X_opt[-1], target_pack["x_eq"])
    V_N = float(eN.T @ target_pack["P"] @ eN)
    print(f"Optimization success: {result.is_success()}")
    print(f"Solver result:        {result.get_solution_result()}")
    print(f"Optimal cost:         {result.get_optimal_cost():.3f}")
    print(f"Terminal V(e):        {V_N:.3f}")
    print(f"Terminal state:       {np.round(X_opt[-1], 4)}")

    sim = simulate_open_loop_to_target_basin(x_start, X_opt, U_opt, horizon, cfg, target_pack, u_max)
    if sim["switched"]:
        print(f"LQR handoff reached at t = {float(sim['t_switch']):.3f} s")
    else:
        x_sim = np.asarray(sim["x"])
        x_final = x_sim[:, -1] if x_sim.ndim == 2 and x_sim.shape[0] == 4 else x_sim[-1]
        print(f"LQR handoff not reached; final executed state = {np.round(x_final, 4)}")

    save_segment_outputs(Path(output_prefix_str), t_nodes, X_opt, U_opt, sim, result, x_start, target_pack, start_name, target_name)


def main():
    parser = argparse.ArgumentParser(description="Drake direct collocation planner")
    parser.add_argument("--input", default=str(DATA_HANDOFF_DIR / "part6_python_input.mat"))
    parser.add_argument("--output-prefix", default=str(DATA_HANDOFF_DIR / "part6_collocation_output"))
    parser.add_argument("--nodes", type=int, default=31)
    parser.add_argument("--horizon", type=float, default=6.0)
    parser.add_argument("--u-max", type=float, default=100.0)
    parser.add_argument("--start-name", default=None)
    parser.add_argument("--target-name", default=None)
    parser.add_argument("--target-lqr-name", default=None)
    args = parser.parse_args()
    if args.start_name or args.target_name or args.target_lqr_name:
        run_generalized_segment(
            args.input,
            args.output_prefix,
            args.nodes,
            args.horizon,
            args.u_max,
            args.start_name or "C_hanging",
            args.target_name or "A_upright",
            args.target_lqr_name or (args.target_name or "A_upright"),
        )
    else:
        run_planner(args.input, args.output_prefix, args.nodes, args.horizon, args.u_max)


if __name__ == "__main__":
    main()
elif "input_path" in globals() or "output_prefix" in globals():
    start_name = globals().get("start_name", None)
    target_name = globals().get("target_name", None)
    target_lqr_name = globals().get("target_lqr_name", None)
    if start_name or target_name or target_lqr_name:
        run_generalized_segment(
            str(globals().get("input_path", str(DATA_HANDOFF_DIR / "part7_python_input.mat"))),
            str(globals().get("output_prefix", str(DATA_HANDOFF_DIR / "part7_segment_output"))),
            int(globals().get("nodes", 31)),
            float(globals().get("horizon", 6.0)),
            float(globals().get("u_max", 100.0)),
            str(start_name or "C_hanging"),
            str(target_name or "A_upright"),
            str(target_lqr_name or (target_name or "A_upright")),
        )
    else:
        run_planner(
            str(globals().get("input_path", str(DATA_HANDOFF_DIR / "part6_python_input.mat"))),
            str(globals().get("output_prefix", str(DATA_HANDOFF_DIR / "part6_collocation_output"))),
            int(globals().get("nodes", 31)),
            float(globals().get("horizon", 6.0)),
            float(globals().get("u_max", 100.0)),
        )
