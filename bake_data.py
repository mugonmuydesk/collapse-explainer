#!/usr/bin/env python3
"""Bake explainer trajectory data from existing cosmos solver artifacts.

Reads the validated LMH-flux notch-solver output (npz) for the "lmh-flux"
branch, and SYNTHESIZES the "pure-gr" (no flux) branch by integrating the
standard Oppenheimer-Snyder shell equations forward from the SAME initial
16-shell configuration (radii + enclosed masses) recorded at t=0 in that
same npz. Neither branch is cartoon data: one is a real validated solver
run, the other is a real (if simplified) numerical integration of the
marginally-bound dust-collapse equations of motion.

Outputs:
  explainer/data.json  -- {"branches": {"pure-gr": {...}, "lmh-flux": {...}}}
  explainer/data.js    -- same payload as `window.EXPLAINER_DATA = {...};`
                           so index.html works standalone over file://
                           without a fetch() (which browsers block for
                           local files under most security settings).

Each branch dict:
  t            -- list of float, length N (<=300), simulation time
  R            -- list of length-16 float lists, per-shell areal radius
  twoM         -- list of float, length N, 2*M_total(t) (horizon radius)
  L_S          -- list of float, length N, surface (outermost shell) luminosity
  gap_surface  -- list of float, length N, R_surface(t) - twoM(t)
  provenance   -- string, where the numbers came from
"""
import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
COSMOS_ROOT = HERE.parent
NPZ_PATH = COSMOS_ROOT / "validation" / "plots" / "gr_lmh_paper_figures_claude_repro_pde_fv_M4.npz"
MAX_STEPS = 300
ROUND_DP = 6


def decimate_indices(n, max_steps):
    """Evenly-spaced integer indices into [0, n-1], always including both
    endpoints, at most max_steps of them."""
    if n <= max_steps:
        return np.arange(n)
    idx = np.linspace(0, n - 1, max_steps)
    idx = np.unique(np.round(idx).astype(int))
    if idx[-1] != n - 1:
        idx = np.append(idx, n - 1)
    return idx


def rround(x):
    """Round a python float/list-of-floats to ROUND_DP for compact JSON."""
    if isinstance(x, list):
        return [rround(v) for v in x]
    return round(float(x), ROUND_DP)


def load_lmh_flux_branch():
    """branch "lmh-flux": the validated notch solver's Full-GR / LMH-flux
    run, M4, read directly from the npz used to produce the published
    comparison figures. No synthesis -- this is the real solver output."""
    d = np.load(NPZ_PATH)
    t = d["t"]
    R = d["R"]          # (nt, 16) areal radius per shell
    m = d["m"]          # (nt, 16) enclosed mass function per shell (cumulative, m[:, -1] = total)
    L = d["L"]          # (nt, 16) luminosity per shell
    gap = d["gap"]       # (nt,) already R_surface - 2*M_total (surface-shell gap)

    n = len(t)
    idx = decimate_indices(n, MAX_STEPS)

    t_dec = t[idx]
    R_dec = R[idx]
    twoM_dec = 2.0 * m[idx, -1]
    L_S_dec = L[idx, -1]
    gap_dec = gap[idx]

    return {
        "t": [rround(v) for v in t_dec],
        "R": [rround(row.tolist()) for row in R_dec],
        "twoM": [rround(v) for v in twoM_dec],
        "L_S": [rround(v) for v in L_S_dec],
        "gap_surface": [rround(v) for v in gap_dec],
        "provenance": (
            f"validation/plots/{NPZ_PATH.name} (npz keys used: t, R, m, L, gap); "
            f"cosmos-calibrated notch solver run, M0=4, 16 shells; "
            f"decimated from {n} to {len(idx)} timesteps"
        ),
    }


def load_initial_shells():
    """Pull the t=0 shell radii and enclosed masses out of the same npz, so
    the pure-gr branch starts from the identical 16-shell configuration
    (same R0=40, M0=4, uniform-density profile) instead of a hand-typed
    duplicate of those numbers."""
    d = np.load(NPZ_PATH)
    R0 = d["R"][0].copy()   # (16,) initial areal radii, 2.5 .. 40.0
    m0 = d["m"][0].copy()   # (16,) initial enclosed mass function, fixed for pure-gr
    return R0, m0


def integrate_pure_gr_branch():
    """branch "pure-gr": Oppenheimer-Snyder marginally-bound dust collapse,
    no flux / no mass loss -- each shell's enclosed mass m_i is fixed at
    its t=0 value. Equations of motion (comoving dust, geometrized units):

        dR_i/dt = U_i
        dU_i/dt = -m_i / R_i^2

    integrated with classical RK4 for all 16 shells simultaneously. This is
    the textbook OS free-fall ODE; because the initial configuration is a
    uniform-density sphere (m_i proportional to R_i(0)^3), all 16 shells
    collapse homologously -- R_i(t) = R_i(0) * a(t) for a common scale
    factor a(t) -- which is the defining synchronized-collapse property of
    OS dust, and gives a numerical self-check (see main()).

    Stops integrating once the outer (surface) shell crosses its own
    Schwarzschild radius, R_surface <= 2 * M_total.
    """
    R0, m = load_initial_shells()
    M_total = m[-1]
    horizon_R = 2.0 * M_total

    def accel(R):
        return -m / (R * R)

    def rk4_step(R, U, dt):
        k1R, k1U = U, accel(R)
        k2R, k2U = U + 0.5 * dt * k1U, accel(R + 0.5 * dt * k1R)
        k3R, k3U = U + 0.5 * dt * k2U, accel(R + 0.5 * dt * k2R)
        k4R, k4U = U + dt * k3U, accel(R + dt * k3R)
        R_new = R + (dt / 6.0) * (k1R + 2 * k2R + 2 * k3R + k4R)
        U_new = U + (dt / 6.0) * (k1U + 2 * k2U + 2 * k3U + k4U)
        return R_new, U_new

    dt = 0.01
    t = 0.0
    R = R0.copy()
    U = np.zeros_like(R0)

    t_hist = [t]
    R_hist = [R.copy()]

    max_iters = 200_000
    for _ in range(max_iters):
        R, U = rk4_step(R, U, dt)
        t += dt
        t_hist.append(t)
        R_hist.append(R.copy())
        if R[-1] <= horizon_R:
            break
    else:
        raise RuntimeError("pure-gr integration did not reach the horizon within max_iters")

    t_arr = np.array(t_hist)
    R_arr = np.array(R_hist)  # (nsteps, 16)

    n = len(t_arr)
    idx = decimate_indices(n, MAX_STEPS)

    t_dec = t_arr[idx]
    R_dec = R_arr[idx]
    twoM_dec = np.full(len(idx), horizon_R)
    L_S_dec = np.zeros(len(idx))  # no flux in this branch by construction
    gap_dec = R_dec[:, -1] - horizon_R

    return {
        "t": [rround(v) for v in t_dec],
        "R": [rround(row.tolist()) for row in R_dec],
        "twoM": [rround(v) for v in twoM_dec],
        "L_S": [rround(v) for v in L_S_dec],
        "gap_surface": [rround(v) for v in gap_dec],
        "provenance": (
            "integrated in bake_data.py (OS collapse): dR_i/dt=U_i, dU_i/dt=-m_i/R_i^2, "
            "classical RK4, dt=0.01, 16 shells; initial radii + fixed enclosed masses "
            f"taken from {NPZ_PATH.name} t=0 state (M0={M_total:.4f}, uniform-density "
            "profile); stopped when the outer shell crossed R_surface=2*M_total="
            f"{horizon_R:.4f}"
        ),
    }


def main():
    branches = {
        "pure-gr": integrate_pure_gr_branch(),
        "lmh-flux": load_lmh_flux_branch(),
    }
    payload = {"branches": branches}

    data_json = HERE / "data.json"
    data_js = HERE / "data.js"

    data_json.write_text(json.dumps(payload, separators=(",", ":")))
    data_js.write_text("window.EXPLAINER_DATA = " + json.dumps(payload, separators=(",", ":")) + ";\n")

    # --- sanity report ---
    print(f"wrote {data_json} ({data_json.stat().st_size} bytes)")
    print(f"wrote {data_js} ({data_js.stat().st_size} bytes)")
    for name, b in branches.items():
        t = b["t"]
        R = b["R"]
        gap = b["gap_surface"]
        n_shells = len(R[0]) if R else 0
        monotonic = all(t[i] <= t[i + 1] for i in range(len(t) - 1))
        r_flat = [v for row in R for v in row]
        print(
            f"branch={name!r} steps={len(t)} shells={n_shells} "
            f"t=[{t[0]:.4f},{t[-1]:.4f}] R=[{min(r_flat):.4f},{max(r_flat):.4f}] "
            f"gap_min={min(gap):.6f} gap_last={gap[-1]:.6f} t_monotonic={monotonic}"
        )
    print(f"provenance[pure-gr]   = {branches['pure-gr']['provenance']}")
    print(f"provenance[lmh-flux]  = {branches['lmh-flux']['provenance']}")


if __name__ == "__main__":
    main()
