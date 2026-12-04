#!/usr/bin/env python3
"""
Binary mixed-gas (CH4 + C2H6) clathrate hydrate coexistence phase diagram
with sI / sII structural competition (liquid water region).

Implements the 3-component (Water + CH4 + C2H6) theory in coexistence2.md:
  - Multicomponent van der Waals--Platteeuw (vdWP) theory in (f_1, f_2) space
  - Kihara-LJD cage free energies (ljd.ljd.fvalue2)
  - 2-component Peng--Robinson EOS with convex-hull VLE loop removal
  - Exact isothermal sI & sII single-phase domains, sI+sII tie-lines,
    3-phase dissociation ridges (L_w + H + V), 4-phase transition points
    (L_w + sI + sII + V), and 3D (r_1, r_2, T) / (z_2, r, T) mountain plots.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import brentq

from coexistence1 import (
    ATM_TO_PA,
    METHANE_PP72,
    SI_PP72,
    GuestParams,
    StructureParams,
    delta_mu_beta_L,
)
from ljd.ljd import fvalue2
import vdwp.physconst as pc


# Ethane 1-shell Kihara parameters tuned to match pure C2H6 P_diss(273.15 K) = 0.488 MPa
# and Subramanian et al. (2000) / Ballard & Sloan (2000) CH4+C2H6 sI->sII->sI transition.
ETHANE_SII = GuestParams(
    name="C2H6",
    a=0.5651,
    sigma=3.3400,
    eps_k=179.62,
    Tc=305.32,
    Pc=4.872e6,
    omega=0.0995,
)

# Structure II (CS2) reference parameters (Parrish & Prausnitz, 1972)
SII_PP72 = StructureParams(
    name="sII",
    vdwp_key="CS2",
    nw=136.0,
    cage_counts={12: 16.0, 16: 8.0},
    radii={12: 3.91, 16: 4.73},
    nmemb={12: 20, 16: 28},
    dmu0=0.8838,        # kJ/mol
    dh0_ice=0.808,      # kJ/mol
    dh_fus=6.008,       # kJ/mol
    dV_beta_L=5.0,      # cm^3/mol
    a_cp=-38.12e-3,     # kJ/(mol K)
    b_cp=0.141e-3,      # kJ/(mol K^2)
)


@dataclass
class FluidCurve:
    """Stable equilibrium fluid-phase fugacity locus C_F(T, P) in (f_1, f_2)."""

    y2: np.ndarray        # Guest-2 mole fractions along the stable fluid envelope
    f1: np.ndarray        # Component-1 fugacity [Pa]
    f2: np.ndarray        # Component-2 fugacity [Pa]
    theta: np.ndarray     # Polar angle atan2(f2, f1) in [0, pi/2] (monotone increasing)
    radius: np.ndarray    # Polar radius sqrt(f1^2 + f2^2) [Pa]
    has_vle: bool         # Whether a hydrocarbon V+L_HC tie-line clipped a loop

    def fugacity_at_y2(self, y2: float) -> Tuple[float, float]:
        """
        Return equilibrium fluid fugacities (f1, f2) [Pa] at overall fluid mole fraction y2.
        Inside a hydrocarbon V + L_HC two-phase gap, endpoints share equal fugacities
        so linear interpolation along the hull yields the constant tie-line fugacity.
        """
        order = np.argsort(self.y2)
        ys = self.y2[order]
        f1s = self.f1[order]
        f2s = self.f2[order]
        return float(np.interp(y2, ys, f1s)), float(np.interp(y2, ys, f2s))

    def s_max(self, theta: np.ndarray) -> np.ndarray:
        """Interpolate fluid-boundary polar radius s_F(theta) [Pa]."""
        return np.interp(theta, self.theta, self.radius)


@dataclass
class RidgePoint:
    """Point on a 3-phase dissociation ridge (L_w + H_alpha + V)."""

    y2_gas: float
    T_diss: float
    structure: str
    f1_Pa: float
    f2_Pa: float
    r1: float
    r2: float

    @property
    def r_tot(self) -> float:
        return self.r1 + self.r2

    @property
    def z2_hyd(self) -> float:
        return self.r2 / self.r_tot if self.r_tot > 0 else 0.0


@dataclass
class QuadruplePoint:
    """4-phase invariant point (L_w + sI + sII + V) at fixed P."""

    label: str
    y2_gas: float
    T: float
    f1_Pa: float
    f2_Pa: float
    r1_sI: float
    r2_sI: float
    r1_sII: float
    r2_sII: float


def pr_eos_mixture_fugacity(
    T: float,
    P_Pa: float,
    y: Sequence[float],
    guests: Sequence[GuestParams],
    k12: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    2-component Peng--Robinson EOS fugacities f = (f1, f2) [Pa],
    choosing the real root with the lowest residual Gibbs free energy.
    """
    R_J = pc.NkB * 1000.0
    y_arr = np.asarray(y, dtype=float)
    Tc = np.array([g.Tc for g in guests], dtype=float)
    Pc = np.array([g.Pc for g in guests], dtype=float)
    omega = np.array([g.omega for g in guests], dtype=float)

    kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
    alpha = (1.0 + kappa * (1.0 - np.sqrt(T / Tc))) ** 2
    ai = 0.45724 * (R_J * Tc) ** 2 / Pc * alpha
    bi = 0.07780 * R_J * Tc / Pc

    kmat = np.array([[0.0, k12], [k12, 0.0]])
    aij = np.sqrt(np.outer(ai, ai)) * (1.0 - kmat)
    a_m = float(y_arr @ aij @ y_arr)
    b_m = float(y_arr @ bi)

    A = a_m * P_Pa / (R_J * T) ** 2
    B = b_m * P_Pa / (R_J * T)

    roots = np.roots(
        [1.0, -(1.0 - B), A - 3.0 * B**2 - 2.0 * B, -(A * B - B**2 - B**3)]
    )
    real_roots = sorted(
        [float(r.real) for r in roots if abs(r.imag) < 1e-9 and r.real > B]
    )
    if not real_roots:
        raise RuntimeError(f"PR-EOS found no valid root at T={T}, P={P_Pa}, y={y}")

    sqrt2 = np.sqrt(2.0)
    sum_ay = aij @ y_arr
    best = None
    for Z in real_roots:
        ln_phi = (
            (bi / b_m) * (Z - 1.0)
            - np.log(Z - B)
            - (A / (2.0 * sqrt2 * B))
            * (2.0 * sum_ay / a_m - bi / b_m)
            * np.log((Z + (1.0 + sqrt2) * B) / (Z + (1.0 - sqrt2) * B))
        )
        g_res = float(y_arr @ ln_phi)
        if best is None or g_res < best[0]:
            best = (g_res, Z, np.exp(ln_phi))

    _, Z_best, phi_best = best
    return phi_best * y_arr * P_Pa, phi_best, Z_best


def _lower_convex_hull_indices(xs: np.ndarray, ys: np.ndarray) -> List[int]:
    """Andrew's monotone chain for the lower convex hull of sorted (xs, ys)."""
    hull: List[int] = []
    for i in range(len(xs)):
        while len(hull) >= 2:
            i1, i2 = hull[-2], hull[-1]
            cross = (xs[i2] - xs[i1]) * (ys[i] - ys[i1]) - (ys[i2] - ys[i1]) * (
                xs[i] - xs[i1]
            )
            if cross <= 0.0:
                hull.pop()
            else:
                break
        hull.append(i)
    return hull


def compute_fluid_curve(
    T: float,
    P_Pa: float,
    guests: Sequence[GuestParams],
    use_eos: bool = True,
    n_pts: int = 240,
) -> FluidCurve:
    """
    Compute the thermodynamically stable fluid-phase fugacity locus C_F(T, P).
    If hydrocarbon V + L_HC phase splitting occurs, the lower convex hull of
    molar Gibbs energy removes the unstable loop cleanly.
    """
    # Dense sampling near y2=0 and y2=1 plus uniform interior
    u = np.linspace(0.0, 1.0, n_pts)
    y2_grid = np.unique(
        np.concatenate([
            np.array([0.0]),
            np.geomspace(1e-5, 0.05, 35),
            u,
            1.0 - np.geomspace(1e-5, 0.05, 35),
            np.array([1.0]),
        ])
    )
    f1 = np.zeros_like(y2_grid)
    f2 = np.zeros_like(y2_grid)
    g_m = np.zeros_like(y2_grid)

    for i, y2 in enumerate(y2_grid):
        y1 = 1.0 - y2
        if use_eos:
            f_vec, _, _ = pr_eos_mixture_fugacity(T, P_Pa, [y1, y2], guests)
        else:
            f_vec = np.array([y1 * P_Pa, y2 * P_Pa])
        f1[i], f2[i] = f_vec[0], f_vec[1]
        # Molar Gibbs energy (dimensionless, relative to 1 Pa ideal gas)
        g_val = 0.0
        if y1 > 0.0:
            g_val += y1 * np.log(f1[i])
        if y2 > 0.0:
            g_val += y2 * np.log(f2[i])
        g_m[i] = g_val

    hull_idx = _lower_convex_hull_indices(y2_grid, g_m)
    has_vle = len(hull_idx) < len(y2_grid) - 2

    y2_s = y2_grid[hull_idx]
    f1_s = f1[hull_idx]
    f2_s = f2[hull_idx]
    theta = np.arctan2(f2_s, f1_s)
    radius = np.hypot(f1_s, f2_s)

    # Ensure strictly non-decreasing theta for interpolation
    order = np.argsort(theta)
    theta = theta[order]
    radius = radius[order]
    y2_s = y2_s[order]
    f1_s = f1_s[order]
    f2_s = f2_s[order]

    return FluidCurve(
        y2=y2_s, f1=f1_s, f2=f2_s, theta=theta, radius=radius, has_vle=has_vle
    )


class HydrateSystem:
    """Precomputed Langmuir constants and reference Delta mu_w for sI and sII at (T, P)."""

    def __init__(
        self,
        T: float,
        P_Pa: float,
        guests: Sequence[GuestParams],
        structures: Sequence[StructureParams],
    ) -> None:
        self.T = T
        self.P_Pa = P_Pa
        self.guests = list(guests)
        self.structures = {s.name: s for s in structures}
        self.RT = pc.NkB * T
        self.beta = 1.0 / self.RT

        # Precompute Langmuir constants C[struct][cage][guest_idx] in Pa^-1
        self.C: Dict[str, Dict[int, np.ndarray]] = {}
        self.dmu_bL: Dict[str, float] = {}
        for s in structures:
            self.dmu_bL[s.name] = delta_mu_beta_L(T, P_Pa, s)
            self.C[s.name] = {}
            for cage in s.cage_counts:
                c_vec = []
                for g in guests:
                    fc = fvalue2(
                        s.radii[cage],
                        s.nmemb[cage],
                        g.sigma,
                        g.eps_k * pc.NkB,
                        self.beta,
                        a=g.a,
                    )
                    # C_ik = (1 / (k_B T)) * exp(-beta * f_c) [Pa^-1]
                    c_vec.append(np.exp(-self.beta * fc) / (pc.kB * T))
                self.C[s.name][cage] = np.array(c_vec, dtype=float)

    def phi_w(self, sname: str, f1: np.ndarray, f2: np.ndarray) -> np.ndarray:
        """
        Compute Phi^alpha = mu_w^alpha - mu_w^L [kJ/mol] (vectorized over f1, f2 [Pa]).
        Phi <= 0 means hydrate is stable against liquid water.
        """
        s = self.structures[sname]
        dmu_H = np.zeros_like(np.asarray(f1, dtype=float))
        for cage, count in s.cage_counts.items():
            alpha = count / s.nw
            C1, C2 = self.C[sname][cage]
            dmu_H -= self.RT * alpha * np.log(1.0 + C1 * f1 + C2 * f2)
        return self.dmu_bL[sname] + dmu_H

    def composition(
        self, sname: str, f1: np.ndarray, f2: np.ndarray
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Compute hydrate composition (r1, r2) = (N_1/N_w, N_2/N_w) at (f1, f2) [Pa]."""
        s = self.structures[sname]
        f1_a = np.asarray(f1, dtype=float)
        f2_a = np.asarray(f2, dtype=float)
        r1 = np.zeros_like(f1_a)
        r2 = np.zeros_like(f2_a)
        for cage, count in s.cage_counts.items():
            alpha = count / s.nw
            C1, C2 = self.C[sname][cage]
            t1 = C1 * f1_a
            t2 = C2 * f2_a
            denom = 1.0 + t1 + t2
            r1 += alpha * (t1 / denom)
            r2 += alpha * (t2 / denom)
        return r1, r2

    def solve_s_water_rich(self, sname: str, theta: float) -> float:
        """Solve Phi^alpha(s cos(theta), s sin(theta)) = 0 for s > 0 [Pa]."""
        ct, st = np.cos(theta), np.sin(theta)

        def res(s: float) -> float:
            return float(self.phi_w(sname, s * ct, s * st))

        s_hi = 1.0e5
        while res(s_hi) > 0.0:
            s_hi *= 4.0
            if s_hi > 1e12:
                return float("inf")
        return float(brentq(res, 0.0, s_hi, xtol=1e-6, rtol=1e-11))


def compute_three_phase_ridge(
    P_Pa: float,
    guests: Sequence[GuestParams] = (METHANE_PP72, ETHANE_SII),
    structures: Sequence[StructureParams] = (SI_PP72, SII_PP72),
    use_eos: bool = True,
    n_y: int = 120,
) -> Tuple[Dict[str, List[RidgePoint]], List[QuadruplePoint]]:
    """
    Compute the 3-phase dissociation ridges (L_w + H_alpha + V) across y2 in [0, 1]
    for both sI and sII, and locate all 4-phase (L_w + sI + sII + V) transition points.
    """
    y2_grid = np.unique(
        np.concatenate([
            np.array([0.0]),
            np.geomspace(1e-4, 0.05, 35),
            np.linspace(0.05, 1.0, n_y),
        ])
    )

    fc_cache: Dict[float, FluidCurve] = {}

    def get_fluid_f(T: float, y2: float) -> Tuple[float, float]:
        if not use_eos:
            return (1.0 - y2) * P_Pa, y2 * P_Pa
        # Cache fluid curve by rounded temperature (1e-4 K) to speed up repeated y2 calls
        key = round(T, 4)
        if key not in fc_cache:
            fc_cache[key] = compute_fluid_curve(T, P_Pa, guests, use_eos=True, n_pts=200)
        return fc_cache[key].fugacity_at_y2(y2)

    def solve_Tdiss_pair(y2: float) -> Tuple[Dict[str, float], Dict[str, RidgePoint]]:
        t_map: Dict[str, float] = {}
        pt_map: Dict[str, RidgePoint] = {}
        for s in structures:
            def res(T: float) -> float:
                sys = HydrateSystem(T, P_Pa, guests, [s])
                f1, f2 = get_fluid_f(T, y2)
                return float(sys.phi_w(s.name, f1, f2))

            Td = float(brentq(res, 250.0, 320.0, xtol=1e-6, rtol=1e-8))
            sys = HydrateSystem(Td, P_Pa, guests, [s])
            f1, f2 = get_fluid_f(Td, y2)
            r1, r2 = sys.composition(s.name, f1, f2)
            t_map[s.name] = Td
            pt_map[s.name] = RidgePoint(
                y2_gas=float(y2),
                T_diss=Td,
                structure=s.name,
                f1_Pa=float(f1),
                f2_Pa=float(f2),
                r1=float(r1),
                r2=float(r2),
            )
        return t_map, pt_map

    ridges: Dict[str, List[RidgePoint]] = {s.name: [] for s in structures}
    diffs = []
    for y2 in y2_grid:
        t_map, pt_map = solve_Tdiss_pair(float(y2))
        for s in structures:
            ridges[s.name].append(pt_map[s.name])
        diffs.append(t_map["sII"] - t_map["sI"])

    # Locate 4-phase transitions where T_diss(sII) == T_diss(sI)
    quads: List[QuadruplePoint] = []
    labels = ["Q_low (sI -> sII)", "Q_high (sII -> sI)"]
    for i in range(len(y2_grid) - 1):
        if diffs[i] * diffs[i + 1] <= 0.0 and diffs[i] != diffs[i + 1]:
            def diff_fn(y2: float) -> float:
                t_map, _ = solve_Tdiss_pair(y2)
                return t_map["sII"] - t_map["sI"]

            y2_q = float(brentq(diff_fn, float(y2_grid[i]), float(y2_grid[i + 1]), xtol=1e-9))
            t_map, pt_map = solve_Tdiss_pair(y2_q)
            p1, p2 = pt_map["sI"], pt_map["sII"]
            lbl = labels[len(quads)] if len(quads) < len(labels) else f"Q_{len(quads)+1}"
            quads.append(
                QuadruplePoint(
                    label=lbl,
                    y2_gas=y2_q,
                    T=t_map["sI"],
                    f1_Pa=p1.f1_Pa,
                    f2_Pa=p1.f2_Pa,
                    r1_sI=p1.r1,
                    r2_sI=p1.r2,
                    r1_sII=p2.r1,
                    r2_sII=p2.r2,
                )
            )

    return ridges, quads


def extract_isothermal_domains(
    T: float,
    P_Pa: float,
    guests: Sequence[GuestParams] = (METHANE_PP72, ETHANE_SII),
    structures: Sequence[StructureParams] = (SI_PP72, SII_PP72),
    use_eos: bool = True,
    n_theta: int = 320,
    n_s: int = 90,
) -> Dict[str, object]:
    """
    Compute the exact isothermal cross-section at (T, P) in both (f_1, f_2) and (r_1, r_2):
      - Stable single-phase grids & boundary loops for sI and sII
      - Exact sI + sII coexistence tie-lines
      - Water-rich (L_w + H) and gas-rich (H + V) boundary segments
    """
    sys = HydrateSystem(T, P_Pa, guests, structures)
    fc = compute_fluid_curve(T, P_Pa, guests, use_eos=use_eos)

    # Polar angles densely sampled near theta=0 (low C2H6) where sI->sII occurs
    thetas = np.unique(
        np.concatenate([
            np.array([0.0]),
            np.geomspace(1e-5, 0.08, 90),
            np.linspace(0.08, 0.5 * np.pi, n_theta),
        ])
    )
    s_F = fc.s_max(thetas)
    s_W_sI = np.array([sys.solve_s_water_rich("sI", float(th)) for th in thetas])
    s_W_sII = np.array([sys.solve_s_water_rich("sII", float(th)) for th in thetas])
    s_W = np.minimum(s_W_sI, s_W_sII)

    # Collect interior points & exact sI-sII boundary points
    pts_f = {"sI": [], "sII": []}
    pts_r = {"sI": [], "sII": []}
    boundary_loops_r: Dict[str, List[np.ndarray]] = {"sI": [], "sII": []}
    tielines_r: List[Tuple[Tuple[float, float], Tuple[float, float]]] = []
    tielines_f: List[Tuple[float, float]] = []

    # Per-structure radial intervals [s_lo(theta), s_hi(theta)] along each ray
    # so we can trace clean closed boundary polygons for each connected component!
    intervals: Dict[str, List[Optional[Tuple[float, float]]]] = {"sI": [], "sII": []}

    for j, th in enumerate(thetas):
        if s_W[j] >= s_F[j]:
            intervals["sI"].append(None)
            intervals["sII"].append(None)
            continue

        ct, st = float(np.cos(th)), float(np.sin(th))
        s_lo, s_hi = float(s_W[j]), float(s_F[j])

        # Check sign of diff = Phi_sII - Phi_sI across [s_lo, s_hi]
        def diff_s(s: float) -> float:
            return float(sys.phi_w("sII", s * ct, s * st) - sys.phi_w("sI", s * ct, s * st))

        # Sample along ray to detect any sign change between sI and sII
        s_probe = np.linspace(s_lo, s_hi, 25)
        d_probe = sys.phi_w("sII", s_probe * ct, s_probe * st) - sys.phi_w(
            "sI", s_probe * ct, s_probe * st
        )
        crossings = []
        for k in range(len(s_probe) - 1):
            if d_probe[k] * d_probe[k + 1] <= 0.0 and d_probe[k] != d_probe[k + 1]:
                sc = float(brentq(diff_s, float(s_probe[k]), float(s_probe[k + 1]), xtol=1e-6))
                crossings.append(sc)
                f1c, f2c = sc * ct, sc * st
                tielines_f.append((f1c, f2c))
                r1_I, r2_I = sys.composition("sI", f1c, f2c)
                r1_II, r2_II = sys.composition("sII", f1c, f2c)
                tielines_r.append(((float(r1_I), float(r2_I)), (float(r1_II), float(r2_II))))

        # Split [s_lo, s_hi] into subintervals by crossings
        edges = [s_lo] + sorted(crossings) + [s_hi]
        seg_for: Dict[str, Optional[Tuple[float, float]]] = {"sI": None, "sII": None}
        for a_e, b_e in zip(edges[:-1], edges[1:]):
            if b_e - a_e < 1e-9:
                continue
            mid = 0.5 * (a_e + b_e)
            winner = "sII" if diff_s(mid) < 0.0 else "sI"
            seg_for[winner] = (a_e, b_e)
            s_vals = np.linspace(a_e, b_e, n_s)
            f1_v, f2_v = s_vals * ct, s_vals * st
            r1_v, r2_v = sys.composition(winner, f1_v, f2_v)
            pts_f[winner].append(np.column_stack([f1_v, f2_v]))
            pts_r[winner].append(np.column_stack([r1_v, r2_v]))

        intervals["sI"].append(seg_for["sI"])
        intervals["sII"].append(seg_for["sII"])

    # Build ordered closed boundary polygons for each contiguous ray-run of sI and sII
    for sname in ["sI", "sII"]:
        segs = intervals[sname]
        j = 0
        while j < len(thetas):
            if segs[j] is None:
                j += 1
                continue
            j_start = j
            while j < len(thetas) and segs[j] is not None:
                j += 1
            j_end = j  # contiguous run [j_start, j_end)
            if j_end - j_start < 2:
                continue
            lo_f1, lo_f2, hi_f1, hi_f2 = [], [], [], []
            for k in range(j_start, j_end):
                a_e, b_e = segs[k]  # type: ignore[misc]
                ct, st = float(np.cos(thetas[k])), float(np.sin(thetas[k]))
                lo_f1.append(a_e * ct)
                lo_f2.append(a_e * st)
                hi_f1.append(b_e * ct)
                hi_f2.append(b_e * st)
            # Closed loop: low boundary forward -> high boundary backward -> close
            loop_f1 = np.concatenate([lo_f1, hi_f1[::-1], [lo_f1[0]]])
            loop_f2 = np.concatenate([lo_f2, hi_f2[::-1], [lo_f2[0]]])
            lr1, lr2 = sys.composition(sname, loop_f1, loop_f2)
            boundary_loops_r[sname].append(np.column_stack([lr1, lr2]))

    return {
        "T": T,
        "P_Pa": P_Pa,
        "fluid_curve": fc,
        "thetas": thetas,
        "s_F": s_F,
        "s_W": s_W,
        "s_W_sI": s_W_sI,
        "s_W_sII": s_W_sII,
        "pts_f": {k: (np.vstack(v) if v else np.empty((0, 2))) for k, v in pts_f.items()},
        "pts_r": {k: (np.vstack(v) if v else np.empty((0, 2))) for k, v in pts_r.items()},
        "loops_r": boundary_loops_r,
        "tielines_r": tielines_r,
        "tielines_f": tielines_f,
    }


def plot_2d_sections(
    P_Pa: float,
    ridges: Dict[str, List[RidgePoint]],
    quads: List[QuadruplePoint],
    T_slices: Sequence[float],
    guests: Sequence[GuestParams],
    structures: Sequence[StructureParams],
    use_eos: bool,
    output_path: str,
) -> None:
    """Plot 4-panel 2D overview: (a) T_diss(y2), (b) (f1, f2) slice, (c,d) (r1, r2) slices."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 10.4))
    ax_a, ax_b, ax_c, ax_d = axes.flat

    # --- (a) 3-phase dissociation temperature T_diss(y2) ---
    y_sI = np.array([p.y2_gas for p in ridges["sI"]])
    t_sI = np.array([p.T_diss for p in ridges["sI"]])
    y_sII = np.array([p.y2_gas for p in ridges["sII"]])
    t_sII = np.array([p.T_diss for p in ridges["sII"]])

    # Plot metastable dashed, stable solid
    sI_win = t_sI >= t_sII
    sII_win = t_sII >= t_sI
    ax_a.plot(y_sI, t_sI, color="tab:blue", ls="--", lw=1.2, alpha=0.55)
    ax_a.plot(y_sII, t_sII, color="tab:orange", ls="--", lw=1.2, alpha=0.55)
    ax_a.plot(np.where(sI_win, y_sI, np.nan), np.where(sI_win, t_sI, np.nan), color="tab:blue", lw=2.6, label="sI stable ($L_w + \\mathrm{sI} + V$)")
    ax_a.plot(np.where(sII_win, y_sII, np.nan), np.where(sII_win, t_sII, np.nan), color="tab:orange", lw=2.6, label="sII stable ($L_w + \\mathrm{sII} + V$)")
    for q in quads:
        ax_a.plot(q.y2_gas, q.T, "ko", ms=6.5, zorder=5)
        offset = (10, -14) if q.y2_gas < 0.1 else (8, -16)
        ax_a.annotate(
            f"$y_2={q.y2_gas:.3f}$\n$T={q.T:.2f}$ K",
            xy=(q.y2_gas, q.T),
            xytext=offset,
            textcoords="offset points",
            fontsize=8.5,
            arrowprops=dict(arrowstyle="->", lw=0.8),
        )
    for Ts in T_slices:
        ax_a.axhline(Ts, color="gray", ls=":", lw=1.0, alpha=0.8)
        ax_a.text(0.98, Ts + 0.15, f"{Ts:.1f} K", ha="right", va="bottom", fontsize=8, color="dimgray")

    ax_a.set_xlim(-0.02, 1.02)
    ax_a.set_ylim(273.0, max(t_sI.max(), t_sII.max()) + 1.5)
    ax_a.set_xlabel(r"Fluid-phase $\mathrm{C_2H_6}$ mole fraction $y_2$")
    ax_a.set_ylabel("Dissociation temperature $T_{\\mathrm{diss}}$ [K]")
    ax_a.set_title("(a) 3-phase dissociation curve (re-entrant sI $\\rightarrow$ sII $\\rightarrow$ sI)")
    ax_a.legend(loc="lower right", fontsize=8.5)
    ax_a.grid(True, alpha=0.3)

    # Compute the two isothermal slices
    slice1 = extract_isothermal_domains(T_slices[0], P_Pa, guests, structures, use_eos=use_eos)
    slice2 = extract_isothermal_domains(T_slices[1], P_Pa, guests, structures, use_eos=use_eos)

    # --- (b) Fugacity-space slice at T_slices[0] ---
    fc1: FluidCurve = slice1["fluid_curve"]  # type: ignore[assignment]
    ax_b.plot(fc1.f1 / 1e6, fc1.f2 / 1e6, "k-", lw=2.0, label="Fluid boundary $\\mathcal{C}_F$ ($H+V$)")
    th = slice1["thetas"]
    sW = slice1["s_W"]
    sF = slice1["s_F"]
    valid = sW <= sF
    ax_b.plot(sW[valid] * np.cos(th[valid]) / 1e6, sW[valid] * np.sin(th[valid]) / 1e6, "g-", lw=2.0, label="Water-rich boundary ($L_w+H$)")
    for sname, col, lbl in [("sI", "tab:blue", "sI stable"), ("sII", "tab:orange", "sII stable")]:
        pf = slice1["pts_f"][sname]
        if len(pf):
            ax_b.scatter(pf[:, 0] / 1e6, pf[:, 1] / 1e6, s=2.5, c=col, alpha=0.35, label=lbl, rasterized=True)
    tl_f = slice1["tielines_f"]
    if tl_f:
        arr = np.array(tl_f) / 1e6
        # Break polyline between disconnected sI-sII branches
        xs_b, ys_b = [arr[0, 0]], [arr[0, 1]]
        for k in range(1, len(arr)):
            if np.hypot(arr[k, 0] - arr[k - 1, 0], arr[k, 1] - arr[k - 1, 1]) > 0.25:
                xs_b.append(np.nan)
                ys_b.append(np.nan)
            xs_b.append(arr[k, 0])
            ys_b.append(arr[k, 1])
        ax_b.plot(xs_b, ys_b, "k--", lw=1.6, label="sI–sII coexistence")
    ax_b.set_xlabel(r"Effective $\mathrm{CH_4}$ fugacity $f_1$ [MPa]")
    ax_b.set_ylabel(r"Effective $\mathrm{C_2H_6}$ fugacity $f_2$ [MPa]")
    ax_b.set_title(f"(b) Stability map in $(f_1, f_2)$ space at $T = {T_slices[0]:.1f}$ K")
    ax_b.legend(loc="upper right", fontsize=8.0, markerscale=3.0)
    ax_b.grid(True, alpha=0.3)

    # --- (c) & (d) Composition-space slices (r1, r2) ---
    for ax, sl, panel_lbl in [(ax_c, slice1, "(c)"), (ax_d, slice2, "(d)")]:
        # Stoichiometric lines
        r1_line = np.linspace(0.0, 8.0 / 46.0, 50)
        ax.plot(r1_line, 8.0 / 46.0 - r1_line, color="tab:blue", ls=":", lw=0.9, alpha=0.6, label=r"sI stoich ($r_1+r_2=8/46$)")
        r1_line2 = np.linspace(0.0, 24.0 / 136.0, 50)
        ax.plot(r1_line2, 24.0 / 136.0 - r1_line2, color="tab:orange", ls=":", lw=0.9, alpha=0.6, label=r"sII stoich ($r_1+r_2=24/136$)")

        # Draw sI + sII tie-lines
        tielines = sl["tielines_r"]
        if tielines:
            step = max(1, len(tielines) // 14)
            for idx_tl, (pI, pII) in enumerate(tielines[::step]):
                ax.plot(
                    [pI[0], pII[0]],
                    [pI[1], pII[1]],
                    color="dimgray",
                    lw=0.8,
                    alpha=0.65,
                    label="sI + sII tie-lines" if idx_tl == 0 else None,
                )

        # Fill closed polygons for sI and sII
        for sname, col in [("sI", "tab:blue"), ("sII", "tab:orange")]:
            for idx_lp, loop in enumerate(sl["loops_r"][sname]):
                ax.fill(loop[:, 0], loop[:, 1], color=col, alpha=0.40, label=f"{sname} single phase" if idx_lp == 0 else None)
                ax.plot(loop[:, 0], loop[:, 1], color=col, lw=1.6)

        ax.set_xlim(-0.005, 0.180)
        ax.set_ylim(-0.005, 0.145)
        ax.set_xlabel(r"$\mathrm{CH_4}$ / water ratio $r_1 = N_{\mathrm{CH_4}} / N_w$")
        ax.set_ylabel(r"$\mathrm{C_2H_6}$ / water ratio $r_2 = N_{\mathrm{C_2H_6}} / N_w$")
        ax.set_title(f"{panel_lbl} Composition cross-section at $T = {sl['T']:.1f}$ K")
        ax.legend(loc="upper right", fontsize=8.0)
        ax.grid(True, alpha=0.3)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        f"CH4 + C2H6 mixed hydrate phase behavior at $P = {P_Pa / ATM_TO_PA:.1f}$ atm "
        f"({P_Pa / 1e6:.3f} MPa, Kihara-LJD + {eos_label})",
        fontsize=13.5,
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)
    print(f"Saved 2D sections plot to {output_path}")


def plot_3d_mountain(
    P_Pa: float,
    ridges: Dict[str, List[RidgePoint]],
    quads: List[QuadruplePoint],
    guests: Sequence[GuestParams],
    structures: Sequence[StructureParams],
    use_eos: bool,
    output_path: str,
    n_T: int = 38,
) -> None:
    """
    Plot the 3D "Burj Khalifa" stacked single-phase hydrate mountains in:
      (a) (z_2, r_tot, T) space  -- direct 2-guest generalization of coexistence1's (r, T) wedge
      (b) (r_1, r_2, T) space    -- stoichiometric guest/water composition space
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    T_ice = 273.15
    T_max = max(max(p.T_diss for p in ridges["sI"]), max(p.T_diss for p in ridges["sII"]))
    T_levels = np.linspace(T_ice, T_max - 0.05, n_T)

    # Precompute isothermal polygons across T_levels
    slices = [
        extract_isothermal_domains(
            float(T), P_Pa, guests, structures, use_eos=use_eos, n_theta=220, n_s=12
        )
        for T in T_levels
    ]

    fig = plt.figure(figsize=(14.5, 6.4))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")

    colors = {"sI": "#1f77b4", "sII": "#ff7f0e"}

    for sl in slices:
        T_val = float(sl["T"])
        for sname in ["sI", "sII"]:
            col = colors[sname]
            for loop in sl["loops_r"][sname]:
                r1 = loop[:, 0]
                r2 = loop[:, 1]
                r_tot = r1 + r2
                z2 = np.where(r_tot > 0, r2 / r_tot, 0.0)
                t_arr = np.full_like(r1, T_val)

                # Panel (a): (z2, r_tot, T)
                verts_a = [list(zip(z2, r_tot, t_arr))]
                poly_a = Poly3DCollection(
                    verts_a, facecolor=col, edgecolor=col, alpha=0.22, linewidths=0.75
                )
                ax1.add_collection3d(poly_a)

                # Panel (b): (r1, r2, T)
                verts_b = [list(zip(r1, r2, t_arr))]
                poly_b = Poly3DCollection(
                    verts_b, facecolor=col, edgecolor=col, alpha=0.22, linewidths=0.75
                )
                ax2.add_collection3d(poly_b)

    # Overlay bold 3-phase dissociation ridges (L_w + H + V)
    t_sI_arr = np.array([p.T_diss for p in ridges["sI"]])
    t_sII_arr = np.array([p.T_diss for p in ridges["sII"]])
    for sname, win_mask, col, lbl in [
        ("sI", t_sI_arr >= t_sII_arr, "#0b3d91", "sI ridge ($L_w + \\mathrm{sI} + V$)"),
        ("sII", t_sII_arr >= t_sI_arr, "#b84500", "sII ridge ($L_w + \\mathrm{sII} + V$)"),
    ]:
        pts = ridges[sname]
        r1 = np.array([p.r1 for p in pts])
        r2 = np.array([p.r2 for p in pts])
        rt = r1 + r2
        z2 = np.where(rt > 0, r2 / rt, 0.0)
        Td = np.array([p.T_diss for p in pts])
        ax1.plot(
            np.where(win_mask, z2, np.nan),
            np.where(win_mask, rt, np.nan),
            np.where(win_mask, Td, np.nan),
            color=col,
            lw=2.8,
            label=lbl,
        )
        ax2.plot(
            np.where(win_mask, r1, np.nan),
            np.where(win_mask, r2, np.nan),
            np.where(win_mask, Td, np.nan),
            color=col,
            lw=2.8,
            label=lbl,
        )

    # Mark 4-phase transition tie-lines at Q_low and Q_high
    for idx_q, q in enumerate(quads):
        rtI = q.r1_sI + q.r2_sI
        rtII = q.r1_sII + q.r2_sII
        z2I = q.r2_sI / rtI
        z2II = q.r2_sII / rtII
        lbl_q = "4-phase tie-line ($L_w+\\mathrm{sI}+\\mathrm{sII}+V$)" if idx_q == 0 else None
        ax1.plot([z2I, z2II], [rtI, rtII], [q.T, q.T], "k-o", lw=1.8, ms=4.5, label=lbl_q)
        ax2.plot([q.r1_sI, q.r1_sII], [q.r2_sI, q.r2_sII], [q.T, q.T], "k-o", lw=1.8, ms=4.5, label=lbl_q)

    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.125, 0.176)
    ax1.set_zlim(T_ice, T_max + 0.8)
    ax1.set_xlabel(r"Hydrate $\mathrm{C_2H_6}$ fraction $z_2 = r_2 / (r_1+r_2)$", labelpad=8)
    ax1.set_ylabel(r"Total guest/water ratio $r = r_1 + r_2$", labelpad=8)
    ax1.set_zlabel("Temperature $T$ [K]", labelpad=6)
    ax1.set_title("(a) 3D hydrate mountains in $(z_2, r, T)$")
    ax1.view_init(elev=24, azim=-128)
    ax1.legend(loc="upper left", fontsize=8.0)

    ax2.set_xlim(0.0, 0.175)
    ax2.set_ylim(0.0, 0.135)
    ax2.set_zlim(T_ice, T_max + 0.8)
    ax2.set_xlabel(r"$\mathrm{CH_4}$ / water $r_1$", labelpad=8)
    ax2.set_ylabel(r"$\mathrm{C_2H_6}$ / water $r_2$", labelpad=8)
    ax2.set_zlabel("Temperature $T$ [K]", labelpad=6)
    ax2.set_title("(b) 3D hydrate mountains in $(r_1, r_2, T)$")
    ax2.view_init(elev=24, azim=35)
    ax2.legend(loc="upper left", fontsize=8.0)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        f"3D Single-Phase Hydrate Stability Volumes (sI vs sII): CH4 + C2H6 at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, {eos_label})",
        fontsize=13.0,
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)
    print(f"Saved 3D mountain plot to {output_path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute CH4 + C2H6 mixed-gas hydrate coexistence diagrams (sI + sII)."
    )
    parser.add_argument(
        "-p", "--pressure-atm", type=float, default=50.0, help="Pressure in atm (default: 50.0)"
    )
    parser.add_argument(
        "--ideal-gas", action="store_true", help="Use ideal gas instead of Peng--Robinson EOS"
    )
    parser.add_argument(
        "--plot-2d", type=str, default=None, help="Output PNG path for 2D sections overview"
    )
    parser.add_argument(
        "--plot-3d", type=str, default=None, help="Output PNG path for 3D mountain diagram"
    )
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
    use_eos = not args.ideal_gas
    guests = (METHANE_PP72, ETHANE_SII)
    structures = (SI_PP72, SII_PP72)

    ridges, quads = compute_three_phase_ridge(P_Pa, guests, structures, use_eos=use_eos)

    print(
        f"System: CH4 + C2H6 + H2O (sI / sII) | P = {args.pressure_atm:.2f} atm "
        f"({P_Pa / 1e6:.4f} MPa) | EOS: {'PR-EOS' if use_eos else 'Ideal gas'}"
    )
    print("\n=== 4-Phase Invariant Structural Transitions (L_w + sI + sII + V) ===")
    for q in quads:
        z2I = q.r2_sI / (q.r1_sI + q.r2_sI)
        z2II = q.r2_sII / (q.r1_sII + q.r2_sII)
        print(
            f"  {q.label:18s}: y2_gas = {q.y2_gas:.5f}, T = {q.T:.3f} K ({q.T - 273.15:.2f} C) | "
            f"sI: (r1={q.r1_sI:.4f}, r2={q.r2_sI:.4f}, z2={z2I:.4f}) <-> "
            f"sII: (r1={q.r1_sII:.4f}, r2={q.r2_sII:.4f}, z2={z2II:.4f})"
        )

    print("\n=== 3-Phase Dissociation Ridge (L_w + H + V) ===")
    print(
        f"{'y2_gas':>7s} | {'Struct':>6s} | {'T_diss[K]':>9s} {'T_sI[K]':>8s} {'T_sII[K]':>8s} | "
        f"{'r1':>7s} {'r2':>7s} {'r_tot':>7s} {'z2_hyd':>7s} {'n_H':>6s}"
    )
    print("-" * 92)
    sample_y2 = [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.60, 0.80, 1.0]
    y_arr = np.array([p.y2_gas for p in ridges["sI"]])
    for y_t in sample_y2:
        idx = int(np.argmin(np.abs(y_arr - y_t)))
        p1, p2 = ridges["sI"][idx], ridges["sII"][idx]
        win = p2 if p2.T_diss > p1.T_diss else p1
        print(
            f"{win.y2_gas:7.4f} | {win.structure:>6s} | {win.T_diss:9.3f} {p1.T_diss:8.3f} {p2.T_diss:8.3f} | "
            f"{win.r1:7.4f} {win.r2:7.4f} {win.r_tot:7.4f} {win.z2_hyd:7.4f} {1.0/win.r_tot:6.3f}"
        )

    if args.plot_2d:
        T_mid_low = 278.0 if args.pressure_atm >= 45.0 else 274.0
        T_mid_hi = 284.0 if args.pressure_atm >= 45.0 else 280.0
        plot_2d_sections(
            P_Pa, ridges, quads, [T_mid_low, T_mid_hi], guests, structures, use_eos, args.plot_2d
        )

    if args.plot_3d:
        plot_3d_mountain(P_Pa, ridges, quads, guests, structures, use_eos, args.plot_3d)


if __name__ == "__main__":
    main()
