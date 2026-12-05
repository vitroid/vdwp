"""Equations of state (ideal gas and multicomponent Peng--Robinson EOS) and binary VLE hull."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from vdwp import physconst as pc
from vdwp.models import GuestParams

Float64Array = NDArray[np.float64]


@dataclass(frozen=True)
class VLEPinch:
    """Two-phase vapor--liquid equilibrium pinch point on ``C_F(T, P)``."""

    f1_Pa: float        # Component-1 equilibrium fugacity [Pa]
    f2_Pa: float        # Component-2 equilibrium fugacity [Pa]
    y2_vapor: float     # Guest-2 mole fraction in the vapor (lower-y2) branch
    y2_liquid: float    # Guest-2 mole fraction in the liquid (higher-y2) branch


@dataclass(frozen=True)
class FluidCurve:
    """Thermodynamically stable binary fluid fugacity locus ``C_F(T, P)`` in ``(f_1, f_2)``."""

    y2: Float64Array        # Guest-2 mole fractions along the stable fluid envelope
    f1: Float64Array        # Component-1 fugacity [Pa]
    f2: Float64Array        # Component-2 fugacity [Pa]
    theta: Float64Array     # Polar angle atan2(f2, f1) in [0, pi/2] (non-decreasing)
    radius: Float64Array    # Polar radius sqrt(f1^2 + f2^2) [Pa]
    has_vle: bool           # True if a fluid V + L_HC split was clipped via convex hull

    @property
    def vle_pinch(self) -> VLEPinch | None:
        """Primary VLE pinch corner on ``C_F(T, P)``, or ``None`` if no fluid VLE split."""
        if not self.has_vle or len(self.y2) < 2:
            return None
        dy = np.diff(self.y2)
        idx = int(np.argmax(dy))
        if float(dy[idx]) < 0.02:
            return None
        return VLEPinch(
            f1_Pa=0.5 * float(self.f1[idx] + self.f1[idx + 1]),
            f2_Pa=0.5 * float(self.f2[idx] + self.f2[idx + 1]),
            y2_vapor=float(self.y2[idx]),
            y2_liquid=float(self.y2[idx + 1]),
        )

    def fugacity_at_y2(self, y2: float) -> tuple[float, float]:
        """Equilibrium fluid fugacities ``(f1, f2)`` [Pa] at overall fluid mole fraction ``y2``.

        Inside a fluid two-phase gap, the two hull endpoints share equal fugacities,
        so linear interpolation yields the constant VLE tie-line fugacity.
        """
        order = np.argsort(self.y2)
        ys = self.y2[order]
        f1s = self.f1[order]
        f2s = self.f2[order]
        return float(np.interp(y2, ys, f1s)), float(np.interp(y2, ys, f2s))

    def s_max(self, theta: ArrayLike) -> Float64Array:
        """Interpolate fluid-boundary polar radius ``s_F(theta)`` [Pa]."""
        return np.asarray(np.interp(theta, self.theta, self.radius), dtype=np.float64)


def pr_eos_mixture(
    T: float,
    P_Pa: float,
    y: Sequence[float] | Float64Array,
    guests: Sequence[GuestParams],
    kij: ArrayLike | None = None,
) -> tuple[Float64Array, Float64Array, float]:
    """Multicomponent Peng--Robinson EOS fugacities, fugacity coefficients, and Z.

    When multiple real roots exist, selects the root with the lowest residual molar
    Gibbs free energy ``sum_k y_k ln(phi_k)``.

    Args:
        T: Temperature [K].
        P_Pa: Pressure [Pa].
        y: Mole fraction vector of length ``M`` (summing to 1).
        guests: Sequence of ``M`` ``GuestParams`` objects.
        kij: Optional symmetric ``(M, M)`` binary interaction parameter matrix (default zeros).

    Returns:
        ``(fugacities_Pa, phi, Z)`` where ``fugacities_Pa`` and ``phi`` have shape ``(M,)``.
    """
    n_comp = len(guests)
    y_arr = np.asarray(y, dtype=np.float64)
    if y_arr.shape != (n_comp,):
        raise ValueError(f"Expected mole fraction vector of shape ({n_comp},), got {y_arr.shape}.")

    Tc = np.array([g.Tc for g in guests], dtype=np.float64)
    Pc = np.array([g.Pc for g in guests], dtype=np.float64)
    omega = np.array([g.omega for g in guests], dtype=np.float64)

    kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
    alpha = (1.0 + kappa * (1.0 - np.sqrt(T / Tc))) ** 2
    ai = 0.45724 * (pc.R_J * Tc) ** 2 / Pc * alpha
    bi = 0.07780 * pc.R_J * Tc / Pc

    kmat = np.zeros((n_comp, n_comp), dtype=np.float64) if kij is None else np.asarray(kij, dtype=np.float64)
    if kmat.shape != (n_comp, n_comp):
        raise ValueError(f"kij must have shape ({n_comp}, {n_comp}), got {kmat.shape}.")

    aij = np.sqrt(np.outer(ai, ai)) * (1.0 - kmat)
    a_m = float(y_arr @ aij @ y_arr)
    b_m = float(y_arr @ bi)

    A = a_m * P_Pa / (pc.R_J * T) ** 2
    B = b_m * P_Pa / (pc.R_J * T)

    roots = np.roots(
        [1.0, -(1.0 - B), A - 3.0 * B**2 - 2.0 * B, -(A * B - B**2 - B**3)]
    )
    real_roots = sorted(
        [float(r.real) for r in roots if abs(r.imag) < 1e-9 and r.real > B]
    )
    if not real_roots:
        raise RuntimeError(f"PR-EOS found no valid root at T={T} K, P={P_Pa} Pa, y={y_arr.tolist()}.")

    sqrt2 = float(np.sqrt(2.0))
    sum_ay = aij @ y_arr
    best: tuple[float, float, Float64Array] | None = None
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
            best = (g_res, Z, np.asarray(np.exp(ln_phi), dtype=np.float64))

    assert best is not None
    _, Z_best, phi_best = best
    return np.asarray(phi_best * y_arr * P_Pa, dtype=np.float64), phi_best, Z_best


def pr_eos_pure(T: float, P_Pa: float, guest: GuestParams) -> tuple[float, float, float]:
    """Pure-component Peng--Robinson EOS ``(fugacity_Pa, phi, Z)``."""
    f_vec, phi_vec, Z = pr_eos_mixture(T, P_Pa, [1.0], [guest])
    return float(f_vec[0]), float(phi_vec[0]), Z


def gas_fugacity_pure(
    T: float, P_Pa: float, guest: GuestParams, use_eos: bool = True
) -> tuple[float, float, float]:
    """Pure-gas ``(fugacity_Pa, phi, Z)`` using Peng--Robinson EOS or ideal gas."""
    if not use_eos:
        return float(P_Pa), 1.0, 1.0
    return pr_eos_pure(T, P_Pa, guest)


def _lower_convex_hull_indices(xs: Float64Array, ys: Float64Array) -> list[int]:
    """Andrew's monotone chain for the lower convex hull of x-sorted points."""
    hull: list[int] = []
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


def compute_binary_fluid_curve(
    T: float,
    P_Pa: float,
    guests: Sequence[GuestParams],
    use_eos: bool = True,
    kij: ArrayLike | None = None,
    n_pts: int = 240,
) -> FluidCurve:
    """Compute the equilibrium binary fluid fugacity locus ``C_F(T, P)``.

    Automatically removes any unstable vapor--liquid loop using the lower convex hull
    of the dimensionless molar Gibbs free energy ``y_1 ln f_1 + y_2 ln f_2``.

    Args:
        T: Temperature [K].
        P_Pa: Pressure [Pa].
        guests: Pair of ``GuestParams`` ``(guest1, guest2)``.
        use_eos: Use Peng--Robinson EOS if True, ideal gas mixture if False.
        kij: Optional ``(2, 2)`` binary interaction parameter matrix.
        n_pts: Number of interior uniform mole-fraction grid points.

    Returns:
        ``FluidCurve`` representing the monotone equilibrium boundary in ``(f_1, f_2)``.
    """
    if len(guests) != 2:
        raise ValueError(f"compute_binary_fluid_curve requires exactly 2 guests, got {len(guests)}.")

    y2_grid = np.unique(
        np.concatenate([
            np.array([0.0]),
            np.geomspace(1e-5, 0.05, 35),
            np.linspace(0.0, 1.0, n_pts),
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
            f_vec, _, _ = pr_eos_mixture(T, P_Pa, [y1, y2], guests, kij=kij)
        else:
            f_vec = np.array([y1 * P_Pa, y2 * P_Pa], dtype=np.float64)
        f1[i], f2[i] = f_vec[0], f_vec[1]
        g_val = 0.0
        if y1 > 0.0:
            g_val += y1 * float(np.log(f1[i]))
        if y2 > 0.0:
            g_val += y2 * float(np.log(f2[i]))
        g_m[i] = g_val

    hull_idx = _lower_convex_hull_indices(y2_grid, g_m)
    has_vle = len(hull_idx) < len(y2_grid) - 2

    y2_s = y2_grid[hull_idx]
    f1_s = f1[hull_idx]
    f2_s = f2[hull_idx]
    theta = np.arctan2(f2_s, f1_s)
    radius = np.hypot(f1_s, f2_s)

    order = np.argsort(theta)
    return FluidCurve(
        y2=np.asarray(y2_s[order], dtype=np.float64),
        f1=np.asarray(f1_s[order], dtype=np.float64),
        f2=np.asarray(f2_s[order], dtype=np.float64),
        theta=np.asarray(theta[order], dtype=np.float64),
        radius=np.asarray(radius[order], dtype=np.float64),
        has_vle=has_vle,
    )


__all__ = [
    "VLEPinch",
    "FluidCurve",
    "pr_eos_mixture",
    "pr_eos_pure",
    "gas_fugacity_pure",
    "compute_binary_fluid_curve",
]
