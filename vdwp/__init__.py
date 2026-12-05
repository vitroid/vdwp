"""van der Waals--Platteeuw (vdWP) clathrate hydrate thermodynamics library."""

from __future__ import annotations

from logging import getLogger
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from vdwp.eos import (
    FluidCurve,
    VLEPinch,
    compute_binary_fluid_curve,
    gas_fugacity_pure,
    pr_eos_mixture,
    pr_eos_pure,
)
from vdwp.equilibrium import (
    BoundaryState,
    CoexistenceBand,
    CoexistenceResult,
    HydrateSystem,
    IsothermalSlice,
    QuadruplePoint,
    RidgePoint,
    StructuralTransitionPoint,
    compute_binary_three_phase_ridge,
    compute_single_coexistence,
    extract_binary_isothermal_domains,
    solve_dissociation_pressure,
    solve_dissociation_temperature,
    solve_gas_rich_boundary,
    solve_water_rich_boundary,
    tieline_curve_z2r,
    trace_structural_transitions,
)
from vdwp.ljd import (
    cage_free_energy,
    cage_free_energy_multishell,
    cellpotential,
    langmuir_constant,
    langmuir_constant_multishell,
)
from vdwp.models import (
    CO2_PP72,
    ETHANE_PP72,
    ETHANE_SK08,
    METHANE_PP72,
    METHANE_SK08,
    PROPANE_PP72,
    PROPANE_SK08,
    SH_MS94,
    SHELLS_SI_3SHELL,
    SHELLS_SII_3SHELL,
    SI_3SHELL_SK08,
    SI_PP72,
    SII_3SHELL_SK08,
    SII_PP72,
    CageId,
    GuestParams,
    StructureParams,
)
from vdwp.reference import (
    WaterPhase,
    active_water_phase,
    delta_mu_beta_L,
    delta_mu_beta_ice,
    delta_mu_beta_water,
    ice_melting_temperature,
)


def drawLine(
    A: float,
    B: float,
    C: float,
    style: str = ".",
    ax: Any = None,
    xtick: ArrayLike | None = None,
    ytick: ArrayLike | None = None,
) -> None:
    """Plot the 2D line ``A*x + B*y + C = 0`` (matplotlib imported lazily)."""
    if A == 0.0 and B == 0.0:
        return
    if ax is None:
        import matplotlib.pyplot as plt

        ax = plt
    x_arr = np.linspace(-0.6, 1.0, 100) if xtick is None else np.asarray(xtick, dtype=float)
    y_arr = np.linspace(-0.6, 1.0, 100) if ytick is None else np.asarray(ytick, dtype=float)
    if A == 0.0:
        ax.plot(x_arr, np.full_like(x_arr, -C / B), style)
    elif B == 0.0:
        ax.plot(np.full_like(y_arr, -C / A), y_arr, style)
    else:
        ax.plot(x_arr, (-C - A * x_arr) / B, style)


def derivatives(x: ArrayLike, y: ArrayLike) -> NDArray[np.float64]:
    """Numerical first derivative ``dy/dx`` via central differences (one-sided at endpoints)."""
    logger = getLogger(__name__)
    x_arr = np.asarray(x, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    if len(x_arr) != len(y_arr):
        logger.warning("List size is different: len(x)=%d, len(y)=%d.", len(x_arr), len(y_arr))
    n = len(y_arr)
    d = np.zeros(n, dtype=np.float64)
    d[1 : n - 1] = (y_arr[2:n] - y_arr[0 : n - 2]) / (x_arr[2:n] - x_arr[0 : n - 2])
    d[0] = (y_arr[1] - y_arr[0]) / (x_arr[1] - x_arr[0])
    d[-1] = (y_arr[-1] - y_arr[-2]) / (x_arr[-1] - x_arr[-2])
    return d


def zerocross(X: ArrayLike, Y: ArrayLike) -> float:
    """Linear-interpolation root finder assuming ``Y(X)`` increases monotonically."""
    x_arr = np.asarray(X, dtype=np.float64)
    y_arr = np.asarray(Y, dtype=np.float64)
    if y_arr[0] > 0.0:
        return float(x_arr[0] - 1.0)
    if y_arr[-1] < 0.0:
        return float(x_arr[-1] + 1.0)
    for i in range(len(y_arr) - 1):
        if y_arr[i] * y_arr[i + 1] <= 0.0:
            delta = x_arr[i + 1] - x_arr[i]
            slope = (y_arr[i + 1] - y_arr[i]) / delta
            return float(x_arr[i] - y_arr[i] / slope)
    raise ValueError("No zero crossing found in (X, Y).")


def value(x: float, X: ArrayLike, Y: ArrayLike) -> float:
    """Linearly interpolate ``Y(x)`` for monotonically increasing ``X``."""
    return float(np.interp(x, np.asarray(X, dtype=np.float64), np.asarray(Y, dtype=np.float64)))


__all__ = [
    # Models & presets
    "CageId",
    "GuestParams",
    "StructureParams",
    "METHANE_PP72",
    "ETHANE_PP72",
    "PROPANE_PP72",
    "CO2_PP72",
    "METHANE_SK08",
    "ETHANE_SK08",
    "PROPANE_SK08",
    "SI_PP72",
    "SII_PP72",
    "SH_MS94",
    "SHELLS_SI_3SHELL",
    "SHELLS_SII_3SHELL",
    "SI_3SHELL_SK08",
    "SII_3SHELL_SK08",
    # LJD cell potentials
    "cellpotential",
    "cage_free_energy",
    "cage_free_energy_multishell",
    "langmuir_constant",
    "langmuir_constant_multishell",
    # Equations of state
    "VLEPinch",
    "FluidCurve",
    "pr_eos_pure",
    "pr_eos_mixture",
    "gas_fugacity_pure",
    "compute_binary_fluid_curve",
    # Reference thermodynamics
    "WaterPhase",
    "delta_mu_beta_L",
    "delta_mu_beta_ice",
    "delta_mu_beta_water",
    "active_water_phase",
    "ice_melting_temperature",
    # Equilibrium & coexistence solvers
    "BoundaryState",
    "CoexistenceResult",
    "RidgePoint",
    "QuadruplePoint",
    "CoexistenceBand",
    "StructuralTransitionPoint",
    "IsothermalSlice",
    "HydrateSystem",
    "tieline_curve_z2r",
    "solve_water_rich_boundary",
    "solve_gas_rich_boundary",
    "compute_single_coexistence",
    "solve_dissociation_temperature",
    "solve_dissociation_pressure",
    "compute_binary_three_phase_ridge",
    "extract_binary_isothermal_domains",
    "trace_structural_transitions",
    # Legacy helpers
    "drawLine",
    "derivatives",
    "zerocross",
    "value",
]
