"""Reference empty-hydrate chemical potential differences (Parrish--Prausnitz / Holder)."""

from __future__ import annotations

from typing import Literal

import numpy as np
from scipy.optimize import brentq

from vdwp import physconst as pc
from vdwp.models import SI_PP72, StructureParams

T0_REF: float = 273.15
WaterPhase = Literal["liquid", "ice", "auto"]


def delta_mu_beta_L(
    T: float,
    P_Pa: float,
    structure: StructureParams = SI_PP72,
    water_activity: float = 1.0,
) -> float:
    """Chemical potential difference ``mu_w^beta - mu_w^L`` [kJ/mol] (empty hydrate minus liquid water).

    Uses the exact analytic integral of the Parrish & Prausnitz (1972) / Holder et al. (1980)
    thermodynamic relation from ``T0 = 273.15 K, P0 = 0`` to ``(T, P)``:

        Delta mu / (RT) = dmu0 / (R T0) - int_{T0}^{T} (Delta h(T') / (R T'^2)) dT'
                          + Delta V * P / (RT) - ln(a_w)

    Args:
        T: Temperature [K].
        P_Pa: Pressure [Pa].
        structure: Empty-hydrate reference parameters.
        water_activity: Liquid water activity ``a_w`` (default ``1.0`` for pure water).

    Returns:
        ``Delta mu_w^(beta - L)(T, P)`` [kJ/mol].
    """
    R = pc.NkB
    dh0 = structure.dh0_ice - structure.dh_fus

    # Delta h(T') = c0 + c1*T' + c2*T'^2
    c0 = dh0 - structure.a_cp * T0_REF + 0.5 * structure.b_cp * T0_REF**2
    c1 = structure.a_cp - structure.b_cp * T0_REF
    c2 = 0.5 * structure.b_cp

    integ = (c0 * (1.0 / T0_REF - 1.0 / T) + c1 * float(np.log(T / T0_REF)) + c2 * (T - T0_REF)) / R
    # dV [cm^3/mol] * P [Pa] * 1e-6 [J/mol] * 1e-3 [kJ/J] = dV * 1e-9 * P [kJ/mol]
    term_P = (structure.dV_beta_L * 1e-9 * P_Pa) / (R * T)
    term_aw = -float(np.log(water_activity)) if water_activity != 1.0 else 0.0

    dmu_over_RT = structure.dmu0 / (R * T0_REF) - integ + term_P + term_aw
    return float(dmu_over_RT * R * T)


def delta_mu_beta_ice(
    T: float,
    P_Pa: float,
    structure: StructureParams = SI_PP72,
) -> float:
    """Chemical potential difference ``mu_w^beta - mu_w^ice`` [kJ/mol] (sub-zero ice region).

    Assumes ``Delta C_p^(beta - ice) ≈ 0`` (standard Holder/Sloan approximation below 273.15 K).

    Args:
        T: Temperature [K].
        P_Pa: Pressure [Pa].
        structure: Empty-hydrate reference parameters.

    Returns:
        ``Delta mu_w^(beta - ice)(T, P)`` [kJ/mol].
    """
    R = pc.NkB
    integ = structure.dh0_ice * (1.0 / T0_REF - 1.0 / T) / R
    term_P = (structure.dV_beta_ice * 1e-9 * P_Pa) / (R * T)
    dmu_over_RT = structure.dmu0 / (R * T0_REF) - integ + term_P
    return float(dmu_over_RT * R * T)


def delta_mu_beta_water(
    T: float,
    P_Pa: float,
    structure: StructureParams = SI_PP72,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
) -> float:
    """Chemical potential difference ``mu_w^beta - mu_w^W`` [kJ/mol] for a chosen water phase.

    When ``water_phase="auto"``, selects the thermodynamically stable pure water phase
    ``W in {L_w, I_h}`` via ``max(Delta mu_w^(beta - L), Delta mu_w^(beta - ice))``,
    automatically switching at the pressure-dependent ice melting point ``T_ice(P, a_w)``.

    Args:
        T: Temperature [K].
        P_Pa: Pressure [Pa].
        structure: Empty-hydrate reference parameters.
        water_activity: Liquid water activity ``a_w`` (default ``1.0``).
        water_phase: ``"auto"`` (stable phase), ``"liquid"`` (liquid/supercooled water),
            or ``"ice"`` (ice Ih).

    Returns:
        ``Delta mu_w^(beta - W)(T, P)`` [kJ/mol].
    """
    if water_phase == "liquid":
        return delta_mu_beta_L(T, P_Pa, structure, water_activity=water_activity)
    if water_phase == "ice":
        return delta_mu_beta_ice(T, P_Pa, structure)
    if water_phase == "auto":
        return max(
            delta_mu_beta_L(T, P_Pa, structure, water_activity=water_activity),
            delta_mu_beta_ice(T, P_Pa, structure),
        )
    raise ValueError(
        f"Unknown water_phase {water_phase!r}; expected 'auto', 'liquid', or 'ice'."
    )


def active_water_phase(
    T: float,
    P_Pa: float,
    structure: StructureParams = SI_PP72,
    water_activity: float = 1.0,
) -> Literal["liquid", "ice"]:
    """Return the thermodynamically stable pure water phase (``'liquid'`` or ``'ice'``) at ``(T, P)``."""
    dmu_L = delta_mu_beta_L(T, P_Pa, structure, water_activity=water_activity)
    dmu_ice = delta_mu_beta_ice(T, P_Pa, structure)
    return "ice" if dmu_ice >= dmu_L else "liquid"


def ice_melting_temperature(
    P_Pa: float,
    structure: StructureParams = SI_PP72,
    water_activity: float = 1.0,
    T_min: float = 200.0,
    T_max: float = 280.0,
) -> float:
    """Solve for the ice Ih--liquid water melting temperature ``T_ice(P, a_w)`` [K].

    Finds the temperature where ``Delta mu_w^(beta - L) == Delta mu_w^(beta - ice)``,
    which is independent of ``dmu0`` and ``dh0_ice`` and depends only on the water
    fusion enthalpy, heat-capacity difference, volume change ``V_ice - V_L``, and ``a_w``.
    """

    def diff(T: float) -> float:
        return delta_mu_beta_L(
            T, P_Pa, structure, water_activity=water_activity
        ) - delta_mu_beta_ice(T, P_Pa, structure)

    return float(brentq(diff, T_min, T_max, xtol=1e-10, rtol=1e-12))


__all__ = [
    "T0_REF",
    "WaterPhase",
    "delta_mu_beta_L",
    "delta_mu_beta_ice",
    "delta_mu_beta_water",
    "active_water_phase",
    "ice_melting_temperature",
]
