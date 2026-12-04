"""Reference empty-hydrate chemical potential differences (Parrish--Prausnitz / Holder)."""

from __future__ import annotations

import numpy as np

from vdwp import physconst as pc
from vdwp.models import SI_PP72, StructureParams

T0_REF: float = 273.15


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


__all__ = [
    "T0_REF",
    "delta_mu_beta_L",
    "delta_mu_beta_ice",
]
