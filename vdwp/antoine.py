"""Antoine vapor pressure equation and chemical potential helpers."""

from __future__ import annotations

import math

from vdwp import physconst as pc
from vdwp.decorators import deprecated_alias

# Antoine coefficients from NIST WebBook (bar-based -> converted via 101325 Pa/atm
# as in the original vdwp convention; valid 273..303 K for water).
WATER_ANTOINE_ABC: tuple[float, float, float] = (5.40221, 1838.675, -31.737)


def calculate_vapor_pressure(T: float, A: float, B: float, C: float) -> float:
    """Calculate vapor pressure [Pa] using the Antoine equation.

    Args:
        T: Temperature [K].
        A: Antoine A coefficient.
        B: Antoine B coefficient [K].
        C: Antoine C coefficient [K].

    Returns:
        Vapor pressure [Pa].
    """
    return float(10.0 ** (A - B / (C + T)) * pc.ATM_TO_PA)


@deprecated_alias("calculate_vapor_pressure")
def VaporPressure(T: float, A: float, B: float, C: float) -> float:
    raise NotImplementedError


def calculate_chemical_potential_for_polyatomic(
    T: float, A: float, B: float, C: float
) -> float:
    """Calculate relative chemical potential [kJ/mol] for a polyatomic liquid
    using its Antoine vapor pressure.

    Args:
        T: Temperature [K].
        A: Antoine A coefficient.
        B: Antoine B coefficient [K].
        C: Antoine C coefficient [K].

    Returns:
        Relative chemical potential [kJ/mol].
    """
    return float(-pc.NkB * T * (4.0 * math.log(T) + (-A + B / (C + T)) * math.log(10.0)))


@deprecated_alias("calculate_chemical_potential_for_polyatomic")
def ChemicalPotentialPolyatomic(T: float, A: float, B: float, C: float) -> float:
    raise NotImplementedError


def calculate_chemical_potential_of_water(T: float) -> float:
    """Calculate relative chemical potential of liquid water [kJ/mol] via Antoine's equation.

    Args:
        T: Temperature [K] (accurate for 273..303 K).

    Returns:
        Relative chemical potential of liquid water [kJ/mol].
    """
    A, B, C = WATER_ANTOINE_ABC
    return calculate_chemical_potential_for_polyatomic(T, A, B, C)


@deprecated_alias("calculate_chemical_potential_of_water")
def ChemicalPotentialOfWater(T: float) -> float:
    raise NotImplementedError
