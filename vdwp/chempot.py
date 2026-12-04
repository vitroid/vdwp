"""Chemical potential contributions for ideal gases and molecular degrees of freedom."""

from __future__ import annotations

from logging import DEBUG, basicConfig, getLogger
from typing import Any, overload

import numpy as np
from numpy.typing import NDArray

from vdwp import physconst as pc
from vdwp.decorators import deprecated_alias

FloatArray = NDArray[np.floating[Any]]
FloatOrArray = float | FloatArray


@overload
def translational_contribution_to_chemical_potential(
    temperature: float, mass: float
) -> float: ...
@overload
def translational_contribution_to_chemical_potential(
    temperature: FloatArray, mass: float
) -> FloatArray: ...
def translational_contribution_to_chemical_potential(
    temperature: FloatOrArray, mass: float
) -> FloatOrArray:
    """Translational thermal de Broglie contribution to chemical potential [kJ/mol].

    Args:
        temperature: Temperature [K] (scalar or array).
        mass: Molecular mass [g/mol].

    Returns:
        Translational contribution [kJ/mol].
    """
    val = (
        -pc.NkB
        * temperature
        * 1.5
        * np.log(mass * 0.001 / pc.NA * 2.0 * np.pi * pc.kB * temperature / pc.h**2)
    )
    return float(val) if np.ndim(temperature) == 0 else np.asarray(val, dtype=float)


@deprecated_alias("translational_contribution_to_chemical_potential")
def Avalue(temperature: FloatOrArray, mass: float) -> FloatOrArray:
    raise NotImplementedError


@overload
def rotational_contribution_to_chemical_potential(
    temperature: float, ixx: float, iyy: float, izz: float
) -> float: ...
@overload
def rotational_contribution_to_chemical_potential(
    temperature: FloatArray, ixx: float, iyy: float, izz: float
) -> FloatArray: ...
def rotational_contribution_to_chemical_potential(
    temperature: FloatOrArray, ixx: float, iyy: float, izz: float
) -> FloatOrArray:
    """Rotational contribution to chemical potential for a non-linear molecule [kJ/mol].

    Args:
        temperature: Temperature [K].
        ixx, iyy, izz: Principal moments of inertia [(g/mol) * AA^2].

    Returns:
        Rotational contribution [kJ/mol].
    """
    unit = (0.001 / pc.NA) * (1e-10**2)
    ixx_si = ixx * unit
    iyy_si = iyy * unit
    izz_si = izz * unit
    val = (
        -pc.NkB
        * temperature
        * (
            0.5 * np.log(ixx_si * iyy_si * izz_si)
            + 1.5 * np.log(2.0 * np.pi * pc.kB * temperature / pc.h**2)
        )
    )
    return float(val) if np.ndim(temperature) == 0 else np.asarray(val, dtype=float)


@deprecated_alias("rotational_contribution_to_chemical_potential")
def Cvalue(
    temperature: FloatOrArray, ixx: float, iyy: float, izz: float
) -> FloatOrArray:
    raise NotImplementedError


@overload
def linear_molecule_rotational_contribution(
    temperature: float, ixx: float
) -> float: ...
@overload
def linear_molecule_rotational_contribution(
    temperature: FloatArray, ixx: float
) -> FloatArray: ...
def linear_molecule_rotational_contribution(
    temperature: FloatOrArray, ixx: float
) -> FloatOrArray:
    """Rotational contribution to chemical potential for a linear molecule [kJ/mol].

    Args:
        temperature: Temperature [K].
        ixx: Moment of inertia [(g/mol) * AA^2].

    Returns:
        Rotational contribution [kJ/mol].
    """
    ixx_si = ixx * (0.001 / pc.NA) * (1e-10**2)
    val = (
        -pc.NkB
        * temperature
        * (np.log(ixx_si) + np.log(2.0 * np.pi * pc.kB * temperature / pc.h**2))
    )
    return float(val) if np.ndim(temperature) == 0 else np.asarray(val, dtype=float)


@deprecated_alias("linear_molecule_rotational_contribution")
def Cvalue2(temperature: FloatOrArray, ixx: float) -> FloatOrArray:
    raise NotImplementedError


@overload
def symmetry_correction_to_chemical_potential(
    temperature: float, symmetry_number: float
) -> float: ...
@overload
def symmetry_correction_to_chemical_potential(
    temperature: FloatArray, symmetry_number: float
) -> FloatArray: ...
def symmetry_correction_to_chemical_potential(
    temperature: FloatOrArray, symmetry_number: float
) -> FloatOrArray:
    """Rotational symmetry-number correction ``+RT ln(sigma_sym)`` [kJ/mol].

    Args:
        temperature: Temperature [K].
        symmetry_number: Number of indistinguishable molecular orientations.

    Returns:
        Symmetry correction [kJ/mol].
    """
    val = pc.NkB * temperature * np.log(symmetry_number)
    return float(val) if np.ndim(temperature) == 0 else np.asarray(val, dtype=float)


@deprecated_alias("symmetry_correction_to_chemical_potential")
def SymmetryFix(temperature: FloatOrArray, symmetry: float) -> FloatOrArray:
    raise NotImplementedError


@overload
def phase_space_integration_correction(
    temperature: float, degrees_of_freedom: int
) -> float: ...
@overload
def phase_space_integration_correction(
    temperature: FloatArray, degrees_of_freedom: int
) -> FloatArray: ...
def phase_space_integration_correction(
    temperature: FloatOrArray, degrees_of_freedom: int
) -> FloatOrArray:
    """Orientational phase-space volume correction for free-gas integration [kJ/mol].

    Args:
        temperature: Temperature [K].
        degrees_of_freedom: Rotational angular dimension (0: monatomic, 1: linear, 3: non-linear).

    Returns:
        Correction [kJ/mol] (``-RT ln(8 pi^2)`` for 3, ``-RT ln(4 pi)`` for 1, ``0`` otherwise).
    """
    if degrees_of_freedom == 3:
        val = -pc.NkB * temperature * np.log(8.0 * np.pi**2)
    elif degrees_of_freedom == 1:
        val = -pc.NkB * temperature * np.log(4.0 * np.pi)
    else:
        return 0.0 if np.ndim(temperature) == 0 else np.zeros_like(temperature, dtype=float)
    return float(val) if np.ndim(temperature) == 0 else np.asarray(val, dtype=float)


@deprecated_alias("phase_space_integration_correction")
def IntegrationFixMinus(
    temperature: FloatOrArray, dimension: int
) -> FloatOrArray:
    raise NotImplementedError


@overload
def molecular_chemical_potential_corrections(
    temperature: float,
    mass: float,
    symmetry_number: float,
    moment_of_inertia: tuple[float, float, float],
    debug: bool = False,
) -> float: ...
@overload
def molecular_chemical_potential_corrections(
    temperature: FloatArray,
    mass: float,
    symmetry_number: float,
    moment_of_inertia: tuple[float, float, float],
    debug: bool = False,
) -> FloatArray: ...
def molecular_chemical_potential_corrections(
    temperature: FloatOrArray,
    mass: float,
    symmetry_number: float,
    moment_of_inertia: tuple[float, float, float],
    debug: bool = False,
) -> FloatOrArray:
    """Combined translational, rotational, and symmetry contributions [kJ/mol].

    Args:
        temperature: Temperature [K].
        mass: Molecular mass [g/mol].
        symmetry_number: Rotational symmetry number.
        moment_of_inertia: Principal moments of inertia ``(ixx, iyy, izz)`` in ``(g/mol) * AA^2``.
        debug: Emit debug logs if True.

    Returns:
        Combined kinetic/steric correction [kJ/mol].
    """
    logger = getLogger(__name__)
    ixx, iyy, izz = moment_of_inertia
    trans = translational_contribution_to_chemical_potential(temperature, mass)
    if ixx == 0.0:
        if debug:
            logger.debug("%s\tTemperature", temperature)
            logger.debug("%s\tTranslational contribution", trans)
        return trans
    if izz == 0.0:
        rot = symmetry_correction_to_chemical_potential(
            temperature, symmetry_number
        ) + linear_molecule_rotational_contribution(temperature, ixx)
        if debug:
            logger.debug("%s\tTemperature", temperature)
            logger.debug("%s\tTranslational contribution", trans)
            logger.debug("%s\tRotational contribution", rot)
        return trans + rot

    rot = symmetry_correction_to_chemical_potential(
        temperature, symmetry_number
    ) + rotational_contribution_to_chemical_potential(temperature, ixx, iyy, izz)
    if debug:
        logger.debug("%s\tTemperature", temperature)
        logger.debug("%s\tTranslational contribution", trans)
        logger.debug("%s\tRotational contribution", rot)
    return trans + rot


@deprecated_alias("molecular_chemical_potential_corrections")
def StericFix(
    temperature: FloatOrArray,
    mass: float,
    symmetry: float,
    moment_of_inertia: tuple[float, float, float],
    debug: bool = False,
) -> FloatOrArray:
    raise NotImplementedError


@overload
def ideal_gas_chemical_potential(temperature: float, pressure: float) -> float: ...
@overload
def ideal_gas_chemical_potential(
    temperature: FloatArray, pressure: FloatOrArray
) -> FloatArray: ...
@overload
def ideal_gas_chemical_potential(
    temperature: FloatOrArray, pressure: FloatArray
) -> FloatArray: ...
def ideal_gas_chemical_potential(
    temperature: FloatOrArray, pressure: FloatOrArray
) -> FloatOrArray:
    """Configurational chemical potential of an ideal gas ``-RT ln(k_B T / P)`` [kJ/mol].

    Passing fugacity ``f`` [Pa] in place of ``pressure`` yields the exact
    real-gas configurational chemical potential compatible with ``vdwp.ljd``.

    Args:
        temperature: Temperature [K].
        pressure: Pressure or fugacity [Pa].

    Returns:
        Configurational chemical potential [kJ/mol].
    """
    val = -pc.NkB * temperature * np.log(pc.kB * temperature / pressure)
    if np.ndim(temperature) == 0 and np.ndim(pressure) == 0:
        return float(val)
    return np.asarray(val, dtype=float)


@deprecated_alias("ideal_gas_chemical_potential")
def chempot(temperature: FloatOrArray, pressure: FloatOrArray) -> FloatOrArray:
    raise NotImplementedError


def test() -> None:
    from vdwp import antoine

    basicConfig(level=DEBUG)
    logger = getLogger(__name__)
    A, B, C = antoine.WATER_ANTOINE_ABC
    for T in range(273, 293):
        logger.debug(
            "%s",
            [
                T,
                ideal_gas_chemical_potential(float(T), pc.ATM_TO_PA)
                + translational_contribution_to_chemical_potential(float(T), 16.0),
                ideal_gas_chemical_potential(
                    float(T), antoine.calculate_vapor_pressure(float(T), A, B, C)
                ),
            ],
        )


if __name__ == "__main__":
    test()
