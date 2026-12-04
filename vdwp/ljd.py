"""Lennard-Jones--Devonshire (Kihara) spherical cell potential and cage integration."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, overload

import numpy as np
from numpy.typing import NDArray

from vdwp import physconst as pc
from vdwp.decorators import deprecated

FloatArray = NDArray[np.floating[Any]]
FloatOrArray = float | FloatArray
ShellSpec = Mapping[float, int] | Sequence[tuple[float, int]]


@overload
def cellpotential(
    r: float,
    sigma: float,
    epsilon: float,
    z: int,
    R: float,
    a: float = 0.0,
) -> float: ...
@overload
def cellpotential(
    r: FloatArray,
    sigma: float,
    epsilon: float,
    z: int,
    R: float,
    a: float = 0.0,
) -> FloatArray: ...
def cellpotential(
    r: FloatOrArray,
    sigma: float,
    epsilon: float,
    z: int,
    R: float,
    a: float = 0.0,
) -> FloatOrArray:
    """Lennard-Jones--Devonshire (Kihara) spherical shell cell potential ``w(r)``.

    Args:
        r: Radial distance of guest from cavity center [AA] (``0 <= r < R - a``).
        sigma: Kihara/LJ distance parameter [AA].
        epsilon: Well depth in energy units (e.g. [kJ/mol]).
        z: Coordination number (number of water molecules on the shell).
        R: Shell radius [AA].
        a: Kihara hard-core radius [AA] (``0.0`` for pure Lennard-Jones).

    Returns:
        Cell potential ``w(r)`` in the same energy units as ``epsilon``.
    """
    r_arr = np.asarray(r, dtype=float)
    zero_mask = r_arr == 0.0
    r_safe = np.where(zero_mask, 1.0, r_arr)

    def delta(N: int) -> FloatArray:
        return (
            (1.0 - r_safe / R - a / R) ** (-N) - (1.0 + r_safe / R - a / R) ** (-N)
        ) / N

    ans = (
        2.0
        * z
        * epsilon
        * (
            sigma**12 / (R**11 * r_safe) * (delta(10) + a * delta(11) / R)
            - sigma**6 / (R**5 * r_safe) * (delta(4) + a * delta(5) / R)
        )
    )
    if np.any(zero_mask):
        w0 = 4.0 * z * epsilon * ((sigma / (R - a)) ** 12 - (sigma / (R - a)) ** 6)
        ans = np.where(zero_mask, w0, ans)
    return float(ans) if np.ndim(r) == 0 else np.asarray(ans, dtype=float)


def _normalize_shells(shells: ShellSpec) -> list[tuple[float, int]]:
    if isinstance(shells, Mapping):
        return [(float(R), int(z)) for R, z in shells.items()]
    return [(float(R), int(z)) for R, z in shells]


def cage_free_energy_multishell(
    shells: ShellSpec,
    sigma: float,
    epsilon: float,
    beta: float,
    a: float = 0.0,
    n: int = 500,
) -> float:
    """Configurational cage free energy ``f_c`` [kJ/mol] for a multi-shell LJD cavity.

    Computes
    ``f_c = -(1/beta) * ln(4 pi * int_0^{R_min - a} exp(-beta * w(r)) r^2 dr * 1e-30)``
    with minimum-potential shifting to prevent overflow/underflow.

    Args:
        shells: Shell specification as ``{R: z}`` mapping or ``[(R, z), ...]`` sequence.
        sigma: Kihara/LJ sigma [AA].
        epsilon: Well depth [kJ/mol].
        beta: Inverse thermal energy ``1 / (R_gas * T)`` [mol/kJ].
        a: Kihara hard-core radius [AA] (default ``0.0``).
        n: Number of radial quadrature points (default ``500``).

    Returns:
        Configurational cage free energy ``f_c`` [kJ/mol] (with volume in m^3).
    """
    shell_list = _normalize_shells(shells)
    if not shell_list:
        raise ValueError("shells must contain at least one (R, z) pair.")

    r_min_shell = min(R for R, _ in shell_list)
    r_max = r_min_shell - a
    if r_max <= 0.0:
        raise ValueError(
            f"Minimum shell radius ({r_min_shell}) must be greater than hard-core radius a ({a})."
        )

    r = np.linspace(0.0, r_max, n)
    dr = float(r[1] - r[0])
    r1 = r[1:-1]
    cp1 = np.zeros_like(r1)
    for R, z in shell_list:
        cp1 += cellpotential(r1, sigma, epsilon, z, R, a=a)

    cp_min = float(np.min(cp1))
    integrand = np.zeros(n, dtype=float)
    integrand[1:-1] = np.exp(-beta * (cp1 - cp_min)) * (r1**2)
    integral_m3 = 4.0 * np.pi * float(np.trapezoid(integrand, dx=dr)) * 1e-30
    return float(cp_min - np.log(integral_m3) / beta)


def cage_free_energy(
    R: float,
    z: int,
    sigma: float,
    epsilon: float,
    beta: float,
    a: float = 0.0,
    n: int = 500,
) -> float:
    """Configurational cage free energy ``f_c`` [kJ/mol] for a 1-shell LJD cavity.

    Args:
        R: Cavity radius [AA].
        z: Coordination number (number of wall water molecules).
        sigma: Kihara/LJ sigma [AA].
        epsilon: Well depth [kJ/mol].
        beta: Inverse thermal energy ``1 / (R_gas * T)`` [mol/kJ].
        a: Kihara hard-core radius [AA] (default ``0.0``).
        n: Number of radial quadrature points (default ``500``).

    Returns:
        Configurational cage free energy ``f_c`` [kJ/mol].
    """
    return cage_free_energy_multishell([(R, z)], sigma, epsilon, beta, a=a, n=n)


def langmuir_constant_multishell(
    shells: ShellSpec,
    sigma: float,
    epsilon_k: float,
    temperature: float,
    a: float = 0.0,
    n: int = 500,
) -> float:
    """Langmuir adsorption constant ``C(T)`` [Pa^-1] for a multi-shell LJD cavity.

    Args:
        shells: Shell specification as ``{R: z}`` mapping or ``[(R, z), ...]``.
        sigma: Kihara/LJ sigma [AA].
        epsilon_k: Potential well depth ``epsilon / k_B`` [K].
        temperature: Temperature [K].
        a: Kihara hard-core radius [AA] (default ``0.0``).
        n: Number of radial quadrature points (default ``500``).

    Returns:
        Langmuir constant ``C(T) = (1 / (k_B T)) * exp(-beta * f_c)`` [Pa^-1].
    """
    beta = 1.0 / (pc.NkB * temperature)
    fc = cage_free_energy_multishell(shells, sigma, epsilon_k * pc.NkB, beta, a=a, n=n)
    return float(np.exp(-beta * fc) / (pc.kB * temperature))


def langmuir_constant(
    R: float,
    z: int,
    sigma: float,
    epsilon_k: float,
    temperature: float,
    a: float = 0.0,
    n: int = 500,
) -> float:
    """Langmuir adsorption constant ``C(T)`` [Pa^-1] for a 1-shell LJD cavity."""
    return langmuir_constant_multishell([(R, z)], sigma, epsilon_k, temperature, a=a, n=n)


# Backward-compatible names from legacy ljd/ljd.py
def fvalue2(
    R: float,
    z: int,
    sigma: float,
    epsilon: float,
    beta: float,
    a: float = 0.0,
    n: int = 500,
) -> float:
    """Alias of ``cage_free_energy`` kept for backward compatibility."""
    return cage_free_energy(R, z, sigma, epsilon, beta, a=a, n=n)


@deprecated(cage_free_energy_multishell)
def fvalue(
    Rz: Mapping[float, int],
    sigma: float,
    epsilon: float,
    beta: float,
    plt: Any = None,
    a: float = 0.0,
    n: int = 500,
) -> float:
    """Deprecated alias of ``cage_free_energy_multishell`` (optional ``plt`` debug plot)."""
    if plt is not None:
        r_max = min(Rz.keys()) - a
        r1 = np.linspace(0.0, r_max, n)[1:-1]
        cp1 = np.zeros_like(r1)
        for R, z in Rz.items():
            cp1 += cellpotential(r1, sigma, epsilon, z, R, a=a)
        plt.plot(r1, cp1 * beta)
    return cage_free_energy_multishell(Rz, sigma, epsilon, beta, a=a, n=n)


__all__ = [
    "ShellSpec",
    "cellpotential",
    "cage_free_energy",
    "cage_free_energy_multishell",
    "langmuir_constant",
    "langmuir_constant_multishell",
    "fvalue2",
    "fvalue",
]
