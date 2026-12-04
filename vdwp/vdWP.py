"""Core van der Waals--Platteeuw (vdWP) occupancy and chemical potential functions."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, Hashable, TypeVar

import numpy as np
from numpy.typing import NDArray

from vdwp import crystals
from vdwp import physconst as pc
from vdwp.decorators import deprecated_alias

CageKey = TypeVar("CageKey", bound=Hashable)
FloatArray = NDArray[np.floating[Any]]
FloatOrArray = float | FloatArray


def calculate_cage_occupancy(
    mu: FloatOrArray,
    f: Mapping[CageKey, FloatOrArray],
    temperature: FloatOrArray,
) -> dict[CageKey, FloatOrArray]:
    """Calculate single-guest Langmuir cage occupancies ``theta_i``.

    Args:
        mu: Guest chemical potential [kJ/mol] (scalar or array matching ``temperature``).
        f: Mapping ``{cage_id: cage_free_energy [kJ/mol]}``.
        temperature: Temperature [K] (scalar or array).

    Returns:
        Mapping ``{cage_id: occupancy}`` with values in ``[0, 1]``.
    """
    beta = 1.0 / (pc.NkB * temperature)
    occ: dict[CageKey, FloatOrArray] = {}
    is_scalar = np.ndim(mu) == 0 and np.ndim(temperature) == 0
    for cage, f_cage in f.items():
        x = beta * (mu - f_cage)
        # Numerically stable sigmoid: exp(x) / (1 + exp(x)) = 1 / (1 + exp(-x))
        val = np.where(x >= 0.0, 1.0 / (1.0 + np.exp(-x)), np.exp(x) / (1.0 + np.exp(x)))
        occ[cage] = float(val) if (is_scalar and np.ndim(f_cage) == 0) else np.asarray(val, dtype=float)
    return occ


@deprecated_alias("calculate_cage_occupancy")
def Occupancy(
    mu: FloatOrArray,
    f: Mapping[CageKey, FloatOrArray],
    Temp: FloatOrArray,
) -> dict[CageKey, FloatOrArray]:
    raise NotImplementedError


def calculate_cage_occupancies_mixture(
    mu_guests: Sequence[FloatOrArray],
    f_cages: Sequence[Mapping[CageKey, FloatOrArray]],
    temperature: FloatOrArray,
) -> dict[CageKey, list[FloatOrArray]]:
    """Calculate competitive multi-guest Langmuir occupancies ``theta_{i,k}``.

    Args:
        mu_guests: Sequence of guest chemical potentials ``[mu_1, mu_2, ...]`` [kJ/mol].
        f_cages: Sequence of per-guest cage free-energy dicts ``[f_c_1, f_c_2, ...]`` [kJ/mol].
        temperature: Temperature [K].

    Returns:
        Mapping ``{cage_id: [theta_{i,1}, theta_{i,2}, ...]}``.
    """
    if len(mu_guests) != len(f_cages):
        raise ValueError(
            f"Length mismatch: {len(mu_guests)} guest chemical potentials vs {len(f_cages)} cage dicts."
        )
    beta = 1.0 / (pc.NkB * temperature)
    all_cages: list[CageKey] = []
    for fc in f_cages:
        for cage in fc:
            if cage not in all_cages:
                all_cages.append(cage)

    result: dict[CageKey, list[FloatOrArray]] = {}
    for cage in all_cages:
        terms: list[FloatOrArray] = []
        denom: FloatOrArray = 1.0
        for mu_k, fc_k in zip(mu_guests, f_cages):
            if cage in fc_k:
                t_k = np.exp(beta * (mu_k - fc_k[cage]))
                terms.append(t_k)
                denom = denom + t_k
            else:
                terms.append(0.0)
        is_scalar = np.ndim(denom) == 0
        result[cage] = [
            float(t / denom) if is_scalar else np.asarray(t / denom, dtype=float)
            for t in terms
        ]
    return result


def calculate_chemical_potential_by_occupation(
    temperatures: FloatOrArray,
    f_c: Mapping[int, FloatOrArray] | Sequence[Mapping[int, FloatOrArray]],
    mu_guest: FloatOrArray | Sequence[FloatOrArray],
    structures: Sequence[str],
    cage_components: Mapping[str, tuple[float, Mapping[int, float]]] | None = None,
) -> dict[str, FloatOrArray]:
    """Calculate the vdWP stabilization term ``Delta mu_w^H`` [kJ/mol] per water molecule.

    Supports both single-guest inputs (a single dict ``f_c`` and scalar/array ``mu_guest``)
    and multi-guest mixtures (sequences of ``f_c`` dicts and ``mu_guest`` values).

    Args:
        temperatures: Temperature(s) [K].
        f_c: Cage free energy mapping ``{cage_id: f_i [kJ/mol]}`` (single guest)
            or sequence of such mappings (mixed gas).
        mu_guest: Guest chemical potential [kJ/mol] (single guest)
            or sequence of guest chemical potentials (mixed gas).
        structures: Sequence of structure names (e.g. ``["CS1", "CS2"]``).
        cage_components: Optional custom mapping ``{struct: (Nw, {cage: count})}``.
            Defaults to ``vdwp.crystals.cage_components``.

    Returns:
        Mapping ``{structure_name: Delta_mu_w_H [kJ/mol]}``.
    """
    comp_table = crystals.cage_components if cage_components is None else cage_components

    if isinstance(f_c, Mapping):
        f_list: Sequence[Mapping[int, FloatOrArray]] = [f_c]
        mu_list: Sequence[FloatOrArray] = [mu_guest]  # type: ignore[list-item]
    else:
        f_list = f_c
        mu_list = mu_guest  # type: ignore[assignment]

    is_scalar_T = np.ndim(temperatures) == 0
    T_arr = np.asarray(temperatures, dtype=float)
    beta = 1.0 / (pc.NkB * T_arr)

    delta_mu: dict[str, FloatOrArray] = {}
    for structure in structures:
        nw, cages = comp_table[structure]
        total = np.zeros_like(T_arr, dtype=float)
        for cage, count in cages.items():
            alpha = count / nw
            coeffs = -pc.NkB * T_arr * alpha
            sum0: Any = np.ones_like(T_arr, dtype=float)
            for f_dict, mu_k in zip(f_list, mu_list):
                if cage in f_dict:
                    sum0 = sum0 + np.exp(beta * (mu_k - f_dict[cage]))
            total = total + coeffs * np.log(sum0)
        delta_mu[structure] = float(total) if (is_scalar_T and total.ndim == 0) else total

    return delta_mu


@deprecated_alias("calculate_chemical_potential_by_occupation")
def ChemPotByOccupation(
    temperatures: FloatOrArray,
    f_c: Mapping[int, FloatOrArray] | Sequence[Mapping[int, FloatOrArray]],
    mu_guest: FloatOrArray | Sequence[FloatOrArray],
    structures: Sequence[str],
) -> dict[str, FloatOrArray]:
    raise NotImplementedError
