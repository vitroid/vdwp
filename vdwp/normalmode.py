"""Vibrational free energy from normal-mode frequency distributions."""

from __future__ import annotations

from os import PathLike

import numpy as np

from vdwp import physconst as pc


def FreeEnergyOfVibration(nmafile: str | PathLike[str], Temp: float) -> float:
    """Compute classical harmonic vibrational free energy [kJ/mol] per water molecule.

    Args:
        nmafile: Path to a two-column whitespace file of ``(wavenumber_cm-1, weight)``.
        Temp: Temperature [K].

    Returns:
        Vibrational Helmholtz free energy [kJ/mol].
    """
    total = 0.0
    wsum = 0.0
    dof = 6.0
    beta_J = 1.0 / (pc.kB * Temp)
    with open(nmafile, "r", encoding="utf-8") as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            bin_str, weight_str = stripped.split()
            omega = float(bin_str)
            weight = float(weight_str)
            total += weight * pc.NkB * Temp * float(np.log(beta_J * pc.h * omega * pc.cc))
            wsum += weight
    return float(total * dof / wsum)
