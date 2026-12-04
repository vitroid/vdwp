"""Physical constants used throughout the vdwp package (CODATA 2018 SI values)."""

from __future__ import annotations

# Standard atmosphere [Pa]
ATM_TO_PA: float = 101325.0

# Fundamental constants (SI exact since 2019 redefinition)
kB: float = 1.380649e-23            # Boltzmann constant [J / K]
NA: float = 6.02214076e23           # Avogadro constant [mol^-1]
h: float = 6.62607015e-34           # Planck constant [J s]
cc: float = 2.99792458e10           # Speed of light [cm / s] (for wavenumber cm^-1)

# Derived molar constants
R_J: float = kB * NA                # Gas constant [J / (mol K)]
NkB: float = R_J * 1e-3             # Gas constant [kJ / (mol K)]
R_KJ: float = NkB                   # Alias for NkB [kJ / (mol K)]
J2K: float = 1.0 / R_J              # Conversion factor [mol K / J]

# Legacy constant retained for backward compatibility
MassMe: float = 16e-3               # Molar mass of methane [kg / mol]
