"""Typed thermodynamic parameter dataclasses and standard literature presets."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Hashable

from vdwp import crystals

CageId = int | str


@dataclass(frozen=True)
class GuestParams:
    """Kihara potential and equation-of-state critical properties for a guest molecule.

    Attributes:
        name: Human-readable chemical formula or label (e.g. ``"CH4"``).
        a: Kihara hard-core radius [AA] (set ``0.0`` for pure Lennard-Jones).
        sigma: Kihara/LJ distance parameter [AA].
        eps_k: Potential well depth ``epsilon / k_B`` [K].
        Tc: Critical temperature [K].
        Pc: Critical pressure [Pa].
        omega: Pitzer acentric factor [-].
    """

    name: str
    a: float
    sigma: float
    eps_k: float
    Tc: float
    Pc: float
    omega: float


@dataclass(frozen=True)
class StructureParams:
    """Empty-hydrate reference thermodynamics and LJD cage geometry for a crystal structure.

    Supports both single-shell cavities (via ``radii`` and ``nmemb``) and optional
    multi-shell cavities (via ``shells`` mapping ``cage_id -> [(R_1, z_1), ...]``).

    Attributes:
        name: Structure label (e.g. ``"sI"``, ``"sII"``, ``"sH"``).
        nw: Number of water molecules per unit cell.
        cage_counts: Mapping ``{cage_id: count_per_unit_cell}``.
        radii: 1-shell cavity radii ``{cage_id: R [AA]}``.
        nmemb: 1-shell coordination numbers ``{cage_id: z}``.
        dmu0: ``Delta mu_w^(beta - ice)`` at ``T0 = 273.15 K, P0 = 0`` [kJ/mol].
        dh0_ice: ``Delta h_w^(beta - ice)`` at ``T0`` [kJ/mol].
        dh_fus: Enthalpy of fusion of ice (``L - ice``) at ``T0`` [kJ/mol].
        dV_beta_L: Molar volume difference ``Delta V_w^(beta - L)`` [cm^3/mol].
        a_cp: Constant term of ``Delta C_p^(beta - L)`` [kJ/(mol K)].
        b_cp: Linear temperature coefficient of ``Delta C_p^(beta - L)`` [kJ/(mol K^2)].
        dV_beta_ice: Molar volume difference ``Delta V_w^(beta - ice)`` [cm^3/mol].
        vdwp_key: Optional key in ``vdwp.crystals.cage_components`` (e.g. ``"CS1"``).
        shells: Optional multi-shell geometry ``{cage_id: [(R [AA], z), ...]}``.
            When provided for a cage, overrides the 1-shell ``(radii[cage], nmemb[cage])``.
    """

    name: str
    nw: float
    cage_counts: Mapping[CageId, float]
    radii: Mapping[CageId, float]
    nmemb: Mapping[CageId, int]
    dmu0: float
    dh0_ice: float
    dh_fus: float
    dV_beta_L: float
    a_cp: float
    b_cp: float
    dV_beta_ice: float = 3.0
    vdwp_key: str | None = None
    shells: Mapping[CageId, Sequence[tuple[float, int]]] | None = None

    def cage_shells(self, cage: CageId) -> list[tuple[float, int]]:
        """Return ``[(R [AA], z), ...]`` shells for a given cage identifier."""
        if self.shells is not None and cage in self.shells:
            return list(self.shells[cage])
        return [(float(self.radii[cage]), int(self.nmemb[cage]))]

    @property
    def stoichiometric_ratio(self) -> float:
        """Maximum possible guest-to-water molar ratio ``sum(N_i) / N_w``."""
        return float(sum(self.cage_counts.values()) / self.nw)


# ---------------------------------------------------------------------------
# Standard literature guest presets (Parrish & Prausnitz, 1972; NIST criticals)
# ---------------------------------------------------------------------------

METHANE_PP72 = GuestParams(
    name="CH4",
    a=0.3834,
    sigma=3.1650,
    eps_k=154.54,
    Tc=190.564,
    Pc=4.5992e6,
    omega=0.0115,
)

ETHANE_PP72 = GuestParams(
    name="C2H6",
    a=0.5651,
    sigma=3.2641,
    eps_k=176.40,
    Tc=305.32,
    Pc=4.872e6,
    omega=0.0995,
)

PROPANE_PP72 = GuestParams(
    name="C3H8",
    a=0.6502,
    sigma=3.4167,
    eps_k=192.86,
    Tc=369.83,
    Pc=4.248e6,
    omega=0.1523,
)

CO2_PP72 = GuestParams(
    name="CO2",
    a=0.6805,
    sigma=2.9818,
    eps_k=168.77,
    Tc=304.13,
    Pc=7.377e6,
    omega=0.2239,
)

# ---------------------------------------------------------------------------
# Standard literature structure presets (Parrish & Prausnitz, 1972; Mehta & Sloan)
# ---------------------------------------------------------------------------

SI_PP72 = StructureParams(
    name="sI",
    vdwp_key="CS1",
    nw=46.0,
    cage_counts={12: 2.0, 14: 6.0},
    radii={12: 3.95, 14: 4.30},
    nmemb={12: 20, 14: 24},
    dmu0=1.264,
    dh0_ice=1.150,
    dh_fus=6.008,
    dV_beta_L=4.6,
    dV_beta_ice=3.0,
    a_cp=-38.12e-3,
    b_cp=0.141e-3,
)

SII_PP72 = StructureParams(
    name="sII",
    vdwp_key="CS2",
    nw=136.0,
    cage_counts={12: 16.0, 16: 8.0},
    radii={12: 3.91, 16: 4.73},
    nmemb={12: 20, 16: 28},
    dmu0=0.8838,
    dh0_ice=0.808,
    dh_fus=6.008,
    dV_beta_L=5.0,
    dV_beta_ice=3.4,
    a_cp=-38.12e-3,
    b_cp=0.141e-3,
)

# Structure H (sH / HS3) 1-shell cavity geometry (Mehta & Sloan, 1994 / Klauda & Sandler, 2000)
SH_MS94 = StructureParams(
    name="sH",
    vdwp_key="HS3",
    nw=34.0,
    cage_counts={"5^12": 3.0, "4^3 5^6 6^3": 2.0, "5^12 6^8": 1.0},
    radii={"5^12": 3.91, "4^3 5^6 6^3": 4.06, "5^12 6^8": 5.71},
    nmemb={"5^12": 20, "4^3 5^6 6^3": 20, "5^12 6^8": 36},
    dmu0=1.188,
    dh0_ice=1.150,
    dh_fus=6.008,
    dV_beta_L=5.4,
    dV_beta_ice=3.8,
    a_cp=-38.12e-3,
    b_cp=0.141e-3,
)

# ---------------------------------------------------------------------------
# Standard literature guest presets (Sloan & Koh, 2008 / Ballard & Sloan, 2000)
# ---------------------------------------------------------------------------

METHANE_SK08 = GuestParams(
    name="CH4",
    a=0.3834,
    sigma=3.1439,
    eps_k=155.59,
    Tc=190.564,
    Pc=4.5992e6,
    omega=0.0115,
)

ETHANE_SK08 = GuestParams(
    name="C2H6",
    a=0.5651,
    sigma=3.2469,
    eps_k=188.18,
    Tc=305.32,
    Pc=4.872e6,
    omega=0.0995,
)

PROPANE_SK08 = GuestParams(
    name="C3H8",
    a=0.6502,
    sigma=3.3093,
    eps_k=203.31,
    Tc=369.83,
    Pc=4.248e6,
    omega=0.1523,
)

# ---------------------------------------------------------------------------
# Crystallographic 3-shell oxygen subshells (genice2 CS1 a_0=12.03 AA, CS2 a_0=17.31 AA)
# ---------------------------------------------------------------------------

SHELLS_SI_3SHELL: dict[CageId, tuple[tuple[float, int], ...]] = {
    # 5^12 cage: 20 (1st) + 20 (2nd) + 36 (3rd) = 76 waters (R < 8.6 AA)
    12: (
        (3.8121, 8), (3.9798, 12),
        (6.6062, 8), (6.7250, 12),
        (7.9201, 24), (8.4212, 12),
    ),
    # 5^12 6^2 cage: 24 (1st) + 24 (2nd) + 32 (3rd) = 80 waters (R < 8.7 AA)
    14: (
        (4.0302, 8), (4.2532, 4), (4.4768, 8), (4.6716, 4),
        (6.8205, 8), (7.0259, 4), (7.2560, 8), (7.4487, 4),
        (8.1195, 8), (8.1637, 4), (8.3354, 8), (8.5065, 4), (8.5437, 8),
    ),
}

SHELLS_SII_3SHELL: dict[CageId, tuple[tuple[float, int], ...]] = {
    # 5^12 cage: 20 (1st) + 20 (2nd) + 24 (3rd) = 64 waters (R < 8.5 AA)
    12: (
        (3.7477, 2), (3.8536, 6), (3.9601, 12),
        (6.5348, 2), (6.6312, 6), (6.7252, 12),
        (7.8132, 6), (7.8680, 6), (7.8931, 12),
    ),
    # 5^12 6^4 cage: 28 (1st) + 28 (2nd) + 42 (3rd) = 98 waters (R < 9.2 AA)
    16: (
        (4.6158, 12), (4.7083, 4), (4.7257, 12),
        (7.4042, 12), (7.4954, 4), (7.5152, 12),
        (8.6550, 6), (8.8248, 12), (8.8253, 24),
    ),
}

_GAP_TIP4P_SI_SII: float = crystals.mu_e["CS1"] - crystals.mu_e["CS2"]

SI_3SHELL_SK08 = replace(
    SI_PP72,
    dmu0=1.297,
    dh0_ice=1.389,
    shells=SHELLS_SI_3SHELL,
)

SII_3SHELL_SK08 = replace(
    SII_PP72,
    dmu0=1.297 - _GAP_TIP4P_SI_SII,
    dh0_ice=1.389 - _GAP_TIP4P_SI_SII,
    shells=SHELLS_SII_3SHELL,
)

__all__ = [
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
]
