"""Rigid multi-site guest molecule definitions (including sigma-hole extra points)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from vdwp import physconst as pc

MolecularShape = Literal["monatomic", "linear", "nonlinear"]

# Abascal, Sanz, Fernandez, Vega, J. Chem. Phys. 122, 234511 (2005): TIP4P/Ice
TIP4PICE_SIGMA_OO = 3.1668  # AA
TIP4PICE_EPSILON_OO = 0.88211  # kJ/mol (106.1 K * R)


@dataclass(frozen=True)
class RigidMolecule:
    """Rigid multi-site guest molecule in its center-of-mass / principal-axis frame.

    Coordinates are in Angstrom, LJ sigma in Angstrom, LJ epsilon in kJ/mol,
    partial charges in elementary charge ``e``, and site masses in g/mol.
    """

    name: str
    site_names: tuple[str, ...]
    coords_aa: NDArray[np.float64]  # (N_s, 3) [AA]
    sigma_aa: NDArray[np.float64]  # (N_s,) [AA]
    epsilon_kj: NDArray[np.float64]  # (N_s,) [kJ/mol]
    charge_e: NDArray[np.float64]  # (N_s,) [e]
    mass_gmol: NDArray[np.float64]  # (N_s,) [g/mol]
    symmetry_number: int = 1
    shape: MolecularShape = "nonlinear"

    @property
    def n_sites(self) -> int:
        return int(self.coords_aa.shape[0])

    @property
    def max_site_radius_aa(self) -> float:
        return float(np.max(np.linalg.norm(self.coords_aa, axis=1)))

    @property
    def has_charges(self) -> bool:
        return bool(np.any(self.charge_e != 0.0))

    @property
    def lj_site_indices(self) -> NDArray[np.int64]:
        return np.where(self.epsilon_kj > 0.0)[0].astype(np.int64)

    @property
    def charge_site_indices(self) -> NDArray[np.int64]:
        return np.where(self.charge_e != 0.0)[0].astype(np.int64)

    def lorentz_berthelot_with_water(
        self,
        sigma_oo: float = TIP4PICE_SIGMA_OO,
        epsilon_oo: float = TIP4PICE_EPSILON_OO,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Return ``(c12, c6)`` per guest site for ``4*eps*(sig^12/r^12 - sig^6/r^6)``."""
        has_lj = self.epsilon_kj > 0.0
        sig_io = np.where(has_lj, 0.5 * (self.sigma_aa + sigma_oo), 0.0)
        eps_io = np.where(has_lj, np.sqrt(np.maximum(self.epsilon_kj, 0.0) * epsilon_oo), 0.0)
        c12 = 4.0 * eps_io * (sig_io**12)
        c6 = 4.0 * eps_io * (sig_io**6)
        return c12, c6


def build_rigid_molecule(
    name: str,
    sites: list[tuple[str, tuple[float, float, float], float, float, float, float]],
    symmetry_number: int = 1,
    center_on_com: bool = True,
) -> RigidMolecule:
    """Build a validated ``RigidMolecule`` from ``(label, (x,y,z), mass, sigma, eps_kJ, q)``."""
    site_names = tuple(s[0] for s in sites)
    coords = np.array([s[1] for s in sites], dtype=np.float64)
    masses = np.array([s[2] for s in sites], dtype=np.float64)
    sigmas = np.array([s[3] for s in sites], dtype=np.float64)
    epsilons = np.array([s[4] for s in sites], dtype=np.float64)
    charges = np.array([s[5] for s in sites], dtype=np.float64)

    net_q = float(np.sum(charges))
    if abs(net_q) > 1e-8:
        raise ValueError(f"Molecule {name!r} is not charge-neutral (sum q = {net_q:+.6e} e).")

    if center_on_com and float(np.sum(masses)) > 0.0:
        com = np.sum(masses[:, None] * coords, axis=0) / np.sum(masses)
        coords = coords - com

    radii = np.linalg.norm(coords, axis=1)
    if float(np.max(radii)) < 1e-8:
        shape: MolecularShape = "monatomic"
    else:
        _, svals, vh = np.linalg.svd(coords, full_matrices=False)
        if svals[1] < 1e-6 * max(svals[0], 1.0):
            shape = "linear"
            axis = vh[0]
            z_proj = coords @ axis
            coords = np.zeros_like(coords)
            coords[:, 2] = z_proj
        else:
            shape = "nonlinear"

    return RigidMolecule(
        name=name,
        site_names=site_names,
        coords_aa=coords,
        sigma_aa=sigmas,
        epsilon_kj=epsilons,
        charge_e=charges,
        mass_gmol=masses,
        symmetry_number=symmetry_number,
        shape=shape,
    )


def make_monatomic_lj(name: str, sigma_aa: float, eps_k: float, mass: float) -> RigidMolecule:
    """Create a 1-site spherical LJ guest molecule."""
    return build_rigid_molecule(
        name=name,
        sites=[(name, (0.0, 0.0, 0.0), mass, sigma_aa, eps_k * pc.NkB, 0.0)],
        symmetry_number=1,
    )


def make_br2_lj(
    name: str = "Br2_LJ",
    bond_length_aa: float = 2.28,
    sigma_br_aa: float = 3.60,
    eps_br_kj: float = 1.413,
) -> RigidMolecule:
    """Create a 2-site uncharged LJ Br2 model (baseline without sigma-hole)."""
    half = 0.5 * bond_length_aa
    return build_rigid_molecule(
        name=name,
        sites=[
            ("Br1", (0.0, 0.0, +half), 79.904, sigma_br_aa, eps_br_kj, 0.0),
            ("Br2", (0.0, 0.0, -half), 79.904, sigma_br_aa, eps_br_kj, 0.0),
        ],
        symmetry_number=2,
    )


def make_br2_sigma_hole(
    name: str = "Br2_EP",
    bond_length_aa: float = 2.28,
    sigma_br_aa: float = 3.60,
    eps_br_kj: float = 1.413,
    q_ep: float = 0.25,
    d_ep_aa: float = 0.65,
) -> RigidMolecule:
    """Create a 4-site Br2 model with axial positive sigma-hole extra points (EP)."""
    half = 0.5 * bond_length_aa
    z_ep = half + d_ep_aa
    return build_rigid_molecule(
        name=name,
        sites=[
            ("Br1", (0.0, 0.0, +half), 79.904, sigma_br_aa, eps_br_kj, -q_ep),
            ("Br2", (0.0, 0.0, -half), 79.904, sigma_br_aa, eps_br_kj, -q_ep),
            ("EP1", (0.0, 0.0, +z_ep), 0.0, 0.0, 0.0, +q_ep),
            ("EP2", (0.0, 0.0, -z_ep), 0.0, 0.0, 0.0, +q_ep),
        ],
        symmetry_number=2,
    )


def make_co2_epm2() -> RigidMolecule:
    """Harris & Yung (1995) EPM2 rigid CO2 model."""
    return build_rigid_molecule(
        name="CO2_EPM2",
        sites=[
            ("C", (0.0, 0.0, 0.0), 12.011, 2.757, 28.129 * pc.NkB, +0.6512),
            ("O1", (0.0, 0.0, +1.149), 15.999, 3.033, 80.507 * pc.NkB, -0.3256),
            ("O2", (0.0, 0.0, -1.149), 15.999, 3.033, 80.507 * pc.NkB, -0.3256),
        ],
        symmetry_number=2,
    )


def make_ch3br_opls() -> RigidMolecule:
    """Rigid all-atom OPLS-AA-like CH3Br model (charge-neutral, C3v)."""
    r_cbr = 1.939
    r_ch = 1.090
    theta = np.deg2rad(107.7)
    z_h = r_ch * np.cos(theta)
    r_xy = r_ch * np.sin(theta)
    sites = [
        ("C", (0.0, 0.0, 0.0), 12.011, 3.50, 0.27614, +0.05),
        ("Br", (0.0, 0.0, r_cbr), 79.904, 3.47, 1.96648, -0.23),
    ]
    for k in range(3):
        phi = 2.0 * np.pi * k / 3.0
        sites.append(
            (
                f"H{k + 1}",
                (r_xy * np.cos(phi), r_xy * np.sin(phi), z_h),
                1.008,
                2.50,
                0.12552,
                +0.06,
            )
        )
    return build_rigid_molecule(name="CH3Br_OPLS", sites=sites, symmetry_number=3)


CH4_TRAPPE = make_monatomic_lj("CH4_TraPPE", sigma_aa=3.73, eps_k=148.0, mass=16.043)
CH4_MT2022 = make_monatomic_lj("CH4_MT2022", sigma_aa=3.758, eps_k=148.6, mass=16.043)
