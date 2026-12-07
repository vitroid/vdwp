"""TIP4P/Ice clathrate hydrate lattice and cage extraction (optional GenIce2 backend)."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from vdwp import crystals as vdwp_crystals
from vdwp.cage.molecules import TIP4PICE_EPSILON_OO, TIP4PICE_SIGMA_OO

StructureName = Literal["CS1", "CS2", "TS1", "HS1", "HS3"]

# Abascal, Sanz, Fernandez, Vega, J. Chem. Phys. 122, 234511 (2005): TIP4P/Ice
TIP4PICE_Q_H = 0.5897  # e
TIP4PICE_Q_M = -1.1794  # e
TIP4PICE_D_OM = 0.1577  # AA
H2O_MOLAR_MASS = 18.01528

DEFAULT_SUPERCELL: dict[StructureName, tuple[int, int, int]] = {
    "CS1": (2, 2, 2),
    "CS2": (2, 2, 2),
    "TS1": (1, 1, 2),
    "HS1": (2, 2, 2),
    "HS3": (2, 2, 2),
}

CAGE_WALL_COUNT: dict[int, int] = {
    12: 20,
    14: 24,
    15: 26,
    16: 28,
    20: 36,
}

# Default empty-hydrate TIP4P/Ice density [g/cm^3] for structures not in vdwp.crystals.tip4pice_data
EXTRA_TIP4PICE_DENSITY: dict[str, float] = {
    "HS3": 0.777,  # sH empty-hydrate TIP4P/Ice density
}


def tip4pice_body_sites() -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return TIP4P/Ice site coordinates [AA] in GenIce2's tip4p body frame and charges [e].

    Site order: ``[OW, HW1, HW2, MW]``.
    """
    # Exact TIP4P/Ice geometry in the GenIce2 tip4p body frame (COM at origin, O on -z, H on +z/+/-y):
    # r_OH = 0.9572 AA, angle(HOH) = 104.52 deg, d_OM = 0.1577 AA
    z_o = -0.0650980307353661
    y_h = 0.7569503272636612
    z_h = 0.5207842458829288
    sites_aa = np.array(
        [
            [0.0, 0.0, z_o],
            [0.0, +y_h, z_h],
            [0.0, -y_h, z_h],
            [0.0, 0.0, z_o + TIP4PICE_D_OM],
        ],
        dtype=np.float64,
    )
    charges = np.array([0.0, TIP4PICE_Q_H, TIP4PICE_Q_H, TIP4PICE_Q_M], dtype=np.float64)
    return sites_aa, charges


def tip4pice_density_for_structure(structure: StructureName) -> float:
    """Return TIP4P/Ice empty-hydrate mass density [g/cm^3] at 273 K, 5 MPa."""
    if structure in vdwp_crystals.tip4pice_data:
        raw = vdwp_crystals.tip4pice_data[structure].split()
        molar_volume_cm3 = float(raw[2])
        return H2O_MOLAR_MASS / molar_volume_cm3
    if structure in EXTRA_TIP4PICE_DENSITY:
        return EXTRA_TIP4PICE_DENSITY[structure]
    raise ValueError(f"No default TIP4P/Ice density registered for structure {structure!r}")


@dataclass(frozen=True)
class HydrateLattice:
    """Periodic TIP4P/Ice clathrate hydrate configuration with cage metadata."""

    structure: StructureName
    cell: NDArray[np.float64]  # (3, 3) row-vector box matrix [AA]
    oxygen_pos: NDArray[np.float64]  # (N_w, 3) [AA]
    charge_pos: NDArray[np.float64]  # (3 * N_w, 3) [AA] for HW1, HW2, MW
    charge_val: NDArray[np.float64]  # (3 * N_w,) [e]
    cage_types: list[int]
    cage_centers: NDArray[np.float64]  # (N_cages, 3) [AA]
    seed: int
    cage_labels: list[str] = field(default_factory=list)

    @property
    def n_waters(self) -> int:
        return int(self.oxygen_pos.shape[0])

    @property
    def volume_aa3(self) -> float:
        return float(abs(np.linalg.det(self.cell)))

    @property
    def number_density_aa3(self) -> float:
        return self.n_waters / self.volume_aa3

    def cage_indices(self, cage_type: int | str) -> list[int]:
        if isinstance(cage_type, str):
            labels = self.cage_labels or [str(ct) for ct in self.cage_types]
            return [i for i, lbl in enumerate(labels) if lbl == cage_type]
        return [i for i, ct in enumerate(self.cage_types) if ct == cage_type]


@dataclass(frozen=True)
class CageEnvironment:
    """Periodic water environment shifted so a specific cage center sits at the origin."""

    structure: StructureName
    cage_type: int
    cage_index: int
    seed: int
    cell: NDArray[np.float64]  # (3, 3) [AA]
    oxygen_pos: NDArray[np.float64]  # (N_w, 3) [AA]
    charge_pos: NDArray[np.float64]  # (3 * N_w, 3) [AA]
    charge_val: NDArray[np.float64]  # (3 * N_w,) [e]
    wall_radius_aa: float
    min_wall_radius_aa: float
    cage_label: str = ""


def _wrap_centered(coords: NDArray[np.float64], cell: NDArray[np.float64]) -> NDArray[np.float64]:
    """Wrap Cartesian coordinates into the centered periodic cell ``[-0.5, 0.5)^3``."""
    inv_cell = np.linalg.inv(cell)
    frac = coords @ inv_cell
    frac -= np.round(frac)
    return frac @ cell


def generate_tip4pice_lattice(
    structure: StructureName,
    seed: int = 1,
    supercell: tuple[int, int, int] | None = None,
    density: float | None = None,
) -> HydrateLattice:
    """Generate a depolarized proton-disordered TIP4P/Ice hydrate supercell via GenIce2."""
    try:
        from genice2.genice import GenIce
        from genice2.plugin import Format, Lattice, Molecule
    except ImportError as exc:
        raise ImportError(
            "genice2 is required for generate_tip4pice_lattice(). "
            "Install it with: pip install 'vdwp[cage]' or pip install genice2."
        ) from exc

    rep = DEFAULT_SUPERCELL[structure] if supercell is None else supercell
    rho = tip4pice_density_for_structure(structure) if density is None else density

    np.random.seed(seed)
    lat = Lattice(structure)
    ice = GenIce(lat, density=rho, reshape=np.diag(rep))
    raw = ice.generate_ice(Format("raw", stage=[1, 5]), water=Molecule("tip4p"))

    cell_aa = np.asarray(raw["repcell"], dtype=np.float64) * 10.0  # nm -> AA
    com_frac = np.asarray(raw["reppositions"], dtype=np.float64)
    com_aa = com_frac @ cell_aa
    rotmats = np.asarray(raw["rotmatrices"], dtype=np.float64)  # (N_w, 3, 3)

    body_sites, body_q = tip4pice_body_sites()
    all_sites = com_aa[:, None, :] + np.einsum("si,nij->nsj", body_sites, rotmats)

    oxygen_pos = all_sites[:, 0, :].copy()
    charge_pos = all_sites[:, 1:, :].reshape(-1, 3).copy()
    charge_val = np.tile(body_q[1:], len(com_aa))

    cage_labels = [str(ct) for ct in raw["repcagetype"]]
    cage_types: list[int] = []
    for label in cage_labels:
        head = label.split("_", 1)[0]
        digits = "".join(ch for ch in head if ch.isdigit())
        cage_types.append(int(digits))

    cage_centers = np.asarray(raw["repcagepos"], dtype=np.float64) @ cell_aa

    return HydrateLattice(
        structure=structure,
        cell=cell_aa,
        oxygen_pos=oxygen_pos,
        charge_pos=charge_pos,
        charge_val=charge_val,
        cage_types=cage_types,
        cage_centers=cage_centers,
        seed=seed,
        cage_labels=cage_labels,
    )


def extract_cage_environment(
    lattice: HydrateLattice,
    cage_index: int,
) -> CageEnvironment:
    """Shift a periodic hydrate lattice so the specified cage sits at the origin."""
    center = lattice.cage_centers[cage_index]
    cage_type = lattice.cage_types[cage_index]
    cage_label = (
        lattice.cage_labels[cage_index]
        if cage_index < len(lattice.cage_labels)
        else str(cage_type)
    )

    o_raw_diff = lattice.oxygen_pos - center
    o_shifted = _wrap_centered(o_raw_diff, lattice.cell)
    mol_shift = o_shifted - o_raw_diff
    q_shifted = (
        lattice.charge_pos.reshape(lattice.n_waters, 3, 3) - center + mol_shift[:, None, :]
    ).reshape(-1, 3)

    dists = np.sort(np.linalg.norm(o_shifted, axis=1))
    z_wall = CAGE_WALL_COUNT.get(cage_type, 20)
    wall_dists = dists[:z_wall]

    return CageEnvironment(
        structure=lattice.structure,
        cage_type=cage_type,
        cage_index=cage_index,
        seed=lattice.seed,
        cell=lattice.cell.copy(),
        oxygen_pos=o_shifted,
        charge_pos=q_shifted,
        charge_val=lattice.charge_val.copy(),
        wall_radius_aa=float(np.mean(wall_dists)),
        min_wall_radius_aa=float(wall_dists[0]),
        cage_label=cage_label,
    )


__all__ = [
    "StructureName",
    "TIP4PICE_SIGMA_OO",
    "TIP4PICE_EPSILON_OO",
    "TIP4PICE_Q_H",
    "TIP4PICE_Q_M",
    "TIP4PICE_D_OM",
    "DEFAULT_SUPERCELL",
    "CAGE_WALL_COUNT",
    "HydrateLattice",
    "CageEnvironment",
    "tip4pice_body_sites",
    "tip4pice_density_for_structure",
    "generate_tip4pice_lattice",
    "extract_cage_environment",
]
