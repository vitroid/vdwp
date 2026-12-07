"""Guest-independent 3D potential field decomposition (Phi_12, Phi_6, Ewald Phi_elec).

For any fixed water cage (e.g., TIP4P/Ice), the host-guest potential factorizes into
three guest-independent 3D scalar fields:

    w(r, Omega) = sum_{a in guest} [ c12_a * Phi_12(r_a)
                                   - c6_a  * Phi_6(r_a)
                                   + q_a   * Phi_elec(r_a) ]

Phi_12 and Phi_6 are stored in smooth effective-distance form
    s12(r) = Phi_12(r)^(-1/12),   s6(r) = Phi_6(r)^(-1/6)
and pre-filtered once for tricubic B-spline interpolation (sub-1e-3 kJ/mol RMS error).
Electrostatics use exact 3D periodic Ewald summation with automatic real-space
corner coverage so that alpha-invariance holds to < 1e-5 kJ/(mol*e) across the grid.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import cast

import numpy as np
from numpy.typing import NDArray
from scipy.ndimage import map_coordinates, spline_filter
from scipy.special import erfc

from vdwp.cage.lattice import CageEnvironment, StructureName
from vdwp.cage.molecules import RigidMolecule, TIP4PICE_EPSILON_OO, TIP4PICE_SIGMA_OO

# Coulomb constant k_e = e^2 * N_A / (4 pi eps_0 * 1e-10 m) * 1e-3 [kJ * AA / (mol * e^2)]
COULOMB_KJ_AA_E2 = 1389.35457644382


def _collect_periodic_images(
    env: CageEnvironment,
    r_max_o: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Collect all periodic image water molecules whose oxygen lies within ``r_max_o`` of origin."""
    cell = env.cell
    inv_t = np.linalg.inv(cell).T
    n_max = np.ceil((r_max_o + 2.0) * np.linalg.norm(inv_t, axis=1)).astype(int)

    n_w = env.oxygen_pos.shape[0]
    q_per_mol = env.charge_pos.reshape(n_w, 3, 3)
    q_val_single = env.charge_val[:3]

    o_list: list[NDArray[np.float64]] = []
    q_pos_list: list[NDArray[np.float64]] = []

    r_max_sq = r_max_o * r_max_o
    for ix in range(-n_max[0], n_max[0] + 1):
        for iy in range(-n_max[1], n_max[1] + 1):
            for iz in range(-n_max[2], n_max[2] + 1):
                shift = ix * cell[0] + iy * cell[1] + iz * cell[2]
                o_img = env.oxygen_pos + shift
                r2 = np.sum(o_img * o_img, axis=1)
                mask = r2 <= r_max_sq
                if np.any(mask):
                    o_list.append(o_img[mask])
                    q_pos_list.append((q_per_mol[mask] + shift).reshape(-1, 3))

    o_all = np.concatenate(o_list, axis=0)
    q_pos_all = np.concatenate(q_pos_list, axis=0)
    q_val_all = np.tile(q_val_single, o_all.shape[0])
    return o_all, q_pos_all, q_val_all


def _ewald_k_vectors(
    cell: NDArray[np.float64],
    alpha: float,
    k_cutoff_tol: float = 1e-8,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Generate half-space reciprocal vectors k != 0 and Ewald weights (including factor of 2)."""
    vol = abs(float(np.linalg.det(cell)))
    recip = 2.0 * np.pi * np.linalg.inv(cell).T

    k_max = 2.0 * alpha * np.sqrt(-np.log(k_cutoff_tol))
    a_norms = np.linalg.norm(cell, axis=1)
    h_max = np.ceil(k_max * a_norms / (2.0 * np.pi)).astype(int)

    hx = np.arange(-h_max[0], h_max[0] + 1)
    hy = np.arange(-h_max[1], h_max[1] + 1)
    hz = np.arange(-h_max[2], h_max[2] + 1)
    hhx, hhy, hhz = np.meshgrid(hx, hy, hz, indexing="ij")
    h_grid = np.stack([hhx.ravel(), hhy.ravel(), hhz.ravel()], axis=1)

    half_mask = (
        (h_grid[:, 0] > 0)
        | ((h_grid[:, 0] == 0) & (h_grid[:, 1] > 0))
        | ((h_grid[:, 0] == 0) & (h_grid[:, 1] == 0) & (h_grid[:, 2] > 0))
    )
    k_vecs = h_grid[half_mask] @ recip
    k2 = np.sum(k_vecs * k_vecs, axis=1)
    k_mask = k2 <= k_max * k_max

    k_vecs = k_vecs[k_mask]
    k2 = k2[k_mask]
    weights = (
        2.0 * (4.0 * np.pi * COULOMB_KJ_AA_E2 / vol) * np.exp(-k2 / (4.0 * alpha * alpha)) / k2
    )
    return k_vecs, weights


def _ewald_structure_factors(
    env: CageEnvironment,
    k_vecs: NDArray[np.float64],
) -> NDArray[np.complex128]:
    """Compute ``S(k) = sum_j q_j exp(-i k . r_j)`` over the unit cell charges."""
    n_k = k_vecs.shape[0]
    sk = np.empty(n_k, dtype=np.complex128)
    chunk = 256
    q_pos = env.charge_pos
    q_val = env.charge_val
    for start in range(0, n_k, chunk):
        end = min(start + chunk, n_k)
        kr = k_vecs[start:end] @ q_pos.T
        sk[start:end] = np.exp(-1j * kr) @ q_val
    return sk


@dataclass
class CagePotentialField:
    """Precomputed guest-independent 3D fields ``(s12, s6, phi_elec)`` for a hydrate cage."""

    structure: StructureName
    cage_type: int
    cage_index: int
    seed: int
    wall_radius_aa: float
    min_wall_radius_aa: float
    half_width_aa: float
    spacing_aa: float
    n_grid: int
    lj_cutoff_aa: float
    ewald_real_cutoff_aa: float
    ewald_alpha: float
    phi12_lrc: float
    phi6_lrc: float
    s12_grid: NDArray[np.float64]
    s6_grid: NDArray[np.float64]
    elec_grid: NDArray[np.float64]
    s12_spline: NDArray[np.float64]
    s6_spline: NDArray[np.float64]
    elec_spline: NDArray[np.float64]
    # Optional cached exact-summation arrays (populated by build_cage_potential_field, omitted on disk)
    _o_images: NDArray[np.float64] | None = None
    _q_pos_images: NDArray[np.float64] | None = None
    _q_val_images: NDArray[np.float64] | None = None
    _k_vecs: NDArray[np.float64] | None = None
    _k_weights: NDArray[np.float64] | None = None
    _sk: NDArray[np.complex128] | None = None

    @property
    def axis_coords(self) -> NDArray[np.float64]:
        return np.linspace(-self.half_width_aa, self.half_width_aa, self.n_grid)

    def _interp_grid(
        self,
        coords_t: NDArray[np.float64],
        grid: NDArray[np.float64],
        spline: NDArray[np.float64],
        order: int,
    ) -> NDArray[np.float64]:
        src = spline if order == 3 else grid
        return np.asarray(
            map_coordinates(src, coords_t, order=order, mode="nearest", prefilter=False),
            dtype=np.float64,
        )

    def evaluate_molecule_batch(
        self,
        site_coords: NDArray[np.float64],
        molecule: RigidMolecule,
        order: int = 3,
        sigma_oo: float = TIP4PICE_SIGMA_OO,
        epsilon_oo: float = TIP4PICE_EPSILON_OO,
    ) -> NDArray[np.float64]:
        """Evaluate total host-guest energy [kJ/mol] for a batch ``(N_cfg, N_site, 3)``.

        Skips LJ interpolation for massless/non-LJ extra-point sites and skips
        electrostatic interpolation for uncharged sites.
        """
        n_cfg = site_coords.shape[0]
        inv_h = 1.0 / self.spacing_aa
        idx = (site_coords + self.half_width_aa) * inv_h  # (N_cfg, N_site, 3)
        in_bounds = np.all((idx >= 0.0) & (idx <= (self.n_grid - 1)), axis=(1, 2))

        energies = np.full(n_cfg, np.inf, dtype=np.float64)
        if not np.any(in_bounds):
            return energies

        idx_ok = idx[in_bounds]  # (M, N_site, 3)
        m_ok = idx_ok.shape[0]
        e_ok = np.zeros(m_ok, dtype=np.float64)

        lj_idx = molecule.lj_site_indices
        if lj_idx.size > 0:
            c12, c6 = molecule.lorentz_berthelot_with_water(
                sigma_oo=sigma_oo, epsilon_oo=epsilon_oo
            )
            pts_lj = idx_ok[:, lj_idx, :].reshape(-1, 3).T  # (3, M * n_lj)
            s12 = np.maximum(self._interp_grid(pts_lj, self.s12_grid, self.s12_spline, order), 1e-2)
            s6 = np.maximum(self._interp_grid(pts_lj, self.s6_grid, self.s6_spline, order), 1e-2)
            phi12 = (s12 ** (-12)).reshape(m_ok, lj_idx.size)
            phi6 = (s6 ** (-6)).reshape(m_ok, lj_idx.size)
            e_ok += phi12 @ c12[lj_idx] - phi6 @ c6[lj_idx]

        q_idx = molecule.charge_site_indices
        if q_idx.size > 0:
            pts_q = idx_ok[:, q_idx, :].reshape(-1, 3).T
            phi_el = self._interp_grid(pts_q, self.elec_grid, self.elec_spline, order).reshape(
                m_ok, q_idx.size
            )
            e_ok += phi_el @ molecule.charge_e[q_idx]

        energies[in_bounds] = e_ok
        return energies

    def evaluate_sites_exact(
        self,
        points: NDArray[np.float64],
        need_elec: bool = True,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64] | None]:
        """Exact direct pair-sum (LJ + LRC) and exact 3D periodic Ewald at arbitrary points ``(M, 3)``."""
        if (
            self._o_images is None
            or self._q_pos_images is None
            or self._q_val_images is None
            or self._k_vecs is None
            or self._k_weights is None
            or self._sk is None
        ):
            raise RuntimeError(
                "Exact evaluation arrays are only attached to fields created in memory "
                "via build_cage_potential_field()."
            )

        pts = np.asarray(points, dtype=np.float64).reshape(-1, 3)
        n_pts = pts.shape[0]
        phi12 = np.zeros(n_pts, dtype=np.float64)
        phi6 = np.zeros(n_pts, dtype=np.float64)
        phi_elec = np.zeros(n_pts, dtype=np.float64) if need_elec else None

        chunk = 512
        for start in range(0, n_pts, chunk):
            end = min(start + chunk, n_pts)
            p = pts[start:end]
            diff_o = p[:, None, :] - self._o_images[None, :, :]
            r2_safe = np.maximum(np.sum(diff_o * diff_o, axis=2), 1e-6)
            inv_r6 = 1.0 / (r2_safe * r2_safe * r2_safe)
            phi6[start:end] = np.sum(inv_r6, axis=1) + self.phi6_lrc
            phi12[start:end] = np.sum(inv_r6 * inv_r6, axis=1) + self.phi12_lrc

            if need_elec and phi_elec is not None:
                diff_q = p[:, None, :] - self._q_pos_images[None, :, :]
                r_q = np.sqrt(np.maximum(np.sum(diff_q * diff_q, axis=2), 1e-12))
                real_part = COULOMB_KJ_AA_E2 * (
                    (erfc(self.ewald_alpha * r_q) / r_q) @ self._q_val_images
                )
                kr = p @ self._k_vecs.T
                recip_part = np.real(np.exp(1j * kr) * self._sk[None, :]) @ self._k_weights
                phi_elec[start:end] = real_part + recip_part

        return phi12, phi6, phi_elec

    def evaluate_molecule_exact(
        self,
        site_coords: NDArray[np.float64],
        molecule: RigidMolecule,
        sigma_oo: float = TIP4PICE_SIGMA_OO,
        epsilon_oo: float = TIP4PICE_EPSILON_OO,
    ) -> NDArray[np.float64]:
        """Exact host-guest energy [kJ/mol] via direct pair + Ewald summation (for validation)."""
        n_cfg, n_site, _ = site_coords.shape
        c12, c6 = molecule.lorentz_berthelot_with_water(sigma_oo=sigma_oo, epsilon_oo=epsilon_oo)
        phi12, phi6, phi_elec = self.evaluate_sites_exact(
            site_coords.reshape(-1, 3), need_elec=molecule.has_charges
        )
        energies = phi12.reshape(n_cfg, n_site) @ c12 - phi6.reshape(n_cfg, n_site) @ c6
        if molecule.has_charges and phi_elec is not None:
            energies = energies + phi_elec.reshape(n_cfg, n_site) @ molecule.charge_e
        return energies

    def save_npz(self, path: str | Path) -> None:
        """Save precomputed 3D grids (and metadata) to a compressed ``.npz`` archive."""
        np.savez_compressed(
            path,
            structure=self.structure,
            cage_type=self.cage_type,
            cage_index=self.cage_index,
            seed=self.seed,
            wall_radius_aa=self.wall_radius_aa,
            min_wall_radius_aa=self.min_wall_radius_aa,
            half_width_aa=self.half_width_aa,
            spacing_aa=self.spacing_aa,
            n_grid=self.n_grid,
            lj_cutoff_aa=self.lj_cutoff_aa,
            ewald_real_cutoff_aa=self.ewald_real_cutoff_aa,
            ewald_alpha=self.ewald_alpha,
            phi12_lrc=self.phi12_lrc,
            phi6_lrc=self.phi6_lrc,
            s12_grid=self.s12_grid,
            s6_grid=self.s6_grid,
            elec_grid=self.elec_grid,
        )

    @classmethod
    def load_npz(cls, path: str | Path) -> CagePotentialField:
        """Load precomputed 3D grids from ``.npz`` and rebuild tricubic B-spline coefficients."""
        d = np.load(path, allow_pickle=False)
        s12_grid = np.asarray(d["s12_grid"], dtype=np.float64)
        s6_grid = np.asarray(d["s6_grid"], dtype=np.float64)
        elec_grid = np.asarray(d["elec_grid"], dtype=np.float64)
        return cls(
            structure=cast(StructureName, str(d["structure"])),
            cage_type=int(d["cage_type"]),
            cage_index=int(d["cage_index"]),
            seed=int(d["seed"]),
            wall_radius_aa=float(d["wall_radius_aa"]),
            min_wall_radius_aa=float(d["min_wall_radius_aa"]),
            half_width_aa=float(d["half_width_aa"]),
            spacing_aa=float(d["spacing_aa"]),
            n_grid=int(d["n_grid"]),
            lj_cutoff_aa=float(d["lj_cutoff_aa"]),
            ewald_real_cutoff_aa=float(d["ewald_real_cutoff_aa"]),
            ewald_alpha=float(d["ewald_alpha"]),
            phi12_lrc=float(d["phi12_lrc"]),
            phi6_lrc=float(d["phi6_lrc"]),
            s12_grid=s12_grid,
            s6_grid=s6_grid,
            elec_grid=elec_grid,
            s12_spline=spline_filter(s12_grid, order=3, mode="nearest"),
            s6_spline=spline_filter(s6_grid, order=3, mode="nearest"),
            elec_spline=spline_filter(elec_grid, order=3, mode="nearest"),
        )


def build_cage_potential_field(
    env: CageEnvironment,
    spacing_aa: float = 0.10,
    half_width_aa: float | None = None,
    lj_cutoff_aa: float = 15.0,
    ewald_alpha: float = 0.36,
    ewald_k_tol: float = 1e-8,
    ewald_real_erfc_arg: float = 4.4,
) -> CagePotentialField:
    """Precompute guest-independent 3D fields ``(s12, s6, Ewald Phi_elec)`` for a hydrate cage.

    The real-space Ewald water list automatically extends to
    ``sqrt(3) * half_width_aa + ewald_real_erfc_arg / ewald_alpha`` so that even the
    farthest corner of ``[-L, +L]^3`` has ``erfc(alpha * r) < 1e-9`` truncation error.
    """
    if half_width_aa is None:
        half_width_aa = round((env.min_wall_radius_aa - 0.55) / spacing_aa) * spacing_aa
        half_width_aa = max(half_width_aa, 2.2)

    n_half = int(round(half_width_aa / spacing_aa))
    half_width_aa = n_half * spacing_aa
    n_grid = 2 * n_half + 1
    axis = np.linspace(-half_width_aa, half_width_aa, n_grid)

    # Automatic corner-safe Ewald real-space inclusion radius
    corner_r = np.sqrt(3.0) * half_width_aa
    ewald_real_cutoff_aa = max(lj_cutoff_aa, corner_r + ewald_real_erfc_arg / ewald_alpha)

    o_lj, _, _ = _collect_periodic_images(env, lj_cutoff_aa)
    _, q_pos_ewald, q_val_ewald = _collect_periodic_images(env, ewald_real_cutoff_aa)

    # Continuum long-range LJ dispersion/repulsion tail beyond lj_cutoff_aa
    vol_cell = abs(float(np.linalg.det(env.cell)))
    rho_o = env.oxygen_pos.shape[0] / vol_cell
    phi6_lrc = (4.0 * np.pi * rho_o) / (3.0 * lj_cutoff_aa**3)
    phi12_lrc = (4.0 * np.pi * rho_o) / (9.0 * lj_cutoff_aa**9)

    k_vecs, k_weights = _ewald_k_vectors(env.cell, ewald_alpha, k_cutoff_tol=ewald_k_tol)
    sk = _ewald_structure_factors(env, k_vecs)
    k_coeff = sk * k_weights

    yy, zz = np.meshgrid(axis, axis, indexing="ij")
    yz_flat = np.stack([yy.ravel(), zz.ravel()], axis=1)

    phi12_grid = np.empty((n_grid, n_grid, n_grid), dtype=np.float64)
    phi6_grid = np.empty((n_grid, n_grid, n_grid), dtype=np.float64)
    elec_grid = np.empty((n_grid, n_grid, n_grid), dtype=np.float64)

    # Separable 1D reciprocal phase arrays for fast BLAS contractions
    ex = np.exp(1j * np.outer(axis, k_vecs[:, 0]))
    ey = np.exp(1j * np.outer(axis, k_vecs[:, 1]))
    ez_t = np.exp(1j * np.outer(axis, k_vecs[:, 2])).T

    dy_o = yz_flat[:, 0:1] - o_lj[None, :, 1]
    dz_o = yz_flat[:, 1:2] - o_lj[None, :, 2]
    r2_yz_o = dy_o * dy_o + dz_o * dz_o

    dy_q = yz_flat[:, 0:1] - q_pos_ewald[None, :, 1]
    dz_q = yz_flat[:, 1:2] - q_pos_ewald[None, :, 2]
    r2_yz_q = dy_q * dy_q + dz_q * dz_q

    for ix, xval in enumerate(axis):
        dx_o = xval - o_lj[:, 0]
        r2_safe = np.maximum(r2_yz_o + (dx_o * dx_o)[None, :], 1e-6)
        inv_r6 = 1.0 / (r2_safe * r2_safe * r2_safe)
        phi6_grid[ix] = (np.sum(inv_r6, axis=1) + phi6_lrc).reshape(n_grid, n_grid)
        phi12_grid[ix] = (np.sum(inv_r6 * inv_r6, axis=1) + phi12_lrc).reshape(n_grid, n_grid)

        dx_q = xval - q_pos_ewald[:, 0]
        r_q = np.sqrt(np.maximum(r2_yz_q + (dx_q * dx_q)[None, :], 1e-12))
        real_el = COULOMB_KJ_AA_E2 * ((erfc(ewald_alpha * r_q) / r_q) @ q_val_ewald)

        cx = k_coeff * ex[ix]
        recip_el = np.real((ey * cx[None, :]) @ ez_t)
        elec_grid[ix] = real_el.reshape(n_grid, n_grid) + recip_el

    s12_grid = phi12_grid ** (-1.0 / 12.0)
    s6_grid = phi6_grid ** (-1.0 / 6.0)

    return CagePotentialField(
        structure=env.structure,
        cage_type=env.cage_type,
        cage_index=env.cage_index,
        seed=env.seed,
        wall_radius_aa=env.wall_radius_aa,
        min_wall_radius_aa=env.min_wall_radius_aa,
        half_width_aa=half_width_aa,
        spacing_aa=spacing_aa,
        n_grid=n_grid,
        lj_cutoff_aa=lj_cutoff_aa,
        ewald_real_cutoff_aa=ewald_real_cutoff_aa,
        ewald_alpha=ewald_alpha,
        phi12_lrc=phi12_lrc,
        phi6_lrc=phi6_lrc,
        s12_grid=s12_grid,
        s6_grid=s6_grid,
        elec_grid=elec_grid,
        s12_spline=spline_filter(s12_grid, order=3, mode="nearest"),
        s6_spline=spline_filter(s6_grid, order=3, mode="nearest"),
        elec_spline=spline_filter(elec_grid, order=3, mode="nearest"),
        _o_images=o_lj,
        _q_pos_images=q_pos_ewald,
        _q_val_images=q_val_ewald,
        _k_vecs=k_vecs,
        _k_weights=k_weights,
        _sk=sk,
    )


__all__ = [
    "COULOMB_KJ_AA_E2",
    "CagePotentialField",
    "build_cage_potential_field",
]
