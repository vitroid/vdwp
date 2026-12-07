"""Improved 6D Sobol QMC + 2-Stage Adaptive Stratified Cage-Histogram Integrator.

Computes the temperature-independent configurational density of states ``g(w)`` [m^3/bin]:

    Z_c(beta) = int_{V_cage} < exp(-beta * w(r, Omega)) >_Omega dr  [m^3]
              = sum_b g_b * exp(-beta * w_b)

    f_c^cfg(T) = -(1 / beta) * ln Z_c(beta)  [kJ/mol]

where ``<...>_Omega`` is the normalized uniform average over SO(3) (nonlinear) or S^2 (linear).
This convention matches ``vdwp.chempot.ideal_gas_chemical_potential(T, f)`` and
``vdwp.ljd.cage_free_energy_multishell`` directly.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.stats import qmc

from vdwp import physconst as pc
from vdwp.cage.field import CagePotentialField
from vdwp.cage.molecules import RigidMolecule

AA3_TO_M3 = 1e-30


def _quaternions_to_rotmats(u3: NDArray[np.float64]) -> NDArray[np.float64]:
    """Map uniform samples ``u3`` in ``[0, 1)^3`` to uniform SO(3) rotation matrices (Shoemake)."""
    u1 = u3[:, 0]
    u2 = 2.0 * np.pi * u3[:, 1]
    u3_ang = 2.0 * np.pi * u3[:, 2]

    s1 = np.sqrt(1.0 - u1)
    s2 = np.sqrt(u1)

    qx = s1 * np.sin(u2)
    qy = s1 * np.cos(u2)
    qz = s2 * np.sin(u3_ang)
    qw = s2 * np.cos(u3_ang)

    xx, yy, zz = qx * qx, qy * qy, qz * qz
    xy, xz, yz = qx * qy, qx * qz, qy * qz
    wx, wy, wz = qw * qx, qw * qy, qw * qz

    rot = np.empty((u3.shape[0], 3, 3), dtype=np.float64)
    rot[:, 0, 0] = 1.0 - 2.0 * (yy + zz)
    rot[:, 0, 1] = 2.0 * (xy - wz)
    rot[:, 0, 2] = 2.0 * (xz + wy)
    rot[:, 1, 0] = 2.0 * (xy + wz)
    rot[:, 1, 1] = 1.0 - 2.0 * (xx + zz)
    rot[:, 1, 2] = 2.0 * (yz - wx)
    rot[:, 2, 0] = 2.0 * (xz - wy)
    rot[:, 2, 1] = 2.0 * (yz + wx)
    rot[:, 2, 2] = 1.0 - 2.0 * (xx + yy)
    return rot


def _unit_vectors_s2(u2: NDArray[np.float64]) -> NDArray[np.float64]:
    """Map uniform samples ``u2`` in ``[0, 1)^2`` to uniform unit vectors on ``S^2``."""
    cos_theta = 2.0 * u2[:, 0] - 1.0
    sin_theta = np.sqrt(np.maximum(1.0 - cos_theta * cos_theta, 0.0))
    phi = 2.0 * np.pi * u2[:, 1]
    return np.stack([sin_theta * np.cos(phi), sin_theta * np.sin(phi), cos_theta], axis=1)


def place_molecule_batch(
    com_pos: NDArray[np.float64],
    u_orient: NDArray[np.float64] | None,
    molecule: RigidMolecule,
) -> NDArray[np.float64]:
    """Build world coordinates ``(N_cfg, N_site, 3)`` from COM positions and orientation uniforms."""
    n_cfg = com_pos.shape[0]
    if molecule.shape == "monatomic":
        return np.broadcast_to(com_pos[:, None, :], (n_cfg, molecule.n_sites, 3)).copy()
    if molecule.shape == "linear":
        assert u_orient is not None
        axes = _unit_vectors_s2(u_orient)
        z_local = molecule.coords_aa[:, 2]
        return com_pos[:, None, :] + axes[:, None, :] * z_local[None, :, None]
    assert u_orient is not None
    rot = _quaternions_to_rotmats(u_orient)
    return com_pos[:, None, :] + np.einsum("nij,sj->nsi", rot, molecule.coords_aa)


@dataclass
class CageHistogram:
    """Precomputed 1D configurational energy histogram ``g(w)`` [m^3/bin] with replicate errors."""

    guest_name: str
    structure: str
    cage_type: int
    cage_index: int
    seed: int
    bin_edges_kj: NDArray[np.float64]
    replicate_weights_m3: NDArray[np.float64]  # (R, n_bins) [m^3]
    w_min_kj: float
    w_max_kj: float
    n_total_samples: int
    n_active_voxels: int
    n_total_voxels: int
    elapsed_s: float

    @property
    def bin_centers_kj(self) -> NDArray[np.float64]:
        return 0.5 * (self.bin_edges_kj[:-1] + self.bin_edges_kj[1:])

    @property
    def weights_m3(self) -> NDArray[np.float64]:
        return np.mean(self.replicate_weights_m3, axis=0)

    @property
    def n_replicates(self) -> int:
        return int(self.replicate_weights_m3.shape[0])

    def _log_z_replicates(self, temperature: float) -> NDArray[np.float64]:
        beta = 1.0 / (pc.NkB * temperature)
        centers = self.bin_centers_kj
        w_rep = self.replicate_weights_m3

        log_z = np.full(self.n_replicates, -np.inf, dtype=np.float64)
        for r in range(self.n_replicates):
            mask = w_rep[r] > 0.0
            if not np.any(mask):
                continue
            terms = np.log(w_rep[r, mask]) - beta * centers[mask]
            t_max = float(np.max(terms))
            log_z[r] = t_max + np.log(np.sum(np.exp(terms - t_max)))
        return log_z

    def free_energy(self, temperature: float) -> tuple[float, float]:
        """Return ``(f_c^cfg [kJ/mol], standard_error [kJ/mol])`` at ``temperature`` [K]."""
        beta = 1.0 / (pc.NkB * temperature)
        log_z_rep = self._log_z_replicates(temperature)
        valid = np.isfinite(log_z_rep)
        if not np.any(valid):
            return float("inf"), float("nan")

        lz_valid = log_z_rep[valid]
        lz_max = float(np.max(lz_valid))
        log_z_mean = lz_max + np.log(np.mean(np.exp(lz_valid - lz_max)))
        f_mean = float(-log_z_mean / beta)

        if lz_valid.size > 1:
            f_reps = -lz_valid / beta
            se = float(np.std(f_reps, ddof=1) / np.sqrt(f_reps.size))
        else:
            se = 0.0
        return f_mean, se

    def mean_energy(self, temperature: float) -> tuple[float, float]:
        """Return ``(<w> [kJ/mol], standard_error [kJ/mol])`` at ``temperature`` [K]."""
        beta = 1.0 / (pc.NkB * temperature)
        centers = self.bin_centers_kj
        w_rep = self.replicate_weights_m3
        u_reps: list[float] = []
        for r in range(self.n_replicates):
            mask = w_rep[r] > 0.0
            if not np.any(mask):
                continue
            c_m = centers[mask]
            log_p = np.log(w_rep[r, mask]) - beta * c_m
            log_p -= np.max(log_p)
            p = np.exp(log_p)
            p /= np.sum(p)
            u_reps.append(float(np.sum(p * c_m)))
        if not u_reps:
            return float("nan"), float("nan")
        arr = np.array(u_reps, dtype=np.float64)
        mean_u = float(np.mean(arr))
        se_u = float(np.std(arr, ddof=1) / np.sqrt(arr.size)) if arr.size > 1 else 0.0
        return mean_u, se_u

    def heat_capacity(self, temperature: float) -> float:
        """Return configurational heat capacity ``C_{v,cfg}`` [kJ/(mol*K)]."""
        beta = 1.0 / (pc.NkB * temperature)
        centers = self.bin_centers_kj
        weights = self.weights_m3
        mask = weights > 0.0
        if not np.any(mask):
            return float("nan")
        c_m = centers[mask]
        log_p = np.log(weights[mask]) - beta * c_m
        log_p -= np.max(log_p)
        p = np.exp(log_p)
        p /= np.sum(p)
        u1 = float(np.sum(p * c_m))
        u2 = float(np.sum(p * c_m * c_m))
        return float((u2 - u1 * u1) / (pc.NkB * temperature * temperature))

    def langmuir_constant(self, temperature: float) -> float:
        """Return Langmuir adsorption constant ``C(T) = Z_c(beta) / (k_B T)`` [Pa^-1]."""
        f_cfg, _ = self.free_energy(temperature)
        beta = 1.0 / (pc.NkB * temperature)
        return float(np.exp(-beta * f_cfg) / (pc.kB * temperature))

    def save_npz(self, path: str | Path) -> None:
        np.savez_compressed(
            path,
            guest_name=self.guest_name,
            structure=self.structure,
            cage_type=self.cage_type,
            cage_index=self.cage_index,
            seed=self.seed,
            bin_edges_kj=self.bin_edges_kj,
            replicate_weights_m3=self.replicate_weights_m3,
            w_min_kj=self.w_min_kj,
            w_max_kj=self.w_max_kj,
            n_total_samples=self.n_total_samples,
            n_active_voxels=self.n_active_voxels,
            n_total_voxels=self.n_total_voxels,
            elapsed_s=self.elapsed_s,
        )

    @classmethod
    def load_npz(cls, path: str | Path) -> CageHistogram:
        d = np.load(path, allow_pickle=False)
        return cls(
            guest_name=str(d["guest_name"]),
            structure=str(d["structure"]),
            cage_type=int(d["cage_type"]),
            cage_index=int(d["cage_index"]),
            seed=int(d["seed"]),
            bin_edges_kj=np.asarray(d["bin_edges_kj"], dtype=np.float64),
            replicate_weights_m3=np.asarray(d["replicate_weights_m3"], dtype=np.float64),
            w_min_kj=float(d["w_min_kj"]),
            w_max_kj=float(d["w_max_kj"]),
            n_total_samples=int(d["n_total_samples"]),
            n_active_voxels=int(d["n_active_voxels"]),
            n_total_voxels=int(d["n_total_voxels"]),
            elapsed_s=float(d["elapsed_s"]),
        )


def combine_cage_histograms(histograms: list[CageHistogram]) -> CageHistogram:
    """Average multiple independent proton-disordered cage histograms into one ensemble histogram."""
    if not histograms:
        raise ValueError("histograms must be non-empty.")
    if len(histograms) == 1:
        return histograms[0]

    bw = float(histograms[0].bin_edges_kj[1] - histograms[0].bin_edges_kj[0])
    lo = min(float(h.bin_edges_kj[0]) for h in histograms)
    hi = max(float(h.bin_edges_kj[-1]) for h in histograms)
    n_bins = int(round((hi - lo) / bw))
    edges = lo + bw * np.arange(n_bins + 1, dtype=np.float64)

    per_cage = np.zeros((len(histograms), n_bins), dtype=np.float64)
    for idx, h in enumerate(histograms):
        offset = int(round((float(h.bin_edges_kj[0]) - lo) / bw))
        m = h.weights_m3.size
        per_cage[idx, offset : offset + m] = h.weights_m3

    h0 = histograms[0]
    return CageHistogram(
        guest_name=h0.guest_name,
        structure=h0.structure,
        cage_type=h0.cage_type,
        cage_index=-1,
        seed=h0.seed,
        bin_edges_kj=edges,
        replicate_weights_m3=per_cage,
        w_min_kj=min(h.w_min_kj for h in histograms),
        w_max_kj=max(h.w_max_kj for h in histograms),
        n_total_samples=sum(h.n_total_samples for h in histograms),
        n_active_voxels=sum(h.n_active_voxels for h in histograms),
        n_total_voxels=sum(h.n_total_voxels for h in histograms),
        elapsed_s=sum(h.elapsed_s for h in histograms),
    )


def integrate_cage(
    field: CagePotentialField,
    molecule: RigidMolecule,
    *,
    n_voxels_per_axis: int = 8,
    stage1_pow2: int = 6,
    stage2_pow2: int | None = None,
    target_stage2_samples: int = 1_048_576,
    max_stage2_pow2: int = 12,
    n_replicates: int = 8,
    active_window_kj: float = 25.0,
    histogram_window_kj: float = 100.0,
    bin_width_kj: float = 0.05,
    sampling_radius_aa: float | None = None,
    spline_order: int = 3,
    seed: int = 2026,
    batch_size: int = 65536,
) -> CageHistogram:
    """Compute unbiased 1D cage energy histogram ``g(w)`` via 2-stage stratified Sobol QMC.

    When ``stage2_pow2`` is ``None`` (default), the Stage 2 per-voxel sample count is chosen
    adaptively as a power of 2 to match ``target_stage2_samples`` across all active voxels
    and replicates (clamped to ``[stage1_pow2 + 1, max_stage2_pow2]``), giving both fast
    runtime on roomy cages and deep refinement on tight, narrow-pocket cages.
    """
    t0 = time.perf_counter()

    max_com_r = field.half_width_aa - molecule.max_site_radius_aa - 0.02
    if max_com_r <= 0.1:
        raise ValueError(
            f"Molecule {molecule.name!r} (max_site_radius={molecule.max_site_radius_aa:.2f} AA) "
            f"does not fit inside field half_width={field.half_width_aa:.2f} AA."
        )
    r_samp = min(max_com_r, sampling_radius_aa) if sampling_radius_aa is not None else max_com_r

    rot_dim = 0 if molecule.shape == "monatomic" else (2 if molecule.shape == "linear" else 3)
    dim = 3 + rot_dim

    v_edges = np.linspace(-r_samp, r_samp, n_voxels_per_axis + 1)
    dv_side = float(v_edges[1] - v_edges[0])
    voxel_vol_m3 = (dv_side**3) * AA3_TO_M3

    voxel_origins_list: list[tuple[float, float, float]] = []
    for ix in range(n_voxels_per_axis):
        x0, x1 = float(v_edges[ix]), float(v_edges[ix + 1])
        cx = 0.0 if (x0 <= 0.0 <= x1) else min(abs(x0), abs(x1))
        for iy in range(n_voxels_per_axis):
            y0, y1 = float(v_edges[iy]), float(v_edges[iy + 1])
            cy = 0.0 if (y0 <= 0.0 <= y1) else min(abs(y0), abs(y1))
            for iz in range(n_voxels_per_axis):
                z0, z1 = float(v_edges[iz]), float(v_edges[iz + 1])
                cz = 0.0 if (z0 <= 0.0 <= z1) else min(abs(z0), abs(z1))
                if cx * cx + cy * cy + cz * cz <= r_samp * r_samp:
                    voxel_origins_list.append((x0, y0, z0))

    voxel_origins = np.array(voxel_origins_list, dtype=np.float64)
    n_vox = voxel_origins.shape[0]

    def _eval_voxels(
        vox_idx: NDArray[np.int64],
        pow2: int,
        rep_seed_offset: int,
    ) -> list[NDArray[np.float64]]:
        n_per_vox = 1 << pow2
        n_sel = vox_idx.shape[0]
        origins_sel = voxel_origins[vox_idx]
        results_per_rep: list[NDArray[np.float64]] = []

        for r in range(n_replicates):
            sampler = qmc.Sobol(d=dim, scramble=True, seed=seed + rep_seed_offset + r * 9973)
            u_all = sampler.random_base2(m=pow2)
            # Cranley-Patterson random shift per voxel preserves QMC low discrepancy within each voxel
            rng_shift = np.random.default_rng(seed + rep_seed_offset + r * 9973 + 17)
            shifts = rng_shift.random((n_sel, dim))

            e_out = np.empty((n_sel, n_per_vox), dtype=np.float64)
            vox_per_chunk = max(1, batch_size // n_per_vox)
            for v_start in range(0, n_sel, vox_per_chunk):
                v_end = min(v_start + vox_per_chunk, n_sel)
                nv = v_end - v_start
                u_chunk = (u_all[None, :, :] + shifts[v_start:v_end, None, :]) % 1.0
                u_flat = u_chunk.reshape(-1, dim)

                com_pos = (
                    origins_sel[v_start:v_end, None, :] + u_chunk[:, :, :3] * dv_side
                ).reshape(-1, 3)
                u_orient = u_flat[:, 3:] if rot_dim > 0 else None

                site_coords = place_molecule_batch(com_pos, u_orient, molecule)
                energies = field.evaluate_molecule_batch(site_coords, molecule, order=spline_order)
                # Enforce strict single-cage spherical COM boundary (prevent corner spillover)
                out_of_ball = np.sum(com_pos * com_pos, axis=1) > (r_samp * r_samp)
                energies[out_of_ball] = np.inf
                e_out[v_start:v_end] = energies.reshape(nv, n_per_vox)

            results_per_rep.append(e_out)
        return results_per_rep

    # Stage 1: Global coarse QMC scan
    all_vox_idx = np.arange(n_vox, dtype=np.int64)
    stage1_energies = _eval_voxels(all_vox_idx, stage1_pow2, rep_seed_offset=0)
    n_stage1_samples = n_replicates * n_vox * (1 << stage1_pow2)

    vox_min_e = np.min(np.stack([np.min(e, axis=1) for e in stage1_energies], axis=0), axis=0)
    w_global_min = float(np.min(vox_min_e))

    if not np.isfinite(w_global_min):
        elapsed = time.perf_counter() - t0
        return CageHistogram(
            guest_name=molecule.name,
            structure=field.structure,
            cage_type=field.cage_type,
            cage_index=field.cage_index,
            seed=field.seed,
            bin_edges_kj=np.array([0.0, bin_width_kj], dtype=np.float64),
            replicate_weights_m3=np.zeros((n_replicates, 1), dtype=np.float64),
            w_min_kj=float("inf"),
            w_max_kj=float("inf"),
            n_total_samples=n_stage1_samples,
            n_active_voxels=0,
            n_total_voxels=n_vox,
            elapsed_s=elapsed,
        )

    active_mask = vox_min_e <= (w_global_min + active_window_kj)
    active_vox_idx = np.where(active_mask)[0].astype(np.int64)
    inactive_vox_idx = np.where(~active_mask)[0].astype(np.int64)

    # Choose Stage 2 refinement depth
    if stage2_pow2 is None:
        if active_vox_idx.size > 0:
            per_vox_rep = target_stage2_samples / max(1, active_vox_idx.size * n_replicates)
            p2 = int(round(math.log2(max(per_vox_rep, 2.0))))
            eff_stage2_pow2 = max(stage1_pow2 + 1, min(max_stage2_pow2, p2))
        else:
            eff_stage2_pow2 = stage1_pow2
    else:
        eff_stage2_pow2 = stage2_pow2

    if eff_stage2_pow2 > stage1_pow2 and active_vox_idx.size > 0:
        stage2_energies = _eval_voxels(active_vox_idx, eff_stage2_pow2, rep_seed_offset=100_003)
        n_stage2_samples = n_replicates * active_vox_idx.size * (1 << eff_stage2_pow2)
        w_min_s2 = float(min(np.min(e) for e in stage2_energies))
        w_global_min = min(w_global_min, w_min_s2)
    else:
        stage2_energies = [e[active_vox_idx] for e in stage1_energies]
        n_stage2_samples = 0

    # Assemble unbiased 1D histogram across replicates
    e_lo = np.floor((w_global_min - 0.5 * bin_width_kj) / bin_width_kj) * bin_width_kj
    e_hi = e_lo + np.ceil((histogram_window_kj + bin_width_kj) / bin_width_kj) * bin_width_kj
    n_bins = int(round((e_hi - e_lo) / bin_width_kj))
    bin_edges = e_lo + bin_width_kj * np.arange(n_bins + 1, dtype=np.float64)

    rep_weights = np.zeros((n_replicates, n_bins), dtype=np.float64)
    n_s1_per_vox = 1 << stage1_pow2
    n_s2_per_vox = (1 << eff_stage2_pow2) if n_stage2_samples > 0 else n_s1_per_vox

    w_s1_weight = voxel_vol_m3 / n_s1_per_vox
    w_s2_weight = voxel_vol_m3 / n_s2_per_vox

    for r in range(n_replicates):
        e_act = stage2_energies[r].ravel()
        e_act_fin = e_act[(e_act >= e_lo) & (e_act < e_hi)]
        if e_act_fin.size > 0:
            hist_act, _ = np.histogram(e_act_fin, bins=bin_edges)
            rep_weights[r] += hist_act * w_s2_weight

        if inactive_vox_idx.size > 0:
            e_inact = stage1_energies[r][inactive_vox_idx].ravel()
            e_inact_fin = e_inact[(e_inact >= e_lo) & (e_inact < e_hi)]
            if e_inact_fin.size > 0:
                hist_inact, _ = np.histogram(e_inact_fin, bins=bin_edges)
                rep_weights[r] += hist_inact * w_s1_weight

    elapsed = time.perf_counter() - t0
    return CageHistogram(
        guest_name=molecule.name,
        structure=field.structure,
        cage_type=field.cage_type,
        cage_index=field.cage_index,
        seed=field.seed,
        bin_edges_kj=bin_edges,
        replicate_weights_m3=rep_weights,
        w_min_kj=w_global_min,
        w_max_kj=float(e_hi),
        n_total_samples=n_stage1_samples + n_stage2_samples,
        n_active_voxels=int(active_vox_idx.size),
        n_total_voxels=n_vox,
        elapsed_s=elapsed,
    )


__all__ = [
    "CageHistogram",
    "combine_cage_histograms",
    "integrate_cage",
    "place_molecule_batch",
]
