"""Fast multiple-occupancy cage free-energy solvers for monatomic (spherical) guests.

Leverages a precomputed guest-independent 3D ``CagePotentialField`` so that
host-guest interactions are never recomputed during multi-particle integration.

Three complementary algorithms are provided:
1. ``double_occupancy_fft``:
   Exact deterministic O(N^3 log N) 3D FFT convolution for n = 2 (both pure A+A
   and heterogeneous A+B double occupancy), with zero sampling noise.
2. ``multi_occupancy_histogram``:
   Tempered 1-body Boltzmann importance sampling producing an exact, unbiased,
   temperature-independent 1D energy histogram ``g_n(W)`` [m^(3n)/bin] for n >= 2
   (pure or mixed).
3. ``multi_occupancy_sis``:
   1-body-field-guided Sequential Importance Sampling (SIS) with vectorized
   precomputed-field Metropolis rejuvenation, tracing the full ladder
   ``Z_1 -> Z_2 -> ... -> Z_{n_max}`` in a single sweep (ideal for high occupancy
   such as 4x H2 in sII 5^12 6^4 or sH 5^12 6^8 cages).

All free energies follow the configurational vdWP convention:
    Z_n(beta)  [m^(3n)],   f_n^cfg(T) = -(1 / beta) * ln Z_n(beta)  [kJ/mol]
so that the cage grand partition function is directly
    Xi_c(T, mu) = 1 + sum_{n=1}^{n_max} exp(beta * (n * mu - f_n^cfg(T)))
with ``mu = vdwp.chempot.ideal_gas_chemical_potential(T, fugacity)``.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.fft import irfftn, next_fast_len, rfftn

from vdwp import physconst as pc
from vdwp.cage.field import CagePotentialField
from vdwp.cage.molecules import (
    RigidMolecule,
    TIP4PICE_EPSILON_OO,
    TIP4PICE_SIGMA_OO,
    make_monatomic_lj,
)

AA3_TO_M3 = 1e-30

# Standard spherical/united-atom monatomic models for multi-occupancy benchmarks
H2_MICHELS = make_monatomic_lj("H2_Michels", sigma_aa=2.958, eps_k=36.7, mass=2.016)
AR_LJ = make_monatomic_lj("Ar_LJ", sigma_aa=3.405, eps_k=119.8, mass=39.948)
NE_LJ = make_monatomic_lj("Ne_LJ", sigma_aa=2.749, eps_k=35.6, mass=20.180)
N2_SPHERICAL = make_monatomic_lj("N2_sph", sigma_aa=3.698, eps_k=95.05, mass=28.014)


def _require_monatomic(mol: RigidMolecule) -> tuple[float, float]:
    """Verify molecule is a 1-site spherical LJ atom and return (sigma_aa, eps_kj)."""
    if mol.shape != "monatomic" or mol.n_sites != 1:
        raise ValueError(
            f"Multiple-occupancy solver expects a 1-site monatomic guest; "
            f"got {mol.name!r} (shape={mol.shape}, n_sites={mol.n_sites})."
        )
    return float(mol.sigma_aa[0]), float(mol.epsilon_kj[0])


def _cage_cavity_radius(field: CagePotentialField) -> float:
    """Return strict single-cage cavity radius [AA] preventing cube corners from entering neighbor cages."""
    return min(field.half_width_aa, max(field.min_wall_radius_aa - 0.60, 1.5))


def _cavity_mask_grid(field: CagePotentialField) -> NDArray[np.bool_]:
    """Return boolean 3D mask ``|r| <= R_cav`` strictly inside this single cage."""
    r_cav = _cage_cavity_radius(field)
    axis = field.axis_coords
    a2 = axis * axis
    r2 = a2[:, None, None] + a2[None, :, None] + a2[None, None, :]
    return r2 <= (r_cav * r_cav)


def _one_body_grid(
    field: CagePotentialField,
    mol: RigidMolecule,
    sigma_oo: float = TIP4PICE_SIGMA_OO,
    epsilon_oo: float = TIP4PICE_EPSILON_OO,
) -> NDArray[np.float64]:
    """Evaluate exact 1-body guest-water potential ``w_1(r)`` [kJ/mol] strictly inside the cage cavity."""
    _require_monatomic(mol)
    c12, c6 = mol.lorentz_berthelot_with_water(sigma_oo=sigma_oo, epsilon_oo=epsilon_oo)
    phi12 = np.maximum(field.s12_grid, 1e-2) ** (-12)
    phi6 = np.maximum(field.s6_grid, 1e-2) ** (-6)
    w1 = float(c12[0]) * phi12 - float(c6[0]) * phi6
    # Mask out cube corners that protrude beyond the water wall into neighboring cages
    return np.where(_cavity_mask_grid(field), w1, np.inf)


def _lj_pair_energy(r2: NDArray[np.float64], sigma: float, eps_kj: float) -> NDArray[np.float64]:
    """Vectorized 12-6 Lennard-Jones pair energy [kJ/mol] from squared distances ``r2`` [AA^2]."""
    # Clip tiny r2 so overflow never creates NaN (inf - inf)
    s2 = sigma * sigma
    # For r < 0.5 * sigma, LJ is > 1.6e4 * eps; cap inv_r2 at (2.2 / sigma)^2 for safe float64
    r2_safe = np.maximum(r2, (0.45 * sigma) ** 2)
    sr2 = s2 / r2_safe
    sr6 = sr2 * sr2 * sr2
    e = 4.0 * eps_kj * (sr6 * sr6 - sr6)
    return np.where(r2 <= (0.45 * sigma) ** 2, np.inf, e)


@dataclass
class DoubleOccupancyFFTResult:
    """Result of exact deterministic 3D FFT double-occupancy integration."""

    guest_a: str
    guest_b: str
    temperature: float
    is_pure: bool
    f1_a_kj: float  # Grid-based 1-body f_1^cfg(T) for guest A [kJ/mol]
    f1_b_kj: float  # Grid-based 1-body f_1^cfg(T) for guest B [kJ/mol]
    f2_kj: float  # Exact 2-body f_2^cfg(T) [kJ/mol]
    delta_f_1to2_kj: float  # Incremental f_2 - f_1(A) [kJ/mol]
    mean_energy_kj: float  # Exact 2-body <W_2>(T) [kJ/mol]
    marginal_density_b: NDArray[np.float64]  # Normalized 3D probability density of guest B
    elapsed_s: float


def double_occupancy_fft(
    field: CagePotentialField,
    guest_a: RigidMolecule,
    temperature: float,
    guest_b: RigidMolecule | None = None,
    *,
    sigma_oo: float = TIP4PICE_SIGMA_OO,
    epsilon_oo: float = TIP4PICE_EPSILON_OO,
    sigma_ab: float | None = None,
    eps_ab_kj: float | None = None,
) -> DoubleOccupancyFFTResult:
    """Compute exact deterministic double-occupancy free energy via 3D FFT convolution.

    Evaluates the 6D integral
        Z_AB(beta) = (1 / s_sym) * iint exp(-beta [w_A(r1) + w_B(r2) + u_AB(|r1-r2|)]) dr1 dr2
    in O(N^3 log N) time on the precomputed 3D grid without any Monte Carlo noise.
    Supports both pure double occupancy (``guest_b=None``, ``s_sym=2``) and
    heterogeneous double occupancy (``guest_b != None``, ``s_sym=1``).
    """
    t0 = time.perf_counter()
    is_pure = guest_b is None
    mol_b = guest_a if guest_b is None else guest_b

    sig_a, eps_a = _require_monatomic(guest_a)
    sig_b, eps_b = _require_monatomic(mol_b)
    sig_pair = 0.5 * (sig_a + sig_b) if sigma_ab is None else sigma_ab
    eps_pair = math.sqrt(eps_a * eps_b) if eps_ab_kj is None else eps_ab_kj

    beta = 1.0 / (pc.NkB * temperature)
    n = field.n_grid
    h = field.spacing_aa
    h3_m3 = (h**3) * AA3_TO_M3

    # 1-body grids and shifted Boltzmann weights (overflow-safe, strictly inside single cage)
    w_a = _one_body_grid(field, guest_a, sigma_oo=sigma_oo, epsilon_oo=epsilon_oo)
    w_a_fin = np.isfinite(w_a)
    w_a_min = float(np.min(w_a[w_a_fin]))
    rho_a = np.where(w_a_fin, np.exp(-beta * np.where(w_a_fin, w_a - w_a_min, 0.0)), 0.0)
    z1_a_log = math.log(float(np.sum(rho_a)) * h3_m3) - beta * w_a_min
    f1_a = -z1_a_log / beta

    if is_pure:
        w_b, w_b_fin, w_b_min, rho_b, f1_b = w_a, w_a_fin, w_a_min, rho_a, f1_a
    else:
        w_b = _one_body_grid(field, mol_b, sigma_oo=sigma_oo, epsilon_oo=epsilon_oo)
        w_b_fin = np.isfinite(w_b)
        w_b_min = float(np.min(w_b[w_b_fin]))
        rho_b = np.where(w_b_fin, np.exp(-beta * np.where(w_b_fin, w_b - w_b_min, 0.0)), 0.0)
        z1_b_log = math.log(float(np.sum(rho_b)) * h3_m3) - beta * w_b_min
        f1_b = -z1_b_log / beta

    # Zero-padded FFT size >= 2*n - 1 completely eliminates circular aliasing
    n_pad = int(next_fast_len(2 * n - 1, real=True))
    pad_shape = (n_pad, n_pad, n_pad)

    # Wrap-around signed displacements on the padded grid
    idx = np.arange(n_pad, dtype=np.float64)
    disp = np.where(idx <= n_pad // 2, idx, idx - n_pad) * h
    dx2 = disp * disp
    r2_pad = dx2[:, None, None] + dx2[None, :, None] + dx2[None, None, :]

    u_min = -eps_pair
    u_pad = _lj_pair_energy(r2_pad, sig_pair, eps_pair)
    u_fin = np.isfinite(u_pad)
    # Zero at origin (r=0 -> u=+inf -> K=0)
    k_boltz = np.where(u_fin, np.exp(-beta * np.where(u_fin, u_pad - u_min, 0.0)), 0.0)
    k_boltz[0, 0, 0] = 0.0

    # Exact 3D convolution via real-to-complex FFT
    rho_a_hat = rfftn(rho_a, s=pad_shape)
    k_hat = rfftn(k_boltz, s=pad_shape)
    conv_a = np.asarray(irfftn(rho_a_hat * k_hat, s=pad_shape), dtype=np.float64)[:n, :n, :n]
    # Clip tiny floating-point roundoff below zero
    conv_a = np.maximum(conv_a, 0.0)

    # Unnormalized 2-body marginal density for guest B: rho_B(r2) * (rho_A * K)(r2)
    marg_b = rho_b * conv_a
    i_shift = float(np.sum(marg_b))

    sym_factor = 2.0 if is_pure else 1.0
    if i_shift <= 0.0:
        f2 = float("inf")
        mean_u = float("nan")
        marg_norm = np.zeros_like(marg_b)
    else:
        log_z2 = (
            math.log(i_shift)
            + 2.0 * math.log(h3_m3)
            - math.log(sym_factor)
            - beta * (w_a_min + w_b_min + u_min)
        )
        f2 = -log_z2 / beta
        marg_norm = marg_b / i_shift

        # Exact 2-body mean energy <W_2> = <w_A + w_B + u_AB> via two extra convolutions
        # 1) <w_B> directly from marg_norm (safe against inf * 0 outside cavity)
        w_b_safe = np.where(w_b_fin, w_b, 0.0)
        mean_wb = float(np.sum(marg_norm * w_b_safe))
        # 2) <w_A>
        if is_pure:
            mean_wa = mean_wb
        else:
            w_a_safe = np.where(w_a_fin, w_a, 0.0)
            w_a_rho_a_hat = rfftn(w_a_safe * rho_a, s=pad_shape)
            conv_wa = np.asarray(irfftn(w_a_rho_a_hat * k_hat, s=pad_shape), dtype=np.float64)[
                :n, :n, :n
            ]
            mean_wa = float(np.sum(rho_b * conv_wa)) / i_shift
        # 3) <u_AB>
        u_pad_safe = np.where(u_fin, u_pad, 0.0)
        ku_pad = u_pad_safe * k_boltz
        ku_pad[0, 0, 0] = 0.0
        conv_u = np.asarray(
            irfftn(rho_a_hat * rfftn(ku_pad, s=pad_shape), s=pad_shape), dtype=np.float64
        )[:n, :n, :n]
        mean_uab = float(np.sum(rho_b * conv_u)) / i_shift
        mean_u = mean_wa + mean_wb + mean_uab

    elapsed = time.perf_counter() - t0
    return DoubleOccupancyFFTResult(
        guest_a=guest_a.name,
        guest_b=mol_b.name,
        temperature=temperature,
        is_pure=is_pure,
        f1_a_kj=f1_a,
        f1_b_kj=f1_b,
        f2_kj=f2,
        delta_f_1to2_kj=f2 - f1_a,
        mean_energy_kj=mean_u,
        marginal_density_b=marg_norm,
        elapsed_s=elapsed,
    )


@dataclass
class MultiOccupancyHistogram:
    """Temperature-independent 1D energy histogram ``g_n(W)`` [m^(3n)/bin] for n-fold occupancy."""

    guest_names: tuple[str, ...]
    n_guests: int
    structure: str
    cage_type: int
    bin_edges_kj: NDArray[np.float64]
    replicate_log_weights: NDArray[np.float64]  # (R, n_bins) log(g_b [m^(3n)]) (-inf where empty)
    w_min_kj: float
    n_total_samples: int
    acceptance_fraction: float
    elapsed_s: float

    @property
    def bin_centers_kj(self) -> NDArray[np.float64]:
        return 0.5 * (self.bin_edges_kj[:-1] + self.bin_edges_kj[1:])

    @property
    def n_replicates(self) -> int:
        return int(self.replicate_log_weights.shape[0])

    def free_energy(self, temperature: float) -> tuple[float, float]:
        """Return ``(f_n^cfg(T) [kJ/mol], standard_error [kJ/mol])`` at any temperature [K]."""
        beta = 1.0 / (pc.NkB * temperature)
        centers = self.bin_centers_kj
        log_z_reps = np.full(self.n_replicates, -np.inf, dtype=np.float64)
        for r in range(self.n_replicates):
            lw = self.replicate_log_weights[r]
            mask = np.isfinite(lw)
            if not np.any(mask):
                continue
            terms = lw[mask] - beta * centers[mask]
            t_max = float(np.max(terms))
            log_z_reps[r] = t_max + math.log(float(np.sum(np.exp(terms - t_max))))

        valid = np.isfinite(log_z_reps)
        if not np.any(valid):
            return float("inf"), float("nan")

        lz = log_z_reps[valid]
        lz_max = float(np.max(lz))
        log_z_mean = lz_max + math.log(float(np.mean(np.exp(lz - lz_max))))
        f_mean = -log_z_mean / beta
        if lz.size > 1:
            f_reps = -lz / beta
            se = float(np.std(f_reps, ddof=1) / math.sqrt(lz.size))
        else:
            se = 0.0
        return f_mean, se


def _build_1body_proposal(
    field: CagePotentialField,
    mol: RigidMolecule,
    proposal_temp_k: float,
    energy_window_kj: float = 40.0,
    sigma_oo: float = TIP4PICE_SIGMA_OO,
    epsilon_oo: float = TIP4PICE_EPSILON_OO,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], float]:
    """Build piecewise-constant tempered 1-body Boltzmann proposal on active 3D grid cells.

    Returns:
        ``(cell_centers [M_act, 3], cell_w1 [M_act], cdf [M_act], log_z_prop_m3)``
        where ``q(r) = exp(-beta_0 * (w_cell - w_min)) / Z_prop`` on each active cell of volume h^3.
    """
    beta0 = 1.0 / (pc.NkB * proposal_temp_k)
    w1_grid = _one_body_grid(field, mol, sigma_oo=sigma_oo, epsilon_oo=epsilon_oo)
    w_min = float(np.min(w1_grid))
    active = w1_grid <= (w_min + energy_window_kj)
    ix, iy, iz = np.where(active)
    axis = field.axis_coords
    centers = np.stack([axis[ix], axis[iy], axis[iz]], axis=1)  # (M_act, 3)
    w_act = w1_grid[active]

    unnorm = np.exp(-beta0 * (w_act - w_min))
    sum_u = float(np.sum(unnorm))
    probs = unnorm / sum_u
    cdf = np.cumsum(probs)
    cdf[-1] = 1.0

    # log(Z_prop [m^3]) = ln(h^3 * 1e-30 * sum_u) - beta0 * w_min
    h = field.spacing_aa
    log_z_prop_m3 = math.log(sum_u) + math.log((h**3) * AA3_TO_M3) - beta0 * w_min
    return centers, w_act, cdf, log_z_prop_m3


def multi_occupancy_histogram(
    field: CagePotentialField,
    guests: RigidMolecule | list[RigidMolecule] | tuple[RigidMolecule, ...],
    n_guests: int | None = None,
    *,
    n_samples_per_rep: int = 131_072,
    n_replicates: int = 8,
    proposal_temp_k: float = 600.0,
    proposal_window_kj: float = 40.0,
    histogram_window_kj: float = 120.0,
    bin_width_kj: float = 0.05,
    seed: int = 2026,
    sigma_oo: float = TIP4PICE_SIGMA_OO,
    epsilon_oo: float = TIP4PICE_EPSILON_OO,
) -> MultiOccupancyHistogram:
    """Compute an unbiased temperature-independent 1D energy histogram ``g_n(W)`` for n >= 2.

    Uses exact continuous jittering inside active 3D cells sampled from a tempered 1-body
    Boltzmann proposal ``p_0(r)``, evaluating continuous tricubic-spline 1-body energies and
    exact pairwise guest-guest LJ interactions.

    Args:
        field: Precomputed 3D ``CagePotentialField``.
        guests: Either a single monatomic ``RigidMolecule`` (with ``n_guests`` specified)
            or an explicit list/tuple of ``n`` monatomic ``RigidMolecule`` objects (pure or mixed).
        n_guests: Number of guests when ``guests`` is a single molecule.
    """
    t0 = time.perf_counter()
    if isinstance(guests, RigidMolecule):
        if n_guests is None or n_guests < 2:
            raise ValueError("Provide n_guests >= 2 when passing a single RigidMolecule.")
        mol_list = [guests] * n_guests
    else:
        mol_list = list(guests)
        if len(mol_list) < 2:
            raise ValueError("guests sequence must contain at least 2 molecules.")

    n_occ = len(mol_list)
    sig_list = []
    eps_list = []
    for m in mol_list:
        s, e = _require_monatomic(m)
        sig_list.append(s)
        eps_list.append(e)

    # Combinatorial symmetry factor = prod_species (n_species!)
    name_counts: dict[str, int] = {}
    for m in mol_list:
        name_counts[m.name] = name_counts.get(m.name, 0) + 1
    log_sym_fact = sum(math.lgamma(cnt + 1) for cnt in name_counts.values())

    # Build 1-body proposal per distinct species
    beta0 = 1.0 / (pc.NkB * proposal_temp_k)
    proposals: dict[str, tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], float]] = {}
    for m in mol_list:
        if m.name not in proposals:
            proposals[m.name] = _build_1body_proposal(
                field,
                m,
                proposal_temp_k=proposal_temp_k,
                energy_window_kj=proposal_window_kj,
                sigma_oo=sigma_oo,
                epsilon_oo=epsilon_oo,
            )

    h = field.spacing_aa
    # Precompute pair LJ parameters (i < j)
    pairs = [(i, j) for i in range(n_occ) for j in range(i + 1, n_occ)]
    pair_sig = [0.5 * (sig_list[i] + sig_list[j]) for i, j in pairs]
    pair_eps = [math.sqrt(eps_list[i] * eps_list[j]) for i, j in pairs]

    # Constant log factor: sum_i log_z_prop_i - log(sym_fact) - log(n_samples_per_rep)
    log_z_prop_sum = sum(proposals[m.name][3] for m in mol_list)
    log_prefactor = log_z_prop_sum - log_sym_fact - math.log(n_samples_per_rep)

    # First pass across replicates: collect finite energies & log importance weights
    rep_W: list[NDArray[np.float64]] = []
    rep_logw: list[NDArray[np.float64]] = []
    total_accepted = 0
    w_global_min = float("inf")

    for r in range(n_replicates):
        rng = np.random.default_rng(seed + r * 100_003)
        pos = np.empty((n_samples_per_rep, n_occ, 3), dtype=np.float64)
        w1_cell_sum = np.zeros(n_samples_per_rep, dtype=np.float64)
        w1_exact_sum = np.zeros(n_samples_per_rep, dtype=np.float64)

        for i, m in enumerate(mol_list):
            centers, w_act, cdf, _ = proposals[m.name]
            u = rng.random(n_samples_per_rep)
            c_idx = np.searchsorted(cdf, u, side="right")
            c_idx = np.minimum(c_idx, centers.shape[0] - 1)
            jitter = (rng.random((n_samples_per_rep, 3)) - 0.5) * h
            pos_i = centers[c_idx] + jitter
            pos[:, i, :] = pos_i
            w1_cell_sum += w_act[c_idx]
            w1_exact_sum += field.evaluate_molecule_batch(
                pos_i[:, None, :], m, order=3, sigma_oo=sigma_oo, epsilon_oo=epsilon_oo
            )

        # Pairwise guest-guest LJ energies (only O(n^2/2) distance norms!)
        u_gg = np.zeros(n_samples_per_rep, dtype=np.float64)
        for (i, j), s_ij, e_ij in zip(pairs, pair_sig, pair_eps):
            diff = pos[:, i, :] - pos[:, j, :]
            r2 = np.sum(diff * diff, axis=1)
            u_gg += _lj_pair_energy(r2, s_ij, e_ij)

        w_tot = w1_exact_sum + u_gg
        valid = np.isfinite(w_tot)
        n_acc = int(np.sum(valid))
        total_accepted += n_acc

        if n_acc > 0:
            w_v = w_tot[valid]
            # Exact log importance weight [log(m^(3n))]
            lw_v = log_prefactor + beta0 * w1_cell_sum[valid]
            rep_W.append(w_v)
            rep_logw.append(lw_v)
            w_global_min = min(w_global_min, float(np.min(w_v)))
        else:
            rep_W.append(np.empty(0, dtype=np.float64))
            rep_logw.append(np.empty(0, dtype=np.float64))

    total_samples = n_replicates * n_samples_per_rep
    acc_frac = total_accepted / max(1, total_samples)

    if not np.isfinite(w_global_min):
        elapsed = time.perf_counter() - t0
        return MultiOccupancyHistogram(
            guest_names=tuple(m.name for m in mol_list),
            n_guests=n_occ,
            structure=field.structure,
            cage_type=field.cage_type,
            bin_edges_kj=np.array([0.0, bin_width_kj], dtype=np.float64),
            replicate_log_weights=np.full((n_replicates, 1), -np.inf, dtype=np.float64),
            w_min_kj=float("inf"),
            n_total_samples=total_samples,
            acceptance_fraction=acc_frac,
            elapsed_s=elapsed,
        )

    e_lo = math.floor((w_global_min - 0.5 * bin_width_kj) / bin_width_kj) * bin_width_kj
    e_hi = e_lo + math.ceil((histogram_window_kj + bin_width_kj) / bin_width_kj) * bin_width_kj
    n_bins = int(round((e_hi - e_lo) / bin_width_kj))
    bin_edges = e_lo + bin_width_kj * np.arange(n_bins + 1, dtype=np.float64)

    # Accumulate weights in log-space (safe for m^(3n) ~ 1e-120 even at n=4!)
    rep_log_hist = np.full((n_replicates, n_bins), -np.inf, dtype=np.float64)
    for r in range(n_replicates):
        w_v = rep_W[r]
        lw_v = rep_logw[r]
        if w_v.size == 0:
            continue
        in_win = (w_v >= e_lo) & (w_v < e_hi)
        if not np.any(in_win):
            continue
        w_in = w_v[in_win]
        lw_in = lw_v[in_win]
        # Shift log weights by global max for safe np.bincount summation
        lw_shift = float(np.max(lw_in))
        bins_idx = np.floor((w_in - e_lo) / bin_width_kj).astype(np.int64)
        bins_idx = np.clip(bins_idx, 0, n_bins - 1)
        summed = np.bincount(bins_idx, weights=np.exp(lw_in - lw_shift), minlength=n_bins)
        pos_mask = summed > 0.0
        rep_log_hist[r, pos_mask] = lw_shift + np.log(summed[pos_mask])

    elapsed = time.perf_counter() - t0
    return MultiOccupancyHistogram(
        guest_names=tuple(m.name for m in mol_list),
        n_guests=n_occ,
        structure=field.structure,
        cage_type=field.cage_type,
        bin_edges_kj=bin_edges,
        replicate_log_weights=rep_log_hist,
        w_min_kj=w_global_min,
        n_total_samples=total_samples,
        acceptance_fraction=acc_frac,
        elapsed_s=elapsed,
    )


@dataclass
class MultiOccupancySISResult:
    """Sequential Importance Sampling ladder ``f_1(T), f_2(T), ..., f_{n_max}(T)``."""

    guest_name: str
    structure: str
    cage_type: int
    temperature: float
    n_max: int
    f_kj: dict[int, float]  # {n: f_n^cfg(T) [kJ/mol]}
    se_kj: dict[int, float]  # {n: standard error [kJ/mol]}
    delta_f_kj: dict[int, float]  # {n: f_n - f_{n-1} [kJ/mol]} (with f_0 = 0)
    ess_fraction: dict[int, float]  # Mean effective sample size fraction per step
    elapsed_s: float


def _systematic_resample(weights: NDArray[np.float64], rng: np.random.Generator) -> NDArray[np.int64]:
    """Low-variance systematic resampling of indices in ``0..M-1``."""
    m = weights.shape[0]
    cdf = np.cumsum(weights)
    cdf[-1] = 1.0
    u0 = rng.random() / m
    positions = u0 + np.arange(m, dtype=np.float64) / m
    return np.searchsorted(cdf, positions, side="right").clip(0, m - 1).astype(np.int64)


def multi_occupancy_sis(
    field: CagePotentialField,
    guest: RigidMolecule,
    temperature: float,
    n_max: int = 4,
    *,
    n_particles: int = 8192,
    n_replicates: int = 4,
    proposal_temp_k: float = 600.0,
    proposal_window_kj: float = 40.0,
    mcmc_steps: int = 6,
    mcmc_step_aa: float = 0.25,
    seed: int = 2026,
    sigma_oo: float = TIP4PICE_SIGMA_OO,
    epsilon_oo: float = TIP4PICE_EPSILON_OO,
) -> MultiOccupancySISResult:
    """Trace the full multiple-occupancy ladder ``f_1, f_2, ..., f_{n_max}`` at temperature ``T``.

    Uses 1-body-field-guided Sequential Importance Sampling with systematic resampling
    and fast vectorized Metropolis rejuvenation inside the precomputed 3D field.
    """
    t0 = time.perf_counter()
    sig_g, eps_g = _require_monatomic(guest)
    beta = 1.0 / (pc.NkB * temperature)
    beta0 = 1.0 / (pc.NkB * proposal_temp_k)
    h = field.spacing_aa

    centers, w_act, cdf, log_z_prop_m3 = _build_1body_proposal(
        field,
        guest,
        proposal_temp_k=proposal_temp_k,
        energy_window_kj=proposal_window_kj,
        sigma_oo=sigma_oo,
        epsilon_oo=epsilon_oo,
    )

    log_z_reps = np.full((n_replicates, n_max), -np.inf, dtype=np.float64)
    ess_reps = np.zeros((n_replicates, n_max), dtype=np.float64)

    for r in range(n_replicates):
        rng = np.random.default_rng(seed + r * 7919)

        # --- Step k = 1: exact 1-body importance sampling ---
        u = rng.random(n_particles)
        c_idx = np.minimum(np.searchsorted(cdf, u, side="right"), centers.shape[0] - 1)
        pos1 = centers[c_idx] + (rng.random((n_particles, 3)) - 0.5) * h
        w1 = field.evaluate_molecule_batch(
            pos1[:, None, :], guest, order=3, sigma_oo=sigma_oo, epsilon_oo=epsilon_oo
        )
        # log(alpha_1) = log_z_prop_m3 + beta0 * w_cell - beta * w1
        log_alpha = np.where(np.isfinite(w1), log_z_prop_m3 + beta0 * w_act[c_idx] - beta * w1, -np.inf)
        la_max = float(np.max(log_alpha))
        alpha_shifted = np.exp(log_alpha - la_max)
        mean_a = float(np.mean(alpha_shifted))
        log_z_curr = la_max + math.log(mean_a)
        log_z_reps[r, 0] = log_z_curr

        w_norm = alpha_shifted / np.sum(alpha_shifted)
        ess_reps[r, 0] = float(1.0 / (n_particles * np.sum(w_norm * w_norm)))

        # Resample to get an unweighted equilibrium 1-particle ensemble (M, 1, 3)
        idx_res = _systematic_resample(w_norm, rng)
        ensemble = pos1[idx_res][:, None, :]  # (M, 1, 3)
        ens_w1 = w1[idx_res][:, None]  # (M, 1)

        # --- Steps k = 2 .. n_max ---
        for k in range(2, n_max + 1):
            # Propose k-th atom from tempered 1-body field
            u = rng.random(n_particles)
            c_idx = np.minimum(np.searchsorted(cdf, u, side="right"), centers.shape[0] - 1)
            pos_new = centers[c_idx] + (rng.random((n_particles, 3)) - 0.5) * h
            w1_new = field.evaluate_molecule_batch(
                pos_new[:, None, :], guest, order=3, sigma_oo=sigma_oo, epsilon_oo=epsilon_oo
            )

            # Pairwise interaction with existing k-1 particles: (M, k-1)
            diff = ensemble - pos_new[:, None, :]
            r2 = np.sum(diff * diff, axis=2)
            u_add = np.sum(_lj_pair_energy(r2, sig_g, eps_g), axis=1)

            e_add = w1_new + u_add
            # Incremental log weight for Z_k / Z_{k-1} (including 1/k indistinguishability factor)
            log_inc = np.where(
                np.isfinite(e_add),
                log_z_prop_m3 - math.log(k) + beta0 * w_act[c_idx] - beta * e_add,
                -np.inf,
            )
            li_max = float(np.max(log_inc))
            if not np.isfinite(li_max):
                # Cage cannot accommodate k atoms
                break

            inc_shifted = np.exp(log_inc - li_max)
            mean_inc = float(np.mean(inc_shifted))
            log_z_curr = log_z_curr + li_max + math.log(mean_inc)
            log_z_reps[r, k - 1] = log_z_curr

            w_norm = inc_shifted / np.sum(inc_shifted)
            ess_reps[r, k - 1] = float(1.0 / (n_particles * np.sum(w_norm * w_norm)))

            if k == n_max:
                break

            # Systematic resample to unweighted k-particle ensemble (M, k, 3)
            idx_res = _systematic_resample(w_norm, rng)
            ensemble = np.concatenate(
                [ensemble[idx_res], pos_new[idx_res][:, None, :]], axis=1
            )
            ens_w1 = np.concatenate([ens_w1[idx_res], w1_new[idx_res][:, None]], axis=1)

            # Fast vectorized Metropolis MCMC rejuvenation inside the precomputed 3D field
            r_cav_sq = _cage_cavity_radius(field) ** 2
            for _ in range(mcmc_steps):
                for atom_j in range(k):
                    trial_pos = ensemble[:, atom_j, :] + rng.uniform(
                        -mcmc_step_aa, mcmc_step_aa, size=(n_particles, 3)
                    )
                    in_cav = np.sum(trial_pos * trial_pos, axis=1) <= r_cav_sq
                    trial_w1 = np.where(
                        in_cav,
                        field.evaluate_molecule_batch(
                            trial_pos[:, None, :],
                            guest,
                            order=3,
                            sigma_oo=sigma_oo,
                            epsilon_oo=epsilon_oo,
                        ),
                        np.inf,
                    )
                    # Pairwise energy change with the other k-1 atoms
                    other_mask = [i for i in range(k) if i != atom_j]
                    others = ensemble[:, other_mask, :]
                    r2_old = np.sum((others - ensemble[:, atom_j : atom_j + 1, :]) ** 2, axis=2)
                    r2_new = np.sum((others - trial_pos[:, None, :]) ** 2, axis=2)
                    u_old = np.sum(_lj_pair_energy(r2_old, sig_g, eps_g), axis=1)
                    u_new = np.sum(_lj_pair_energy(r2_new, sig_g, eps_g), axis=1)

                    d_e = (trial_w1 + u_new) - (ens_w1[:, atom_j] + u_old)
                    accept = np.isfinite(d_e) & (
                        (d_e <= 0.0) | (rng.random(n_particles) < np.exp(-beta * np.maximum(d_e, 0.0)))
                    )
                    if np.any(accept):
                        ensemble[accept, atom_j, :] = trial_pos[accept]
                        ens_w1[accept, atom_j] = trial_w1[accept]

    f_out: dict[int, float] = {}
    se_out: dict[int, float] = {}
    df_out: dict[int, float] = {}
    ess_out: dict[int, float] = {}
    prev_f = 0.0
    for k in range(1, n_max + 1):
        lz = log_z_reps[:, k - 1]
        valid = np.isfinite(lz)
        ess_out[k] = float(np.mean(ess_reps[:, k - 1]))
        if not np.any(valid):
            f_out[k] = float("inf")
            se_out[k] = float("nan")
            df_out[k] = float("inf")
            continue
        lz_v = lz[valid]
        lz_max = float(np.max(lz_v))
        log_z_mean = lz_max + math.log(float(np.mean(np.exp(lz_v - lz_max))))
        f_k = -log_z_mean / beta
        f_out[k] = f_k
        df_out[k] = f_k - prev_f
        prev_f = f_k
        if lz_v.size > 1:
            f_reps = -lz_v / beta
            se_out[k] = float(np.std(f_reps, ddof=1) / math.sqrt(lz_v.size))
        else:
            se_out[k] = 0.0

    elapsed = time.perf_counter() - t0
    return MultiOccupancySISResult(
        guest_name=guest.name,
        structure=field.structure,
        cage_type=field.cage_type,
        temperature=temperature,
        n_max=n_max,
        f_kj=f_out,
        se_kj=se_out,
        delta_f_kj=df_out,
        ess_fraction=ess_out,
        elapsed_s=elapsed,
    )


def cage_grand_potential_multi(
    temperature: float,
    mu_guest_kj: float,
    f_by_n_kj: dict[int, float],
) -> tuple[float, float, dict[int, float]]:
    """Evaluate multiple-occupancy vdWP cage grand potential and occupancy probabilities.

    Computes:
        Xi_c = 1 + sum_{n >= 1} exp(beta * (n * mu - f_n^cfg))
        omega_c = -R T ln(Xi_c)   [kJ/mol per cage]
        <n>_c   = sum_n n * p_n
        p_n     = exp(beta * (n * mu - f_n^cfg)) / Xi_c   (with p_0 = 1 / Xi_c)

    Returns:
        ``(omega_c_kj, mean_occupancy, probabilities_by_n)``.
    """
    beta = 1.0 / (pc.NkB * temperature)
    ns = [0] + sorted(n for n, fn in f_by_n_kj.items() if n >= 1 and np.isfinite(fn))
    log_terms = np.array(
        [0.0] + [beta * (n * mu_guest_kj - f_by_n_kj[n]) for n in ns[1:]],
        dtype=np.float64,
    )
    t_max = float(np.max(log_terms))
    exp_t = np.exp(log_terms - t_max)
    sum_e = float(np.sum(exp_t))
    log_xi = t_max + math.log(sum_e)
    omega_c = -log_xi / beta
    probs_arr = exp_t / sum_e
    probs = {n: float(p) for n, p in zip(ns, probs_arr)}
    mean_n = float(sum(n * p for n, p in probs.items()))
    return omega_c, mean_n, probs


__all__ = [
    "H2_MICHELS",
    "AR_LJ",
    "NE_LJ",
    "N2_SPHERICAL",
    "DoubleOccupancyFFTResult",
    "MultiOccupancyHistogram",
    "MultiOccupancySISResult",
    "double_occupancy_fft",
    "multi_occupancy_histogram",
    "multi_occupancy_sis",
    "cage_grand_potential_multi",
]
