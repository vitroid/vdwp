"""Single-component and multicomponent clathrate hydrate phase equilibrium solvers.

Provides plotting-free, fully typed thermodynamic solvers based on the
van der Waals--Platteeuw (vdWP) grand-potential formulation in effective fugacity
space, Kihara-LJD cage integration (``vdwp.ljd``), Peng--Robinson EOS (``vdwp.eos``),
and empty-hydrate reference thermodynamics (``vdwp.reference``).
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.optimize import brentq

from vdwp import chempot
from vdwp import physconst as pc
from vdwp.eos import (
    FluidCurve,
    compute_binary_fluid_curve,
    gas_fugacity_pure,
)
from vdwp.ljd import cage_free_energy_multishell
from vdwp.models import CageId, GuestParams, SI_PP72, SII_PP72, StructureParams
from vdwp.reference import (
    WaterPhase,
    active_water_phase,
    delta_mu_beta_water,
)

Float64Array = NDArray[np.float64]


@dataclass(frozen=True)
class BoundaryState:
    """Thermodynamic state of a single-component hydrate at a phase boundary."""

    mu_g: float                         # Guest chemical potential [kJ/mol]
    fugacity_Pa: float                  # Effective guest fugacity [Pa]
    occupancies: dict[CageId, float]    # {cage_id: occupancy theta_i}
    ratio: float                        # Guest/water molar ratio r = N_g / N_w
    mole_fraction: float                # Guest mole fraction x_g = r / (1 + r)
    hydration_number: float             # Hydration number n_H = 1 / r
    delta_mu_H: float                   # vdWP stabilization Delta mu_w^H [kJ/mol]


@dataclass(frozen=True)
class CoexistenceResult:
    """Water-rich and gas-rich coexistence boundaries of a single-component hydrate at (T, P)."""

    T: float
    P_Pa: float
    stable: bool
    delta_mu_beta_L: float              # Delta mu_w^(beta - W) [kJ/mol] (W = water_phase)
    phi: float                          # Gas fugacity coefficient [-]
    Z: float                            # Gas compressibility factor [-]
    water_rich: BoundaryState           # Lower bound r_min (W + H coexistence)
    gas_rich: BoundaryState             # Upper bound r_max (H + V coexistence)
    water_phase: Literal["liquid", "ice"] = "liquid"

    @property
    def delta_mu_beta_W(self) -> float:
        """Empty-hydrate reference potential ``Delta mu_w^(beta - W)`` [kJ/mol]."""
        return self.delta_mu_beta_L

    @property
    def width(self) -> float:
        """Single-phase composition width ``r_max - r_min`` (0 if unstable)."""
        return max(0.0, self.gas_rich.ratio - self.water_rich.ratio)


@dataclass(frozen=True)
class RidgePoint:
    """Point on a binary-guest 3-phase dissociation ridge (``L_w + H_alpha + V``)."""

    y2_gas: float
    T_diss: float
    structure: str
    f1_Pa: float
    f2_Pa: float
    r1: float
    r2: float

    @property
    def r_tot(self) -> float:
        return self.r1 + self.r2

    @property
    def z2_hyd(self) -> float:
        return self.r2 / self.r_tot if self.r_tot > 0.0 else 0.0


@dataclass(frozen=True)
class QuadruplePoint:
    """4-phase invariant structural transition point (``L_w + H_A + H_B + V``) at fixed P."""

    label: str
    structures: tuple[str, str]
    y2_gas: float
    T: float
    f1_Pa: float
    f2_Pa: float
    r_first: tuple[float, float]        # (r1, r2) in structures[0]
    r_second: tuple[float, float]       # (r1, r2) in structures[1]


def tieline_curve_z2r(
    p_first: tuple[float, float],
    p_second: tuple[float, float],
    n_pts: int = 10,
) -> tuple[Float64Array, Float64Array]:
    """Map a straight lever-rule tie-line in ``(r1, r2)`` to ``(z2, r)`` coordinates.

    Because ``r(w) = (1 - w) r_A + w r_B`` and ``z2(w) = r2(w) / r(w)``, a linear
    two-phase tie-line in ``(r1, r2)`` maps to a smooth rational curve in ``(z2, r)``
    whenever ``r_A != r_B``.
    """
    w = np.linspace(0.0, 1.0, n_pts, dtype=np.float64)
    r1 = (1.0 - w) * float(p_first[0]) + w * float(p_second[0])
    r2 = (1.0 - w) * float(p_first[1]) + w * float(p_second[1])
    r_tot = r1 + r2
    z2 = np.where(r_tot > 0.0, r2 / r_tot, 0.0)
    return z2, r_tot


@dataclass(frozen=True)
class CoexistenceBand:
    """Connected two-phase coexistence branch between two hydrate structures.

    Ordered monotonically from the water-rich three-phase edge (``W + H_A + H_B``)
    to the fluid-rich three-phase edge (``H_A + H_B + F``).
    """

    structures: tuple[str, str]
    f_points: Float64Array      # (K, 2) array of (f1, f2) [Pa] along Phi_A == Phi_B
    r_first: Float64Array       # (K, 2) array of (r1, r2) on structures[0] boundary
    r_second: Float64Array      # (K, 2) array of (r1, r2) on structures[1] boundary

    @property
    def polygon_r(self) -> Float64Array:
        """Closed ``(2K + 1, 2)`` polygon of the two-phase region in ``(r1, r2)``."""
        r1 = np.concatenate([self.r_first[:, 0], self.r_second[::-1, 0], [self.r_first[0, 0]]])
        r2 = np.concatenate([self.r_first[:, 1], self.r_second[::-1, 1], [self.r_first[0, 1]]])
        return np.column_stack([r1, r2])

    def polygon_z2r(self, n_cap: int = 8) -> Float64Array:
        """Closed polygon of the two-phase region in ``(z2, r)`` with exact lever-rule caps."""
        rt_a = self.r_first[:, 0] + self.r_first[:, 1]
        z_a = np.where(rt_a > 0.0, self.r_first[:, 1] / rt_a, 0.0)
        rt_b = self.r_second[:, 0] + self.r_second[:, 1]
        z_b = np.where(rt_b > 0.0, self.r_second[:, 1] / rt_b, 0.0)
        z_f, r_f = tieline_curve_z2r(
            (float(self.r_first[-1, 0]), float(self.r_first[-1, 1])),
            (float(self.r_second[-1, 0]), float(self.r_second[-1, 1])),
            n_pts=n_cap,
        )
        z_w, r_w = tieline_curve_z2r(
            (float(self.r_second[0, 0]), float(self.r_second[0, 1])),
            (float(self.r_first[0, 0]), float(self.r_first[0, 1])),
            n_pts=n_cap,
        )
        z_poly = np.concatenate([z_a, z_f[1:-1], z_b[::-1], z_w[1:]])
        r_poly = np.concatenate([rt_a, r_f[1:-1], rt_b[::-1], r_w[1:]])
        return np.column_stack([z_poly, r_poly])


@dataclass(frozen=True)
class StructuralTransitionPoint:
    """Three-phase structural transition state (``W + H_A + H_B`` or ``H_A + H_B + F``)."""

    T: float
    kind: Literal["water_rich", "fluid_rich"]
    water_phase: Literal["liquid", "ice"]
    f1_Pa: float
    f2_Pa: float
    r_first: tuple[float, float]        # (r1, r2) in structures[0]
    r_second: tuple[float, float]       # (r1, r2) in structures[1]

    @property
    def r_tot_first(self) -> float:
        return self.r_first[0] + self.r_first[1]

    @property
    def r_tot_second(self) -> float:
        return self.r_second[0] + self.r_second[1]

    @property
    def z2_first(self) -> float:
        rt = self.r_tot_first
        return self.r_first[1] / rt if rt > 0.0 else 0.0

    @property
    def z2_second(self) -> float:
        rt = self.r_tot_second
        return self.r_second[1] / rt if rt > 0.0 else 0.0


@dataclass(frozen=True)
class IsothermalSlice:
    """Isothermal cross-section of a binary-guest hydrate phase diagram at ``(T, P)``."""

    T: float
    P_Pa: float
    fluid_curve: FluidCurve
    thetas: Float64Array
    s_F: Float64Array
    s_W: Float64Array
    s_W_by_structure: dict[str, Float64Array]
    pts_f: dict[str, Float64Array]                      # {struct: (N, 2) array of (f1, f2) [Pa]}
    pts_r: dict[str, Float64Array]                      # {struct: (N, 2) array of (r1, r2)}
    loops_r: dict[str, list[Float64Array]]              # {struct: [closed (K, 2) polygon loops]}
    tielines_f: list[tuple[float, float]]               # [(f1, f2) [Pa] on sI-sII boundary]
    tielines_r: list[tuple[tuple[float, float], tuple[float, float]]]
    water_phase: Literal["liquid", "ice"] = "liquid"
    water_rich_transitions: tuple[tuple[float, float], ...] = ()
    fluid_rich_transitions: tuple[tuple[float, float], ...] = ()
    loops_f: dict[str, list[Float64Array]] = field(default_factory=dict)
    coexistence_bands: tuple[CoexistenceBand, ...] = ()


class HydrateSystem:
    """Precomputed Langmuir constants and reference potentials for arbitrary guests & structures.

    Supports any number ``M >= 1`` of guest species and any collection of hydrate
    crystal structures (1-shell or multi-shell), in liquid water, ice Ih, or
    automatic phase-switching (``water_phase="auto"``) mode.
    """

    def __init__(
        self,
        T: float,
        P_Pa: float,
        guests: Sequence[GuestParams],
        structures: Sequence[StructureParams],
        n_grid: int = 500,
        water_activity: float = 1.0,
        water_phase: WaterPhase = "auto",
    ) -> None:
        self.T: float = float(T)
        self.P_Pa: float = float(P_Pa)
        self.guests: tuple[GuestParams, ...] = tuple(guests)
        self.structures: dict[str, StructureParams] = {s.name: s for s in structures}
        self.RT: float = pc.NkB * self.T
        self.beta: float = 1.0 / self.RT
        self.water_phase: WaterPhase = water_phase
        if water_phase == "auto":
            ref_struct = structures[0] if structures else SI_PP72
            self.active_water_phase: Literal["liquid", "ice"] = active_water_phase(
                self.T, self.P_Pa, ref_struct, water_activity=water_activity
            )
        elif water_phase in ("liquid", "ice"):
            self.active_water_phase = water_phase
        else:
            raise ValueError(
                f"Unknown water_phase {water_phase!r}; expected 'auto', 'liquid', or 'ice'."
            )

        self.dmu_bW: dict[str, float] = {}
        self.dmu_bL: dict[str, float] = self.dmu_bW  # Backward-compatible alias
        self.f_cages: dict[str, dict[CageId, Float64Array]] = {}
        self.langmuir: dict[str, dict[CageId, Float64Array]] = {}

        for s in structures:
            self.dmu_bW[s.name] = delta_mu_beta_water(
                self.T,
                self.P_Pa,
                s,
                water_activity=water_activity,
                water_phase=water_phase,
            )
            self.f_cages[s.name] = {}
            self.langmuir[s.name] = {}
            for cage in s.cage_counts:
                shells = s.cage_shells(cage)
                fc_list: list[float] = []
                c_list: list[float] = []
                for g in self.guests:
                    fc = cage_free_energy_multishell(
                        shells, g.sigma, g.eps_k * pc.NkB, self.beta, a=g.a, n=n_grid
                    )
                    fc_list.append(fc)
                    c_list.append(float(np.exp(-self.beta * fc) / (pc.kB * self.T)))
                self.f_cages[s.name][cage] = np.array(fc_list, dtype=np.float64)
                self.langmuir[s.name][cage] = np.array(c_list, dtype=np.float64)

    def _prepare_fugacities(self, fugacities: Sequence[ArrayLike]) -> tuple[list[Float64Array], bool]:
        if len(fugacities) != len(self.guests):
            raise ValueError(
                f"Expected {len(self.guests)} fugacity components, got {len(fugacities)}."
            )
        arrs = [np.asarray(f, dtype=np.float64) for f in fugacities]
        is_scalar = all(a.ndim == 0 for a in arrs)
        bcast = [np.asarray(a, dtype=np.float64) for a in np.broadcast_arrays(*arrs)]
        return bcast, is_scalar

    def delta_mu_H(
        self, sname: str, fugacities: Sequence[ArrayLike]
    ) -> float | Float64Array:
        """vdWP stabilization ``Delta mu_w^H`` [kJ/mol] at effective fugacities ``(f_1, ..., f_M)`` [Pa]."""
        f_arrs, is_scalar = self._prepare_fugacities(fugacities)
        s = self.structures[sname]
        dmu_H = np.zeros_like(f_arrs[0], dtype=np.float64)
        for cage, count in s.cage_counts.items():
            alpha = count / s.nw
            C_vec = self.langmuir[sname][cage]
            denom = np.ones_like(f_arrs[0], dtype=np.float64)
            for k, f_k in enumerate(f_arrs):
                denom = denom + C_vec[k] * f_k
            dmu_H = dmu_H - self.RT * alpha * np.log(denom)
        return float(dmu_H) if is_scalar else dmu_H

    def phi_w(
        self, sname: str, fugacities: Sequence[ArrayLike]
    ) -> float | Float64Array:
        """Water chemical potential relative to pure water/ice ``Phi = mu_w^alpha - mu_w^W`` [kJ/mol]."""
        dmu = self.delta_mu_H(sname, fugacities)
        val = self.dmu_bW[sname] + dmu
        return float(val) if np.ndim(val) == 0 else np.asarray(val, dtype=np.float64)

    def occupancies(
        self, sname: str, fugacities: Sequence[ArrayLike]
    ) -> dict[CageId, list[float | Float64Array]]:
        """Cage occupancies ``{cage_id: [theta_{i,1}, ..., theta_{i,M}]}``."""
        f_arrs, is_scalar = self._prepare_fugacities(fugacities)
        s = self.structures[sname]
        occ: dict[CageId, list[float | Float64Array]] = {}
        for cage in s.cage_counts:
            C_vec = self.langmuir[sname][cage]
            terms = [C_vec[k] * f_arrs[k] for k in range(len(self.guests))]
            denom = np.ones_like(f_arrs[0], dtype=np.float64)
            for t in terms:
                denom = denom + t
            occ[cage] = [
                float(t / denom) if is_scalar else np.asarray(t / denom, dtype=np.float64)
                for t in terms
            ]
        return occ

    def composition(
        self, sname: str, fugacities: Sequence[ArrayLike]
    ) -> tuple[float | Float64Array, ...]:
        """Guest-to-water molar ratios ``(r_1, ..., r_M)`` where ``r_k = N_k / N_w``."""
        f_arrs, is_scalar = self._prepare_fugacities(fugacities)
        s = self.structures[sname]
        n_comp = len(self.guests)
        rs = [np.zeros_like(f_arrs[0], dtype=np.float64) for _ in range(n_comp)]
        for cage, count in s.cage_counts.items():
            alpha = count / s.nw
            C_vec = self.langmuir[sname][cage]
            terms = [C_vec[k] * f_arrs[k] for k in range(n_comp)]
            denom = np.ones_like(f_arrs[0], dtype=np.float64)
            for t in terms:
                denom = denom + t
            for k in range(n_comp):
                rs[k] = rs[k] + alpha * (terms[k] / denom)
        if is_scalar:
            return tuple(float(r) for r in rs)
        return tuple(rs)

    def solve_s_water_rich(self, sname: str, direction: Sequence[float]) -> float:
        """Solve ``Phi^alpha(s * direction) = 0`` for radial scale ``s > 0`` [Pa].

        Args:
            sname: Structure name in ``self.structures``.
            direction: Non-negative ray direction vector of length ``M`` (non-zero).

        Returns:
            Scalar scale ``s`` [Pa] such that ``Phi^alpha(s * d) = 0``, or ``inf`` if none.
        """
        d = np.asarray(direction, dtype=np.float64)
        if d.shape != (len(self.guests),) or np.all(d <= 0.0):
            raise ValueError("direction must be a non-zero non-negative vector matching guests.")

        def res(s_val: float) -> float:
            return float(self.phi_w(sname, [s_val * dk for dk in d]))

        if res(0.0) <= 0.0:
            return 0.0
        s_hi = 1.0e5
        while res(s_hi) > 0.0:
            s_hi *= 4.0
            if s_hi > 1e12:
                return float("inf")
        return float(brentq(res, 0.0, s_hi, xtol=1e-6, rtol=1e-11))


# ---------------------------------------------------------------------------
# Single-component coexistence & dissociation solvers
# ---------------------------------------------------------------------------


def _build_single_boundary(
    sys: HydrateSystem, sname: str, fugacity_Pa: float
) -> BoundaryState:
    mu_g = float(chempot.ideal_gas_chemical_potential(sys.T, fugacity_Pa))
    occ_raw = sys.occupancies(sname, [fugacity_Pa])
    occ = {cage: float(vals[0]) for cage, vals in occ_raw.items()}
    r_val = float(sys.composition(sname, [fugacity_Pa])[0])
    dmu_H = float(sys.delta_mu_H(sname, [fugacity_Pa]))
    return BoundaryState(
        mu_g=mu_g,
        fugacity_Pa=float(fugacity_Pa),
        occupancies=occ,
        ratio=r_val,
        mole_fraction=r_val / (1.0 + r_val),
        hydration_number=1.0 / r_val if r_val > 0.0 else float("inf"),
        delta_mu_H=dmu_H,
    )


def solve_water_rich_boundary(
    T: float,
    P_Pa: float,
    guest: GuestParams,
    structure: StructureParams = SI_PP72,
    n_grid: int = 500,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
) -> BoundaryState:
    """Solve the single-component water/ice-rich (``W + H``) lower composition boundary."""
    sys = HydrateSystem(
        T,
        P_Pa,
        [guest],
        [structure],
        n_grid=n_grid,
        water_activity=water_activity,
        water_phase=water_phase,
    )
    f_min = sys.solve_s_water_rich(structure.name, [1.0])
    return _build_single_boundary(sys, structure.name, f_min)


def solve_gas_rich_boundary(
    T: float,
    P_Pa: float,
    guest: GuestParams,
    structure: StructureParams = SI_PP72,
    use_eos: bool = True,
    n_grid: int = 500,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
) -> tuple[BoundaryState, float, float]:
    """Evaluate the single-component gas-rich (``H + V``) upper boundary ``(state, phi, Z)``."""
    sys = HydrateSystem(
        T,
        P_Pa,
        [guest],
        [structure],
        n_grid=n_grid,
        water_activity=water_activity,
        water_phase=water_phase,
    )
    f_g, phi, Z = gas_fugacity_pure(T, P_Pa, guest, use_eos=use_eos)
    return _build_single_boundary(sys, structure.name, f_g), phi, Z


def compute_single_coexistence(
    T: float,
    P_Pa: float,
    guest: GuestParams,
    structure: StructureParams = SI_PP72,
    use_eos: bool = True,
    n_grid: int = 500,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
) -> CoexistenceResult:
    """Compute both water/ice-rich and gas-rich hydrate boundaries for a single guest at ``(T, P)``."""
    sys = HydrateSystem(
        T,
        P_Pa,
        [guest],
        [structure],
        n_grid=n_grid,
        water_activity=water_activity,
        water_phase=water_phase,
    )
    f_min = sys.solve_s_water_rich(structure.name, [1.0])
    f_g, phi, Z = gas_fugacity_pure(T, P_Pa, guest, use_eos=use_eos)
    water_rich = _build_single_boundary(sys, structure.name, f_min)
    gas_rich = _build_single_boundary(sys, structure.name, f_g)
    return CoexistenceResult(
        T=float(T),
        P_Pa=float(P_Pa),
        stable=water_rich.fugacity_Pa <= gas_rich.fugacity_Pa * (1.0 + 1e-12),
        delta_mu_beta_L=sys.dmu_bW[structure.name],
        phi=phi,
        Z=Z,
        water_rich=water_rich,
        gas_rich=gas_rich,
        water_phase=sys.active_water_phase,
    )


def solve_dissociation_temperature(
    P_Pa: float,
    guest: GuestParams,
    structure: StructureParams = SI_PP72,
    use_eos: bool = True,
    T_min: float = 200.0,
    T_max: float = 330.0,
    n_grid: int = 500,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
) -> float:
    """Solve for the 3-phase (``W + H + V``) dissociation temperature ``T_diss(P)`` [K]."""

    def res(T: float) -> float:
        sys = HydrateSystem(
            T,
            P_Pa,
            [guest],
            [structure],
            n_grid=n_grid,
            water_activity=water_activity,
            water_phase=water_phase,
        )
        f_g, _, _ = gas_fugacity_pure(T, P_Pa, guest, use_eos=use_eos)
        return float(sys.phi_w(structure.name, [f_g]))

    return float(brentq(res, T_min, T_max, xtol=1e-8, rtol=1e-9))


def solve_dissociation_pressure(
    T: float,
    guest: GuestParams,
    structure: StructureParams = SI_PP72,
    use_eos: bool = True,
    P_min: float = 1.0e3,
    P_max: float = 5.0e7,
    n_grid: int = 500,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
) -> float:
    """Solve for the 3-phase (``W + H + V``) dissociation pressure ``P_diss(T)`` [Pa]."""

    def res(P_val: float) -> float:
        sys = HydrateSystem(
            T,
            P_val,
            [guest],
            [structure],
            n_grid=n_grid,
            water_activity=water_activity,
            water_phase=water_phase,
        )
        f_g, _, _ = gas_fugacity_pure(T, P_val, guest, use_eos=use_eos)
        return float(sys.phi_w(structure.name, [f_g]))

    return float(brentq(res, P_min, P_max, xtol=1.0, rtol=1e-9))


# ---------------------------------------------------------------------------
# Binary mixed-gas coexistence & structural polymorphism solvers
# ---------------------------------------------------------------------------


def compute_binary_three_phase_ridge(
    P_Pa: float,
    guests: Sequence[GuestParams],
    structures: Sequence[StructureParams] = (SI_PP72, SII_PP72),
    use_eos: bool = True,
    kij: ArrayLike | None = None,
    n_y: int = 120,
    T_min: float = 200.0,
    T_max: float = 320.0,
    n_grid: int = 500,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
) -> tuple[dict[str, list[RidgePoint]], list[QuadruplePoint]]:
    """Compute 3-phase dissociation ridges across ``y_2 in [0, 1]`` and locate 4-phase transitions.

    If a structure cannot stabilize at a given ``y_2`` even at ``T_min`` (e.g. sI in pure
    propane), its ``RidgePoint`` is recorded with ``T_diss = nan``.

    Args:
        P_Pa: Fixed pressure [Pa].
        guests: Pair of guest species ``(guest1, guest2)``.
        structures: Competing hydrate crystal structures (at least 1; 4-phase points
            are located between ``structures[0]`` and ``structures[1]`` when 2 are given).
        use_eos: Use Peng--Robinson EOS (with VLE hull clipping) if True.
        kij: Optional ``(2, 2)`` binary interaction parameter matrix.
        n_y: Number of interior mole-fraction grid points.
        T_min, T_max: Temperature bracket [K] for root finding.
        n_grid: Radial LJD quadrature points.
        water_activity: Liquid water activity ``a_w`` (default ``1.0``).
        water_phase: ``"auto"``, ``"liquid"``, or ``"ice"``.

    Returns:
        ``(ridges_by_structure, quadruple_points)``.
    """
    if len(guests) != 2:
        raise ValueError(f"Expected 2 guests, got {len(guests)}.")

    y2_grid = np.unique(
        np.concatenate([
            np.array([0.0]),
            np.geomspace(1e-5, 0.05, 45),
            np.linspace(0.05, 0.95, n_y),
            1.0 - np.geomspace(1e-5, 0.05, 45),
            np.array([1.0]),
        ])
    )
    fc_cache: dict[float, FluidCurve] = {}

    def get_fluid_f(T: float, y2: float) -> tuple[float, float]:
        if not use_eos:
            return (1.0 - y2) * P_Pa, y2 * P_Pa
        key = round(T, 4)
        if key not in fc_cache:
            fc_cache[key] = compute_binary_fluid_curve(
                T, P_Pa, guests, use_eos=True, kij=kij, n_pts=200
            )
        return fc_cache[key].fugacity_at_y2(y2)

    def solve_at_y2(y2: float) -> tuple[dict[str, float], dict[str, RidgePoint]]:
        t_map: dict[str, float] = {}
        pt_map: dict[str, RidgePoint] = {}
        for s in structures:
            def res(T: float) -> float:
                sys = HydrateSystem(
                    T,
                    P_Pa,
                    guests,
                    [s],
                    n_grid=n_grid,
                    water_activity=water_activity,
                    water_phase=water_phase,
                )
                f1, f2 = get_fluid_f(T, y2)
                return float(sys.phi_w(s.name, [f1, f2]))

            r_lo = res(T_min)
            r_hi = res(T_max)
            if r_lo * r_hi > 0.0:
                t_map[s.name] = float("nan")
                pt_map[s.name] = RidgePoint(
                    y2_gas=float(y2),
                    T_diss=float("nan"),
                    structure=s.name,
                    f1_Pa=float("nan"),
                    f2_Pa=float("nan"),
                    r1=float("nan"),
                    r2=float("nan"),
                )
                continue

            Td = float(brentq(res, T_min, T_max, xtol=1e-6, rtol=1e-8))
            sys = HydrateSystem(
                Td,
                P_Pa,
                guests,
                [s],
                n_grid=n_grid,
                water_activity=water_activity,
                water_phase=water_phase,
            )
            f1, f2 = get_fluid_f(Td, y2)
            r1, r2 = sys.composition(s.name, [f1, f2])
            t_map[s.name] = Td
            pt_map[s.name] = RidgePoint(
                y2_gas=float(y2),
                T_diss=Td,
                structure=s.name,
                f1_Pa=float(f1),
                f2_Pa=float(f2),
                r1=float(r1),
                r2=float(r2),
            )
        return t_map, pt_map

    ridges: dict[str, list[RidgePoint]] = {s.name: [] for s in structures}
    t_series: dict[str, list[float]] = {s.name: [] for s in structures}
    for y2 in y2_grid:
        t_map, pt_map = solve_at_y2(float(y2))
        for s in structures:
            ridges[s.name].append(pt_map[s.name])
            t_series[s.name].append(t_map[s.name])

    quads: list[QuadruplePoint] = []
    if len(structures) >= 2:
        sA, sB = structures[0].name, structures[1].name
        diffs = [t_series[sB][i] - t_series[sA][i] for i in range(len(y2_grid))]
        for i in range(len(y2_grid) - 1):
            d0, d1 = diffs[i], diffs[i + 1]
            if not (np.isfinite(d0) and np.isfinite(d1)):
                continue
            if d0 * d1 <= 0.0 and d0 != d1:
                def diff_fn(y2_val: float) -> float:
                    tm, _ = solve_at_y2(y2_val)
                    return tm[sB] - tm[sA]

                y2_q = float(brentq(diff_fn, float(y2_grid[i]), float(y2_grid[i + 1]), xtol=1e-9))
                tm, pm = solve_at_y2(y2_q)
                pA, pB = pm[sA], pm[sB]
                direction = f"{sA} -> {sB}" if d1 > d0 else f"{sB} -> {sA}"
                quads.append(
                    QuadruplePoint(
                        label=f"Q_{len(quads) + 1} ({direction})",
                        structures=(sA, sB),
                        y2_gas=y2_q,
                        T=tm[sA],
                        f1_Pa=pA.f1_Pa,
                        f2_Pa=pA.f2_Pa,
                        r_first=(pA.r1, pA.r2),
                        r_second=(pB.r1, pB.r2),
                    )
                )

    return ridges, quads


def extract_binary_isothermal_domains(
    T: float,
    P_Pa: float,
    guests: Sequence[GuestParams],
    structures: Sequence[StructureParams] = (SI_PP72, SII_PP72),
    use_eos: bool = True,
    kij: ArrayLike | None = None,
    n_theta: int = 320,
    n_s: int = 90,
    n_grid: int = 500,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
) -> IsothermalSlice:
    """Compute the exact isothermal cross-section of a binary-guest hydrate at ``(T, P)``.

    Evaluates single-phase stability domains and closed composition polygons for
    two competing structures (e.g. ``sI`` and ``sII``), exact 3-phase structural
    transition vertices (``W + sI + sII`` and ``sI + sII + F``), and dense two-phase
    ``sI + sII`` tie-lines.

    Args:
        T: Temperature [K].
        P_Pa: Pressure [Pa].
        guests: Pair of ``GuestParams`` ``(guest1, guest2)``.
        structures: Pair of competing ``StructureParams`` (e.g. ``(SI_PP72, SII_PP72)``).
        use_eos: Use Peng--Robinson EOS (with VLE hull clipping) if True.
        kij: Optional ``(2, 2)`` binary interaction parameter matrix.
        n_theta: Number of uniform polar rays in ``(f_1, f_2)`` space.
        n_s: Radial sample points per ray inside each stable domain.
        n_grid: Radial LJD quadrature points.
        water_activity: Liquid water activity ``a_w`` (default ``1.0``).
        water_phase: ``"auto"``, ``"liquid"``, or ``"ice"``.

    Returns:
        ``IsothermalSlice`` containing fluid boundary, water/ice-rich boundaries,
        single-phase point clouds/polygons, 3-phase transition vertices, and tie-lines.
    """
    if len(guests) != 2 or len(structures) != 2:
        raise ValueError("extract_binary_isothermal_domains expects 2 guests and 2 structures.")

    sA, sB = structures[0].name, structures[1].name
    sys = HydrateSystem(
        T,
        P_Pa,
        guests,
        structures,
        n_grid=n_grid,
        water_activity=water_activity,
        water_phase=water_phase,
    )
    fc = compute_binary_fluid_curve(T, P_Pa, guests, use_eos=use_eos, kij=kij)

    extra_thetas: list[float] = []
    if fc.has_vle:
        # Include exact VLE pinch angle(s) where y2 jumps across the clipped dome
        dy = np.diff(fc.y2)
        for idx_j in np.where(dy > 0.02)[0]:
            extra_thetas.append(float(fc.theta[idx_j]))
            extra_thetas.append(float(fc.theta[idx_j + 1]))

    base_thetas = np.unique(
        np.concatenate([
            np.array([0.0]),
            np.geomspace(1e-5, 0.08, 90),
            np.linspace(0.08, 0.5 * np.pi - 0.08, n_theta),
            0.5 * np.pi - np.geomspace(1e-5, 0.08, 30),
            np.array([0.5 * np.pi]),
            np.array(extra_thetas, dtype=np.float64),
        ])
    )

    def _s_w_pair(th: float) -> tuple[float, float]:
        ct, st = float(np.cos(th)), float(np.sin(th))
        return (
            sys.solve_s_water_rich(sA, [ct, st]),
            sys.solve_s_water_rich(sB, [ct, st]),
        )

    def _phi_f_diff(th: float) -> float:
        sf = float(fc.s_max(th))
        ct, st = float(np.cos(th)), float(np.sin(th))
        return float(sys.phi_w(sB, [sf * ct, sf * st])) - float(
            sys.phi_w(sA, [sf * ct, sf * st])
        )

    # Locate exact 3-phase structural transition angles on W+H and H+F boundaries,
    # as well as exact pinch-off / detachment angles where s_W(theta) == s_F(theta).
    sW_base_A = np.array([sys.solve_s_water_rich(sA, [float(np.cos(t)), float(np.sin(t))]) for t in base_thetas])
    sW_base_B = np.array([sys.solve_s_water_rich(sB, [float(np.cos(t)), float(np.sin(t))]) for t in base_thetas])
    sF_base = fc.s_max(base_thetas)
    phiF_base_A = np.asarray(
        sys.phi_w(sA, [sF_base * np.cos(base_thetas), sF_base * np.sin(base_thetas)]),
        dtype=np.float64,
    )
    phiF_base_B = np.asarray(
        sys.phi_w(sB, [sF_base * np.cos(base_thetas), sF_base * np.sin(base_thetas)]),
        dtype=np.float64,
    )
    dF_base = phiF_base_B - phiF_base_A
    phi_min_base = np.minimum(phiF_base_A, phiF_base_B)

    def _phi_min_on_F(th: float) -> float:
        sf = float(fc.s_max(th))
        ct, st = float(np.cos(th)), float(np.sin(th))
        return min(
            float(sys.phi_w(sA, [sf * ct, sf * st])),
            float(sys.phi_w(sB, [sf * ct, sf * st])),
        )

    water_rich_transitions: list[tuple[float, float]] = []
    fluid_rich_transitions: list[tuple[float, float]] = []
    pinch_thetas: list[float] = []
    refined_thetas: list[float] = []

    dW_base = sW_base_B - sW_base_A
    for i in range(len(base_thetas) - 1):
        if np.isfinite(dW_base[i]) and np.isfinite(dW_base[i + 1]):
            if dW_base[i] * dW_base[i + 1] <= 0.0 and dW_base[i] != dW_base[i + 1]:
                def _diff_w(th_val: float) -> float:
                    sa, sb = _s_w_pair(th_val)
                    return sb - sa

                th_w = float(brentq(_diff_w, float(base_thetas[i]), float(base_thetas[i + 1]), xtol=1e-11))
                sa_w, _ = _s_w_pair(th_w)
                if sa_w <= float(fc.s_max(th_w)) * (1.0 + 1e-9):
                    water_rich_transitions.append((sa_w * float(np.cos(th_w)), sa_w * float(np.sin(th_w))))
                    refined_thetas.extend([max(0.0, th_w - 1e-7), th_w, min(0.5 * np.pi, th_w + 1e-7)])

        if np.isfinite(dF_base[i]) and np.isfinite(dF_base[i + 1]):
            if dF_base[i] * dF_base[i + 1] <= 0.0 and dF_base[i] != dF_base[i + 1]:
                th_f = float(brentq(_phi_f_diff, float(base_thetas[i]), float(base_thetas[i + 1]), xtol=1e-11))
                sf_f = float(fc.s_max(th_f))
                f1_f, f2_f = sf_f * float(np.cos(th_f)), sf_f * float(np.sin(th_f))
                if float(sys.phi_w(sA, [f1_f, f2_f])) <= 1e-7:
                    fluid_rich_transitions.append((f1_f, f2_f))
                    refined_thetas.extend([max(0.0, th_f - 1e-7), th_f, min(0.5 * np.pi, th_f + 1e-7)])

        if np.isfinite(phi_min_base[i]) and np.isfinite(phi_min_base[i + 1]):
            if phi_min_base[i] * phi_min_base[i + 1] <= 0.0 and phi_min_base[i] != phi_min_base[i + 1]:
                th_p = float(brentq(_phi_min_on_F, float(base_thetas[i]), float(base_thetas[i + 1]), xtol=1e-11))
                pinch_thetas.append(th_p)
                refined_thetas.extend([max(0.0, th_p - 1e-7), th_p, min(0.5 * np.pi, th_p + 1e-7)])

    # Densify narrow detached floating islands between consecutive pinch-off roots
    if len(pinch_thetas) >= 2:
        p_sorted = sorted(pinch_thetas)
        for th_a, th_b in zip(p_sorted[:-1], p_sorted[1:]):
            if 1e-5 < (th_b - th_a) < 0.25 and _phi_min_on_F(0.5 * (th_a + th_b)) < 0.0:
                refined_thetas.extend(np.linspace(th_a, th_b, 28).tolist())

    # Add fine angular samples between each water-rich / fluid-rich transition pair
    for f1_w, f2_w in water_rich_transitions:
        th_w = float(np.arctan2(f2_w, f1_w))
        if fluid_rich_transitions:
            th_f = min(
                (float(np.arctan2(y, x)) for x, y in fluid_rich_transitions),
                key=lambda t: abs(t - th_w),
            )
            if abs(th_f - th_w) > 1e-6:
                refined_thetas.extend(np.linspace(th_w, th_f, 18).tolist())

    thetas = np.unique(np.concatenate([base_thetas, np.array(refined_thetas, dtype=np.float64)]))
    s_F = fc.s_max(thetas)
    s_W_map: dict[str, Float64Array] = {
        s.name: np.array(
            [sys.solve_s_water_rich(s.name, [float(np.cos(th)), float(np.sin(th))]) for th in thetas],
            dtype=np.float64,
        )
        for s in structures
    }
    s_W = np.minimum(s_W_map[sA], s_W_map[sB])

    pts_f_lists: dict[str, list[Float64Array]] = {sA: [], sB: []}
    pts_r_lists: dict[str, list[Float64Array]] = {sA: [], sB: []}
    intervals: dict[str, list[tuple[float, float] | None]] = {sA: [], sB: []}
    tielines_f: list[tuple[float, float]] = []
    tielines_r: list[tuple[tuple[float, float], tuple[float, float]]] = []

    for j, th in enumerate(thetas):
        if s_W[j] >= s_F[j]:
            intervals[sA].append(None)
            intervals[sB].append(None)
            continue

        ct, st = float(np.cos(th)), float(np.sin(th))
        s_lo, s_hi = float(s_W[j]), float(s_F[j])

        def diff_s(s_val: float) -> float:
            return float(sys.phi_w(sB, [s_val * ct, s_val * st])) - float(
                sys.phi_w(sA, [s_val * ct, s_val * st])
            )

        s_probe = np.linspace(s_lo, s_hi, 25)
        d_probe = np.asarray(sys.phi_w(sB, [s_probe * ct, s_probe * st])) - np.asarray(
            sys.phi_w(sA, [s_probe * ct, s_probe * st])
        )
        crossings: list[float] = []
        for k in range(len(s_probe) - 1):
            if d_probe[k] * d_probe[k + 1] <= 0.0 and d_probe[k] != d_probe[k + 1]:
                sc = float(brentq(diff_s, float(s_probe[k]), float(s_probe[k + 1]), xtol=1e-6))
                crossings.append(sc)
                f1c, f2c = sc * ct, sc * st
                tielines_f.append((f1c, f2c))
                r1_A, r2_A = sys.composition(sA, [f1c, f2c])
                r1_B, r2_B = sys.composition(sB, [f1c, f2c])
                tielines_r.append(
                    ((float(r1_A), float(r2_A)), (float(r1_B), float(r2_B)))
                )

        edges = [s_lo] + sorted(crossings) + [s_hi]
        seg_for: dict[str, tuple[float, float] | None] = {sA: None, sB: None}
        for a_e, b_e in zip(edges[:-1], edges[1:]):
            if b_e - a_e < 1e-9:
                continue
            winner = sB if diff_s(0.5 * (a_e + b_e)) < 0.0 else sA
            seg_for[winner] = (a_e, b_e)
            s_vals = np.linspace(a_e, b_e, n_s)
            f1_v, f2_v = s_vals * ct, s_vals * st
            r1_v, r2_v = sys.composition(winner, [f1_v, f2_v])
            pts_f_lists[winner].append(np.column_stack([f1_v, f2_v]))
            pts_r_lists[winner].append(np.column_stack([r1_v, r2_v]))

        intervals[sA].append(seg_for[sA])
        intervals[sB].append(seg_for[sB])

    # Trace each sI-sII coexistence curve from W+sI+sII to sI+sII+F using chord-normal
    # continuation, which works reliably even when polar radius s is decreasing or curved.
    coexistence_bands: list[CoexistenceBand] = []
    if water_rich_transitions and fluid_rich_transitions:
        dense_tl_f: list[tuple[float, float]] = []
        dense_tl_r: list[tuple[tuple[float, float], tuple[float, float]]] = []
        w_sorted = sorted(water_rich_transitions, key=lambda pt: float(np.arctan2(pt[1], pt[0])))
        f_sorted = sorted(fluid_rich_transitions, key=lambda pt: float(np.arctan2(pt[1], pt[0])))

        # Pair W+sI+sII and sI+sII+F endpoints: when counts match, monotonic angular order
        # is topologically unique; when unequal (e.g. a coexistence curve exits through a
        # pure-component axis f1=0 or f2=0), match globally closest pairs in angle first.
        if len(w_sorted) == len(f_sorted):
            endpoint_pairs = list(zip(w_sorted, f_sorted))
        else:
            candidates = sorted(
                (
                    (
                        abs(
                            float(np.arctan2(f_sorted[fi][1], f_sorted[fi][0]))
                            - float(np.arctan2(w_sorted[wi][1], w_sorted[wi][0]))
                        ),
                        wi,
                        fi,
                    )
                    for wi in range(len(w_sorted))
                    for fi in range(len(f_sorted))
                ),
                key=lambda item: item[0],
            )
            endpoint_pairs = []
            used_w: set[int] = set()
            used_f: set[int] = set()
            for dist, wi, fi in candidates:
                if wi in used_w or fi in used_f:
                    continue
                used_w.add(wi)
                used_f.add(fi)
                endpoint_pairs.append((w_sorted[wi], f_sorted[fi]))
            endpoint_pairs.sort(key=lambda pair: float(np.arctan2(pair[0][1], pair[0][0])))

        for (f1_w, f2_w), (f1_f, f2_f) in endpoint_pairs:
            df1 = f1_f - f1_w
            df2 = f2_f - f2_w
            chord_len = float(np.hypot(df1, df2))
            if chord_len < 1e-9:
                continue
            # Unit normal to the chord in (f1, f2) space
            n1, n2 = -df2 / chord_len, df1 / chord_len
            band_f: list[tuple[float, float]] = []
            band_rA: list[tuple[float, float]] = []
            band_rB: list[tuple[float, float]] = []

            def _record_point(f1c: float, f2c: float) -> None:
                dense_tl_f.append((f1c, f2c))
                r1_A, r2_A = sys.composition(sA, [f1c, f2c])
                r1_B, r2_B = sys.composition(sB, [f1c, f2c])
                pA = (float(r1_A), float(r2_A))
                pB = (float(r1_B), float(r2_B))
                dense_tl_r.append((pA, pB))
                band_f.append((f1c, f2c))
                band_rA.append(pA)
                band_rB.append(pB)

            _record_point(f1_w, f2_w)
            tau_prev = 0.0
            for u in np.linspace(0.0, 1.0, 25)[1:-1]:
                b1 = f1_w + float(u) * df1
                b2 = f2_w + float(u) * df2

                def _diff_tau(tau: float) -> float:
                    x = b1 + tau * n1
                    y = b2 + tau * n2
                    if x < 0.0 or y < 0.0:
                        return float("nan")
                    return float(sys.phi_w(sB, [x, y])) - float(sys.phi_w(sA, [x, y]))

                # Bracket root around tau_prev with geometrically expanding half-widths
                # constrained to the non-negative quadrant f1 >= 0, f2 >= 0.
                tau_min_quad = -float("inf")
                tau_max_quad = float("inf")
                for b_c, n_c in ((b1, n1), (b2, n2)):
                    if n_c > 1e-15:
                        tau_min_quad = max(tau_min_quad, -b_c / n_c)
                    elif n_c < -1e-15:
                        tau_max_quad = min(tau_max_quad, -b_c / n_c)

                found_tau: float | None = None
                for scale in (0.02, 0.06, 0.18, 0.50, 1.50):
                    hw = max(scale * chord_len, 100.0)
                    lo = max(tau_min_quad, tau_prev - hw)
                    hi = min(tau_max_quad, tau_prev + hw)
                    if hi <= lo:
                        continue
                    v_lo, v_hi = _diff_tau(lo), _diff_tau(hi)
                    if np.isfinite(v_lo) and np.isfinite(v_hi) and v_lo * v_hi <= 0.0 and v_lo != v_hi:
                        found_tau = float(brentq(_diff_tau, lo, hi, xtol=1e-6, rtol=1e-10))
                        break

                if found_tau is not None:
                    f1c = b1 + found_tau * n1
                    f2c = b2 + found_tau * n2
                    th_c = float(np.arctan2(f2c, f1c))
                    s_c = float(np.hypot(f1c, f2c))
                    if s_c <= float(fc.s_max(th_c)) * (1.0 + 1e-6) and float(sys.phi_w(sA, [f1c, f2c])) <= 1e-5:
                        tau_prev = found_tau
                        _record_point(f1c, f2c)

            _record_point(f1_f, f2_f)
            if len(band_f) >= 2:
                coexistence_bands.append(
                    CoexistenceBand(
                        structures=(sA, sB),
                        f_points=np.asarray(band_f, dtype=np.float64),
                        r_first=np.asarray(band_rA, dtype=np.float64),
                        r_second=np.asarray(band_rB, dtype=np.float64),
                    )
                )
        if len(dense_tl_f) >= len(tielines_f):
            tielines_f = dense_tl_f
            tielines_r = dense_tl_r

    loops_f: dict[str, list[Float64Array]] = {sA: [], sB: []}
    loops_r: dict[str, list[Float64Array]] = {sA: [], sB: []}
    for sname in (sA, sB):
        segs = intervals[sname]
        j = 0
        while j < len(thetas):
            if segs[j] is None:
                j += 1
                continue
            j_start = j
            while j < len(thetas) and segs[j] is not None:
                j += 1
            j_end = j
            if j_end - j_start < 2:
                continue
            lo_f1, lo_f2, hi_f1, hi_f2 = [], [], [], []
            for k in range(j_start, j_end):
                seg = segs[k]
                assert seg is not None
                a_e, b_e = seg
                ct, st = float(np.cos(thetas[k])), float(np.sin(thetas[k]))
                lo_f1.append(a_e * ct)
                lo_f2.append(a_e * st)
                hi_f1.append(b_e * ct)
                hi_f2.append(b_e * st)
            loop_f1 = np.concatenate([lo_f1, hi_f1[::-1], [lo_f1[0]]])
            loop_f2 = np.concatenate([lo_f2, hi_f2[::-1], [lo_f2[0]]])
            loops_f[sname].append(np.column_stack([loop_f1, loop_f2]))
            lr1, lr2 = sys.composition(sname, [loop_f1, loop_f2])
            loops_r[sname].append(np.column_stack([lr1, lr2]))

    return IsothermalSlice(
        T=float(T),
        P_Pa=float(P_Pa),
        fluid_curve=fc,
        thetas=thetas,
        s_F=s_F,
        s_W=s_W,
        s_W_by_structure=s_W_map,
        pts_f={
            k: (np.vstack(v) if v else np.empty((0, 2), dtype=np.float64))
            for k, v in pts_f_lists.items()
        },
        pts_r={
            k: (np.vstack(v) if v else np.empty((0, 2), dtype=np.float64))
            for k, v in pts_r_lists.items()
        },
        loops_r=loops_r,
        tielines_f=tielines_f,
        tielines_r=tielines_r,
        water_phase=sys.active_water_phase,
        water_rich_transitions=tuple(water_rich_transitions),
        fluid_rich_transitions=tuple(fluid_rich_transitions),
        loops_f=loops_f,
        coexistence_bands=tuple(coexistence_bands),
    )


def trace_structural_transitions(
    P_Pa: float,
    T_grid: ArrayLike,
    guests: Sequence[GuestParams],
    structures: Sequence[StructureParams] = (SI_PP72, SII_PP72),
    *,
    use_eos: bool = True,
    kij: ArrayLike | None = None,
    n_theta: int = 180,
    n_s: int = 6,
    n_grid: int = 500,
    water_activity: float = 1.0,
    water_phase: WaterPhase = "auto",
    angle_tol: float = 0.25,
) -> dict[Literal["water_rich", "fluid_rich"], list[list[StructuralTransitionPoint]]]:
    """Trace three-phase structural transition boundaries across temperature at fixed ``P``.

    For each temperature in ascending ``T_grid``, extracts the exact water-rich
    (``W + H_A + H_B``) and fluid-rich (``H_A + H_B + F``) structural transition vertices
    and groups them into continuous branches ordered by increasing polar angle
    ``atan2(f2, f1)`` (i.e. increasing guest-2 chemical potential).

    Returns:
        Dictionary ``{"water_rich": [branch_0, ...], "fluid_rich": [branch_0, ...]}``
        where each branch is a list of ``StructuralTransitionPoint`` sorted by ``T``.
    """
    if len(guests) != 2 or len(structures) != 2:
        raise ValueError("trace_structural_transitions requires exactly 2 guests and 2 structures.")

    sA, sB = structures[0].name, structures[1].name
    T_sorted = np.sort(np.asarray(T_grid, dtype=np.float64))

    branches: dict[Literal["water_rich", "fluid_rich"], list[list[StructuralTransitionPoint]]] = {
        "water_rich": [],
        "fluid_rich": [],
    }
    branch_angles: dict[Literal["water_rich", "fluid_rich"], list[float]] = {
        "water_rich": [],
        "fluid_rich": [],
    }

    for T_val in T_sorted:
        T_f = float(T_val)
        sl = extract_binary_isothermal_domains(
            T_f,
            P_Pa,
            guests,
            structures,
            use_eos=use_eos,
            kij=kij,
            n_theta=n_theta,
            n_s=n_s,
            n_grid=n_grid,
            water_activity=water_activity,
            water_phase=water_phase,
        )
        sys = HydrateSystem(
            T_f,
            P_Pa,
            guests,
            structures,
            n_grid=n_grid,
            water_activity=water_activity,
            water_phase=water_phase,
        )
        for kind, raw_pts in (
            ("water_rich", sl.water_rich_transitions),
            ("fluid_rich", sl.fluid_rich_transitions),
        ):
            k_lit: Literal["water_rich", "fluid_rich"] = kind
            pts_sorted = sorted(raw_pts, key=lambda pt: float(np.arctan2(pt[1], pt[0])))
            used_branches: set[int] = set()
            for f1, f2 in pts_sorted:
                th = float(np.arctan2(f2, f1))
                rA = sys.composition(sA, [f1, f2])
                rB = sys.composition(sB, [f1, f2])
                tp = StructuralTransitionPoint(
                    T=T_f,
                    kind=k_lit,
                    water_phase=sl.water_phase,
                    f1_Pa=float(f1),
                    f2_Pa=float(f2),
                    r_first=(float(rA[0]), float(rA[1])),
                    r_second=(float(rB[0]), float(rB[1])),
                )
                # Match to nearest unassigned existing branch by polar angle
                best_idx: int | None = None
                best_dist = angle_tol
                for b_idx, b_th in enumerate(branch_angles[k_lit]):
                    if b_idx in used_branches:
                        continue
                    dist = abs(th - b_th)
                    if dist < best_dist:
                        best_dist = dist
                        best_idx = b_idx
                if best_idx is None:
                    branches[k_lit].append([tp])
                    branch_angles[k_lit].append(th)
                    used_branches.add(len(branches[k_lit]) - 1)
                else:
                    branches[k_lit][best_idx].append(tp)
                    branch_angles[k_lit][best_idx] = th
                    used_branches.add(best_idx)

    # Ensure branches are ordered by initial polar angle (low guest-2 -> high guest-2)
    for k_lit in ("water_rich", "fluid_rich"):
        order = sorted(
            range(len(branches[k_lit])),
            key=lambda i: float(np.arctan2(branches[k_lit][i][0].f2_Pa, branches[k_lit][i][0].f1_Pa)),
        )
        branches[k_lit] = [branches[k_lit][i] for i in order]

    return branches


__all__ = [
    "BoundaryState",
    "CoexistenceResult",
    "RidgePoint",
    "QuadruplePoint",
    "CoexistenceBand",
    "StructuralTransitionPoint",
    "IsothermalSlice",
    "HydrateSystem",
    "tieline_curve_z2r",
    "solve_water_rich_boundary",
    "solve_gas_rich_boundary",
    "compute_single_coexistence",
    "solve_dissociation_temperature",
    "solve_dissociation_pressure",
    "compute_binary_three_phase_ridge",
    "extract_binary_isothermal_domains",
    "trace_structural_transitions",
]
