#!/usr/bin/env python3
"""
Single-component gas hydrate coexistence composition bounds (liquid water region).

Implements the theory documented in coexistence1.md using:
  - van der Waals--Platteeuw (vdWP) theory (vdwp.vdWP)
  - Lennard-Jones--Devonshire (Kihara) cell potential integration (ljd.ljd.fvalue2)
  - Peng--Robinson EOS for real-gas fugacity
  - Parrish & Prausnitz (1972) reference empty-hydrate thermodynamics

Between the ice point and the three-phase dissociation temperature T_diss(P),
a clathrate hydrate has a finite composition range r_min(T, P) <= N_g / N_w <= r_max(T, P):
  - Water-rich boundary (L_w + H, no free gas):  mu_w^H(T, P, mu_g_min) = mu_w^L(T, P)
  - Gas-rich boundary   (H + V, no liquid water): mu_g_max = mu_g^V(T, P)
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from typing import Dict, Mapping, Optional, Tuple

import numpy as np
from scipy.optimize import brentq

from ljd.ljd import fvalue2
import vdwp.chempot as chempot
import vdwp.physconst as pc
import vdwp.vdWP as vdWP


ATM_TO_PA = 101325.0


@dataclass(frozen=True)
class GuestParams:
    """Kihara potential and critical properties for a single guest gas."""

    name: str
    a: float        # Kihara hard-core radius [AA]
    sigma: float    # Kihara sigma [AA]
    eps_k: float    # Kihara epsilon / k_B [K]
    Tc: float       # Critical temperature [K]
    Pc: float       # Critical pressure [Pa]
    omega: float    # Acentric factor [-]


@dataclass(frozen=True)
class StructureParams:
    """Empty-hydrate reference and 1-shell LJD cage geometry parameters."""

    name: str
    vdwp_key: str                      # Key in vdwp.crystals.cage_components (e.g. "CS1")
    nw: float                          # Water molecules per unit cell
    cage_counts: Mapping[int, float]   # {cage_type: count per unit cell}
    radii: Mapping[int, float]         # {cage_type: cavity radius R [AA]}
    nmemb: Mapping[int, int]           # {cage_type: coordination number z}
    dmu0: float                        # Delta mu_w^(beta - ice) at T0=273.15 K, P0=0 [kJ/mol]
    dh0_ice: float                     # Delta h_w^(beta - ice) at T0 [kJ/mol]
    dh_fus: float                      # Enthalpy of fusion of ice (L - ice) at T0 [kJ/mol]
    dV_beta_L: float                   # Delta V_w^(beta - L) [cm^3/mol]
    a_cp: float                        # Delta C_p^(beta - L) constant term [kJ/(mol K)]
    b_cp: float                        # Delta C_p^(beta - L) linear coeff [kJ/(mol K^2)]


@dataclass(frozen=True)
class BoundaryState:
    """Thermodynamic state of the hydrate at a phase boundary."""

    mu_g: float                        # Guest chemical potential [kJ/mol]
    fugacity_Pa: float                 # Effective guest fugacity [Pa]
    occupancies: Dict[int, float]      # {cage_type: occupancy theta_i}
    ratio: float                       # Guest/water molar ratio r = N_g / N_w
    mole_fraction: float               # Guest mole fraction x_g = r / (1 + r)
    hydration_number: float            # Hydration number n_H = 1 / r
    delta_mu_H: float                  # Hydrate stabilization Delta mu_w^H [kJ/mol]


@dataclass(frozen=True)
class CoexistenceResult:
    """Both coexistence boundaries of a single-component hydrate at (T, P)."""

    T: float
    P_Pa: float
    stable: bool
    delta_mu_beta_L: float             # Delta mu_w^(beta - L) [kJ/mol]
    phi: float                         # Gas fugacity coefficient [-]
    Z: float                           # Gas compressibility factor [-]
    water_rich: BoundaryState          # Lower bound r_min (L_w + H coexistence)
    gas_rich: BoundaryState            # Upper bound r_max (H + V coexistence)

    @property
    def width(self) -> float:
        """Composition width Delta r = r_max - r_min (0 if unstable)."""
        return max(0.0, self.gas_rich.ratio - self.water_rich.ratio)


# Default parameters: Parrish & Prausnitz (1972) 1-shell Kihara for CH4 + sI
METHANE_PP72 = GuestParams(
    name="CH4",
    a=0.3834,
    sigma=3.1650,
    eps_k=154.54,
    Tc=190.564,
    Pc=4.5992e6,
    omega=0.0115,
)

SI_PP72 = StructureParams(
    name="sI",
    vdwp_key="CS1",
    nw=46.0,
    cage_counts={12: 2.0, 14: 6.0},
    radii={12: 3.95, 14: 4.30},
    nmemb={12: 20, 14: 24},
    dmu0=1.264,         # kJ/mol
    dh0_ice=1.150,      # kJ/mol
    dh_fus=6.008,       # kJ/mol
    dV_beta_L=4.6,      # cm^3/mol
    a_cp=-38.12e-3,     # kJ/(mol K)
    b_cp=0.141e-3,      # kJ/(mol K^2)
)


def pr_eos_fugacity(T: float, P_Pa: float, guest: GuestParams) -> Tuple[float, float, float]:
    """
    Compute pure-gas fugacity f [Pa], fugacity coefficient phi, and
    compressibility factor Z via the Peng--Robinson equation of state.
    """
    R_J = pc.NkB * 1000.0  # J/(mol K)
    kappa = 0.37464 + 1.54226 * guest.omega - 0.26992 * guest.omega**2
    alpha = (1.0 + kappa * (1.0 - np.sqrt(T / guest.Tc))) ** 2
    a_pr = 0.45724 * (R_J * guest.Tc) ** 2 / guest.Pc * alpha
    b_pr = 0.07780 * R_J * guest.Tc / guest.Pc

    A = a_pr * P_Pa / (R_J * T) ** 2
    B = b_pr * P_Pa / (R_J * T)

    coeffs = [
        1.0,
        -(1.0 - B),
        A - 3.0 * B**2 - 2.0 * B,
        -(A * B - B**2 - B**3),
    ]
    roots = np.roots(coeffs)
    real_roots = [float(r.real) for r in roots if abs(r.imag) < 1e-9 and r.real > B]
    if not real_roots:
        raise RuntimeError(f"PR-EOS found no valid vapor root at T={T} K, P={P_Pa} Pa")
    Z = max(real_roots)

    sqrt2 = np.sqrt(2.0)
    ln_phi = (
        (Z - 1.0)
        - np.log(Z - B)
        - (A / (2.0 * sqrt2 * B)) * np.log((Z + (1.0 + sqrt2) * B) / (Z + (1.0 - sqrt2) * B))
    )
    phi = float(np.exp(ln_phi))
    return phi * P_Pa, phi, Z


def gas_fugacity(
    T: float, P_Pa: float, guest: GuestParams, use_eos: bool = True
) -> Tuple[float, float, float]:
    """Return (fugacity_Pa, phi, Z) using PR-EOS or ideal gas."""
    if not use_eos:
        return P_Pa, 1.0, 1.0
    return pr_eos_fugacity(T, P_Pa, guest)


def delta_mu_beta_L(T: float, P_Pa: float, structure: StructureParams = SI_PP72) -> float:
    """
    Calculate Delta mu_w^(beta - L)(T, P) = mu_w^beta - mu_w^L [kJ/mol]
    via the exact analytic integral of Eq. (18)-(19) in coexistence1.md.
    """
    R = pc.NkB  # kJ/(mol K)
    T0 = 273.15
    dh0 = structure.dh0_ice - structure.dh_fus  # Delta h_w^(beta - L) at T0 [kJ/mol]

    # Delta h(T') = c0 + c1*T' + c2*T'^2
    c0 = dh0 - structure.a_cp * T0 + 0.5 * structure.b_cp * T0**2
    c1 = structure.a_cp - structure.b_cp * T0
    c2 = 0.5 * structure.b_cp

    # int_{T0}^{T} (Delta h(T') / (R * T'^2)) dT'
    integ = (c0 * (1.0 / T0 - 1.0 / T) + c1 * np.log(T / T0) + c2 * (T - T0)) / R

    # Pressure correction: Delta V [cm^3/mol] * P [Pa] -> * 1e-6 [J/mol] -> * 1e-9 [kJ/mol]
    term_P = (structure.dV_beta_L * 1e-9 * P_Pa) / (R * T)

    dmu_over_RT = structure.dmu0 / (R * T0) - integ + term_P
    return float(dmu_over_RT * R * T)


def cage_free_energies(
    T: float,
    guest: GuestParams = METHANE_PP72,
    structure: StructureParams = SI_PP72,
    n_grid: int = 500,
) -> Dict[int, float]:
    """Compute configurational cage free energies f_i(T) [kJ/mol] via Kihara-LJD."""
    beta = 1.0 / (pc.NkB * T)
    eps_kJ = guest.eps_k * pc.NkB
    return {
        cage: fvalue2(
            structure.radii[cage],
            structure.nmemb[cage],
            guest.sigma,
            eps_kJ,
            beta,
            a=guest.a,
            n=n_grid,
        )
        for cage in structure.cage_counts
    }


def _build_boundary_state(
    T: float,
    mu_g: float,
    f_c: Mapping[int, float],
    structure: StructureParams,
) -> BoundaryState:
    """Evaluate occupancies, compositions, and Delta mu_w^H at a given mu_g."""
    occ = vdWP.calculate_cage_occupancy(mu_g, dict(f_c), T)
    dmu_H = float(
        vdWP.calculate_chemical_potential_by_occupation(
            T, dict(f_c), mu_g, [structure.vdwp_key]
        )[structure.vdwp_key]
    )
    ratio = sum(
        (count / structure.nw) * occ[cage] for cage, count in structure.cage_counts.items()
    )
    mole_frac = ratio / (1.0 + ratio)
    hyd_num = 1.0 / ratio if ratio > 0.0 else float("inf")
    # Invert mu_g = -R*T*ln(k_B*T / f_eff) -> f_eff = k_B*T * exp(mu_g / (R*T))
    f_eff = float(pc.kB * T * np.exp(mu_g / (pc.NkB * T)))
    return BoundaryState(
        mu_g=float(mu_g),
        fugacity_Pa=f_eff,
        occupancies={k: float(v) for k, v in occ.items()},
        ratio=float(ratio),
        mole_fraction=float(mole_frac),
        hydration_number=float(hyd_num),
        delta_mu_H=dmu_H,
    )


def solve_water_rich_boundary(
    T: float,
    P_Pa: float,
    guest: GuestParams = METHANE_PP72,
    structure: StructureParams = SI_PP72,
    f_c: Optional[Mapping[int, float]] = None,
) -> BoundaryState:
    """
    Solve the L_w + H equilibrium condition (Eq. 9 in coexistence1.md):
        Delta mu_w^(beta - L)(T, P) + Delta mu_w^H(T, mu_g_min) = 0
    for the unique guest chemical potential mu_g_min and lower composition bound r_min.
    """
    if f_c is None:
        f_c = cage_free_energies(T, guest, structure)
    dmu_bL = delta_mu_beta_L(T, P_Pa, structure)

    def residual(mu_g: float) -> float:
        dmu_H = float(
            vdWP.calculate_chemical_potential_by_occupation(
                T, dict(f_c), mu_g, [structure.vdwp_key]
            )[structure.vdwp_key]
        )
        return dmu_bL + dmu_H

    f_ref = min(f_c.values())
    RT = pc.NkB * T

    mu_lo = f_ref - 20.0 * RT
    while residual(mu_lo) <= 0.0:
        mu_lo -= 20.0 * RT

    mu_hi = f_ref + 20.0 * RT
    while residual(mu_hi) >= 0.0:
        mu_hi += 20.0 * RT

    mu_g_min = float(brentq(residual, mu_lo, mu_hi, xtol=1e-12, rtol=1e-12))
    return _build_boundary_state(T, mu_g_min, f_c, structure)


def solve_gas_rich_boundary(
    T: float,
    P_Pa: float,
    guest: GuestParams = METHANE_PP72,
    structure: StructureParams = SI_PP72,
    use_eos: bool = True,
    f_c: Optional[Mapping[int, float]] = None,
) -> Tuple[BoundaryState, float, float]:
    """
    Evaluate the H + V equilibrium condition (Eq. 11-12 in coexistence1.md):
        mu_g_max = mu_g^V(T, P)
    and return (BoundaryState, phi, Z).
    """
    if f_c is None:
        f_c = cage_free_energies(T, guest, structure)
    f_g, phi, Z = gas_fugacity(T, P_Pa, guest, use_eos=use_eos)
    mu_g_V = float(chempot.ideal_gas_chemical_potential(T, f_g))
    state = _build_boundary_state(T, mu_g_V, f_c, structure)
    return state, phi, Z


def compute_coexistence_bounds(
    T: float,
    P_Pa: float,
    guest: GuestParams = METHANE_PP72,
    structure: StructureParams = SI_PP72,
    use_eos: bool = True,
) -> CoexistenceResult:
    """Compute both water-rich (r_min) and gas-rich (r_max) hydrate boundaries at (T, P)."""
    f_c = cage_free_energies(T, guest, structure)
    dmu_bL = delta_mu_beta_L(T, P_Pa, structure)
    water_rich = solve_water_rich_boundary(T, P_Pa, guest, structure, f_c=f_c)
    gas_rich, phi, Z = solve_gas_rich_boundary(
        T, P_Pa, guest, structure, use_eos=use_eos, f_c=f_c
    )
    stable = water_rich.mu_g <= gas_rich.mu_g + 1e-12
    return CoexistenceResult(
        T=T,
        P_Pa=P_Pa,
        stable=stable,
        delta_mu_beta_L=dmu_bL,
        phi=phi,
        Z=Z,
        water_rich=water_rich,
        gas_rich=gas_rich,
    )


def solve_dissociation_temperature(
    P_Pa: float,
    guest: GuestParams = METHANE_PP72,
    structure: StructureParams = SI_PP72,
    use_eos: bool = True,
    T_min: float = 250.0,
    T_max: float = 330.0,
) -> float:
    """
    Solve for the three-phase (L_w - H - V) dissociation temperature T_diss(P) [K]
    where Delta mu_w^(beta - L)(T, P) + Delta mu_w^H(T, mu_g^V(T, P)) = 0
    (equivalently mu_g_min = mu_g^V and r_min = r_max).
    """

    def residual(T: float) -> float:
        f_c = cage_free_energies(T, guest, structure)
        f_g, _, _ = gas_fugacity(T, P_Pa, guest, use_eos=use_eos)
        mu_g_V = float(chempot.ideal_gas_chemical_potential(T, f_g))
        dmu_H = float(
            vdWP.calculate_chemical_potential_by_occupation(
                T, f_c, mu_g_V, [structure.vdwp_key]
            )[structure.vdwp_key]
        )
        return delta_mu_beta_L(T, P_Pa, structure) + dmu_H

    return float(brentq(residual, T_min, T_max, xtol=1e-9, rtol=1e-9))


def plot_coexistence_diagram(
    P_Pa: float,
    T_diss: float,
    guest: GuestParams,
    structure: StructureParams,
    use_eos: bool,
    output_path: str,
) -> None:
    """Plot the T-r coexistence phase diagram and cage occupancy bounds."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    T_ice = 273.15
    Ts = np.linspace(T_ice, T_diss, 80)
    r_mins, r_maxs = [], []
    th_mins: Dict[int, list] = {c: [] for c in structure.cage_counts}
    th_maxs: Dict[int, list] = {c: [] for c in structure.cage_counts}
    for T in Ts:
        res = compute_coexistence_bounds(float(T), P_Pa, guest, structure, use_eos=use_eos)
        r_mins.append(res.water_rich.ratio)
        r_maxs.append(res.gas_rich.ratio)
        for c in structure.cage_counts:
            th_mins[c].append(res.water_rich.occupancies[c])
            th_maxs[c].append(res.gas_rich.occupancies[c])

    r_mins_arr = np.array(r_mins)
    r_maxs_arr = np.array(r_maxs)
    r_stoich = sum(structure.cage_counts.values()) / structure.nw

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), sharey=True)

    # --- Left panel: T vs r = N_g / N_w ---
    ax1.plot(r_mins_arr, Ts, "b-", lw=2.2, label=r"Water-rich ($L_w + H$, $r_{\min}$)")
    ax1.plot(r_maxs_arr, Ts, "r-", lw=2.2, label=r"Gas-rich ($H + V$, $r_{\max}$)")
    ax1.fill_betweenx(
        Ts, r_mins_arr, r_maxs_arr, color="tab:green", alpha=0.22, label="Single-phase ($H$)"
    )
    ax1.axhline(T_diss, color="k", ls="--", lw=1.1, label=rf"$T_{{\mathrm{{diss}}}} = {T_diss:.2f}\,\mathrm{{K}}$")
    ax1.axhline(T_ice, color="tab:cyan", ls="-.", lw=1.0, alpha=0.7, label=r"$T_0 = 273.15\,\mathrm{K}$")
    ax1.axvline(
        r_stoich, color="gray", ls=":", lw=1.2, label=rf"Stoichiometric ({r_stoich:.4f})"
    )

    # Region annotations
    r_left = r_mins_arr[0] - 0.00055
    r_mid = 0.5 * (r_mins_arr[0] + r_maxs_arr[0])
    r_right = 0.5 * (r_maxs_arr[0] + r_stoich)
    ax1.text(r_left, 276.6, r"$L_w + H$", fontsize=11, color="navy", ha="center", va="center")
    ax1.text(r_mid, 274.8, r"$H$", fontsize=12, fontweight="bold", color="darkgreen", ha="center", va="center")
    ax1.text(r_right, 277.6, r"$H + V$", fontsize=11, color="darkred", ha="center", va="center")
    ax1.text(0.5 * (r_left + r_stoich), T_diss + 0.45, r"$L_w + V$", fontsize=11, color="k", ha="center", va="center")

    ax1.set_xlim(r_mins_arr[0] - 0.0011, r_stoich + 0.0005)
    ax1.set_ylim(T_ice - 0.3, T_diss + 0.9)
    ax1.set_xlabel(r"Guest / water molar ratio $r = N_g / N_w$")
    ax1.set_ylabel("Temperature $T$ [K]")
    ax1.set_title("(a) Composition range of single-phase hydrate", pad=12)
    ax1.legend(loc="lower right", fontsize=8.5, framealpha=0.92)
    ax1.grid(True, alpha=0.3)

    # Top axis: hydration number n_H = 1 / r
    secax = ax1.secondary_xaxis("top", functions=(lambda r: 1.0 / np.where(r > 0, r, np.nan), lambda n: 1.0 / np.where(n > 0, n, np.nan)))
    secax.set_xlabel(r"Hydration number $n_H = N_w / N_g$")

    # --- Right panel: T vs cage occupancies ---
    colors = {12: "tab:blue", 14: "tab:orange", 16: "tab:purple"}
    for cage in sorted(structure.cage_counts.keys()):
        col = colors.get(cage, "tab:gray")
        ax2.plot(th_mins[cage], Ts, color=col, ls="--", lw=2.0, label=rf"{cage}-cage ($L_w + H$, $\theta_{{{cage}}}^{{\min}}$)")
        ax2.plot(th_maxs[cage], Ts, color=col, ls="-", lw=2.0, label=rf"{cage}-cage ($H + V$, $\theta_{{{cage}}}^{{\max}}$)")
        ax2.fill_betweenx(Ts, th_mins[cage], th_maxs[cage], color=col, alpha=0.16)

    ax2.axhline(T_diss, color="k", ls="--", lw=1.1)
    ax2.axhline(T_ice, color="tab:cyan", ls="-.", lw=1.0, alpha=0.7)
    ax2.set_xlabel(r"Cage occupancy $\theta_i$")
    ax2.set_title("(b) Cage occupancy bounds", pad=12)
    ax2.legend(loc="center", bbox_to_anchor=(0.60, 0.50), fontsize=8.5, framealpha=0.92)
    ax2.grid(True, alpha=0.3)

    eos_label = "PR-EOS" if use_eos else "Ideal gas"
    fig.suptitle(
        f"{guest.name} hydrate ({structure.name}) coexistence at "
        f"$P = {P_Pa / ATM_TO_PA:.1f}$ atm ({P_Pa / 1e6:.3f} MPa, Kihara-LJD + {eos_label})",
        fontsize=12.5,
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=160)
    plt.close(fig)
    print(f"Saved plot to {output_path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute single-component gas hydrate coexistence composition bounds."
    )
    parser.add_argument(
        "-p", "--pressure-atm", type=float, default=50.0, help="Pressure in atm (default: 50.0)"
    )
    parser.add_argument(
        "--ideal-gas", action="store_true", help="Use ideal gas instead of Peng--Robinson EOS"
    )
    parser.add_argument(
        "--plot", type=str, default=None, help="Optional output path for T-r phase diagram PNG"
    )
    args = parser.parse_args()

    P_Pa = args.pressure_atm * ATM_TO_PA
    use_eos = not args.ideal_gas
    guest = METHANE_PP72
    structure = SI_PP72

    T_diss = solve_dissociation_temperature(P_Pa, guest, structure, use_eos=use_eos)
    r_stoich = sum(structure.cage_counts.values()) / structure.nw

    print(
        f"Guest: {guest.name} | Structure: {structure.name} | "
        f"P = {args.pressure_atm:.2f} atm ({P_Pa / 1e6:.4f} MPa) | "
        f"EOS: {'PR-EOS' if use_eos else 'Ideal gas'}"
    )
    print(
        f"Dissociation temperature T_diss = {T_diss:.3f} K ({T_diss - 273.15:.3f} C) | "
        f"Stoichiometric limit r_stoich = {r_stoich:.6f} (n_H = {1.0 / r_stoich:.3f})"
    )
    print()

    # Build temperature table from 273.15 K up to T_diss
    T_points = [273.15]
    T_cur = 274.0
    while T_cur < T_diss - 0.15:
        T_points.append(T_cur)
        T_cur += 1.0
    T_points.append(T_diss)

    header = (
        f"{'T [K]':>7s} {'T [C]':>6s} | "
        f"{'f_min[MPa]':>10s} {'f_V[MPa]':>8s} | "
        f"{'th12_min':>8s} {'th14_min':>8s} {'r_min':>8s} {'nH_max':>6s} | "
        f"{'th12_max':>8s} {'th14_max':>8s} {'r_max':>8s} {'nH_min':>6s} | "
        f"{'r_max-r_min':>11s}"
    )
    print(header)
    print("-" * len(header))

    for T in T_points:
        res = compute_coexistence_bounds(T, P_Pa, guest, structure, use_eos=use_eos)
        w = res.water_rich
        g = res.gas_rich
        print(
            f"{T:7.2f} {T - 273.15:6.2f} | "
            f"{w.fugacity_Pa / 1e6:10.4f} {g.fugacity_Pa / 1e6:8.4f} | "
            f"{w.occupancies[12]:8.4f} {w.occupancies[14]:8.4f} {w.ratio:8.5f} {w.hydration_number:6.3f} | "
            f"{g.occupancies[12]:8.4f} {g.occupancies[14]:8.4f} {g.ratio:8.5f} {g.hydration_number:6.3f} | "
            f"{res.width:11.6f}"
        )

    if args.plot:
        plot_coexistence_diagram(P_Pa, T_diss, guest, structure, use_eos, args.plot)


if __name__ == "__main__":
    main()
