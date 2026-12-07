# vdwp

A typed Python library for **van der Waals–Platteeuw (vdWP)** statistical thermodynamics of clathrate hydrates.

> **Looking for the figure scripts from Matsumoto & Tanaka (*Energy Fuels* 36, 10667–10674, 2022; MT2022)?**
> The MT2022 paper states that its figures were generated in this repository. To keep `vdwp` focused as a reusable library, the MT2022 figure scripts (`Figure1.py`–`Figure4.py`) have been separated into a dedicated repository:
> **https://github.com/vitroid/MT2022**
>
> Clone it with `git clone --recursive https://github.com/vitroid/MT2022.git` to reproduce Figures 1–4 using the pinned MT2022-compatible `vdwp` commit (`mt2022-compat`, `8857991`) via git submodule. The original 2022-05-08 snapshot of `vdwp` is also archived in this repository at tag `archive-mt2022-2022` (`fa3f135`).

## Features

- **Kihara / Lennard-Jones–Devonshire (LJD) cell potentials** (`vdwp.ljd`): 1-shell and multi-shell spherical cell potentials, overflow-safe cage free-energy integration, and Langmuir adsorption constants.
- **Equations of state** (`vdwp.eos`): ideal gas and multicomponent Peng–Robinson EOS with lower-convex-hull vapor–liquid equilibrium (VLE) loop removal and `FluidCurve.vle_pinch` pinch-point detection for binary fluid mixtures.
- **Empty-hydrate reference thermodynamics** (`vdwp.reference`): analytic Parrish–Prausnitz / Holder integrals for liquid water ($\Delta\mu_w^{\beta - L}$) and ice ($\Delta\mu_w^{\beta - \mathrm{ice}}$), automatic stable water-phase switching (`water_phase="auto"`), and ice melting temperature $T_{\mathrm{ice}}(P)$.
- **Phase equilibrium & coexistence solvers** (`vdwp.equilibrium`):
  - Generic `HydrateSystem` supporting arbitrary guest mixtures and crystal structures (sI, sII, sH, 1-shell or multi-shell).
  - Single-component water-rich ($W + H$) and gas-rich ($H + V$) coexistence composition bounds, dissociation temperature $T_{\mathrm{diss}}(P)$, and dissociation pressure $P_{\mathrm{diss}}(T)$.
  - Binary-mixture 3-phase dissociation ridges, 4-phase structural transition points ($L_w + \mathrm{sI} + \mathrm{sII} + F$), exact isothermal stability domains with connected two-phase `CoexistenceBand` polygons (`polygon_r`, `polygon_z2r`, `tieline_curve_z2r`), and temperature-traced three-phase structural transition boundaries (`trace_structural_transitions`).
- **Atomistic 6D cage free-energy integration & multiple occupancy** (`vdwp.cage`):
  - Guest-independent 3D potential field decomposition ($\Phi_{12}, \Phi_6, \Phi_{\mathrm{elec}}$) with smooth effective-distance tricubic B-spline interpolation ($s_{12}, s_6$) and exact 3D periodic Ewald electrostatics.
  - Temperature-independent 1D configurational density of states $g_1(w)$ via two-stage adaptive stratified randomized 6D Sobol QMC ($SO(3)$ / $S^2$ uniform orientations) and multi-cage proton-disorder averaging (with optional `genice2` backend).
  - Monatomic multiple-occupancy solvers reusing the same 3D field: deterministic spectrally convergent 3D FFT convolution ($n=2$, homonuclear & heteronuclear, plus exact 2-body spatial densities), 1-body-field importance-sampling histograms (`IS-Histo`, temperature-independent $g_n(W)$), and field-guided sequential importance sampling + vectorized MCMC (`SIS`, $n = 1 \dots n_{\max}$).
- **PEP 561 typed** (`vdwp/py.typed`) with lean core dependencies (`numpy`, `scipy`).

## Installation

From PyPI:

```bash
pip install vdwp
```

With optional extras:

```bash
pip install "vdwp[cage]"  # GenIce2 backend for proton-disordered hydrate lattices
pip install "vdwp[plot]"  # matplotlib
```

Or from a local clone:

```bash
pip install -e ../vdwp
```

## Quick Start

### Single-component dissociation & coexistence bounds

```python
import vdwp
from vdwp.physconst import ATM_TO_PA

P = 50.0 * ATM_TO_PA  # 50 atm
T_diss = vdwp.solve_dissociation_temperature(P, vdwp.METHANE_PP72, vdwp.SI_PP72)
coex = vdwp.compute_single_coexistence(275.0, P, vdwp.METHANE_PP72, vdwp.SI_PP72)

print(f"T_diss = {T_diss:.2f} K")
print(f"r_min (Lw+H) = {coex.water_rich.ratio:.5f}, r_max (H+V) = {coex.gas_rich.ratio:.5f}")
```

### Binary gas mixture with sI / sII competition

```python
import vdwp
from vdwp.physconst import ATM_TO_PA

ethane = vdwp.GuestParams(
    name="C2H6", a=0.5651, sigma=3.3400, eps_k=179.62,
    Tc=305.32, Pc=4.872e6, omega=0.0995,
)
guests = (vdwp.METHANE_PP72, ethane)
structures = (vdwp.SI_PP72, vdwp.SII_PP72)

P = 50.0 * ATM_TO_PA
ridges, quads = vdwp.compute_binary_three_phase_ridge(P, guests, structures)
for q in quads:
    print(q.label, f"y2={q.y2_gas:.4f}, T={q.T:.2f} K")

sl = vdwp.extract_binary_isothermal_domains(278.0, P, guests, structures)
```

## Package Layout

- `vdwp/models.py`: `GuestParams`, `StructureParams`, 1-shell PP72 presets (`METHANE_PP72`, `ETHANE_PP72`, `PROPANE_PP72`, `CO2_PP72`, `SI_PP72`, `SII_PP72`, `SH_MS94`), and 3-shell Sloan–Koh (2008) / `genice2` presets (`METHANE_SK08`, `ETHANE_SK08`, `PROPANE_SK08`, `SHELLS_SI_3SHELL`, `SHELLS_SII_3SHELL`, `SI_3SHELL_SK08`, `SII_3SHELL_SK08`).
- `vdwp/ljd.py`: Kihara/LJD cell potential and cage integration (`ljd/ljd.py` is retained as a compatibility shim).
- `vdwp/eos.py`: Peng–Robinson EOS and binary fluid VLE envelope.
- `vdwp/reference.py`: Empty-hydrate reference chemical potential differences.
- `vdwp/equilibrium.py`: `HydrateSystem` and single-/two-component coexistence solvers.
- `vdwp/cage/`: atomistic 3D potential fields (`field.py`), rigid molecules (`molecules.py`), GenIce2 TIP4P/Ice lattice extraction (`lattice.py`), 6D stratified Sobol QMC integrator (`integrator.py`), and monatomic multiple-occupancy solvers (`multi_occupancy.py`).
- `vdwp/vdWP.py`, `vdwp/chempot.py`, `vdwp/antoine.py`, `vdwp/crystals.py`, `vdwp/normalmode.py`, `vdwp/physconst.py`: core/legacy vdWP utilities (fully typed and backward compatible).

## Testing

```bash
python -m unittest discover -s tests -v
# or
pytest
```

## Related Paper Repositories

- **MT2022**: Matsumoto, M. & Tanaka, H. *Structure Selectivity of Mixed Gas Hydrates and Group 14 Clathrates*. Energy Fuels 36, 10667–10674 (2022). https://github.com/vitroid/MT2022
- **M2026**: Matsumoto, M. *Grand-Potential Formulation of Phase Diagrams and sI/sII Coexistence in Mixed-Gas Clathrate Hydrates*. ChemRxiv (2026). https://chemrxiv.org/doc/2c978728-ede3-4117-8b7b-ac4b50a60ba8 | https://github.com/vitroid/M2026
