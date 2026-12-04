"""Crystal structure metadata for clathrate hydrates (legacy MT2022/TIP4P-Ice data)."""

from __future__ import annotations

# Standard hydrate crystal structure names and aliases
names: list[str] = ["CS1", "CS2", "TS1", "HS1"]
aliases: dict[str, str] = {"CS1": "sI", "CS2": "sII", "TS1": "sIII", "HS1": "sIV"}

# (N_water_per_unit_cell, {cage_faces: cage_count_per_unit_cell})
cage_components: dict[str, tuple[float, dict[int, float]]] = {
    "CS2": (136.0, {16: 8.0, 12: 16.0}),
    "CS1": (46.0, {12: 2.0, 14: 6.0}),
    "TS1": (172.0, {12: 10.0, 14: 16.0, 15: 4.0}),
    "HS1": (80.0, {12: 6.0, 14: 4.0, 15: 4.0}),
}

ratios: dict[str, tuple[float, float, float]] = {
    "CS1": (1.0, 0.0, 0.0),
    "CS2": (0.0, 1.0, 0.0),
    "HS1": (0.0, 0.0, 1.0),
    "TS1": (23.0 / 43.0, 0.0, 20.0 / 43.0),
}

# 5.0 MPa, 273 K, TIP4P/ICE empty-hydrate chemical potential (w/o Pauling entropy)
# raw columns: FE [kJ/mol], Nw, molar volume [cm^3/mol]
tip4pice_data: dict[str, str] = {
    "CS1": "   -59.841454832900  1242  22.723050432819",
    "CS2": "   -59.922551474335  1088  23.039907104034",
    "TS1": "   -59.775409212738  1376  22.788576341391",
    "HS1": "   -59.608521883866  1440  22.826573500133",
}

mu_e: dict[str, float] = {
    structure: float(raw.split()[0]) for structure, raw in tip4pice_data.items()
}

# Average cage radii [AA] and coordination numbers for 1-shell LJD (MT2022 convention)
radii: dict[int, float] = {
    12: 3.988,
    14: 4.331,
    15: 4.527,
    16: 4.587,
}
nmemb: dict[int, int] = {12: 20, 14: 24, 15: 26, 16: 28}

# Compatibility with legacy system8 normal-mode analysis files and energies [kJ/mol]
nma_file: dict[str, str] = {
    "CS2": "lattice/C15retry/cat.0.renma.dist",
    "sI": "lattice/A15retry/cat.0.renma.dist",
}
U_e: dict[str, float] = {
    "CS2": -54.7751,
    "sI": -54.3857,
    "Ih": -55.2238,
}
