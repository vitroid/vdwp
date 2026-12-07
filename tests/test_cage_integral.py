"""Unit tests for vdwp.cage (3D potential-field decomposition + 6D Sobol QMC integrator)."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import numpy as np

from vdwp.cage import (
    AR_LJ,
    CH4_MT2022,
    CH4_TRAPPE,
    H2_MICHELS,
    CageHistogram,
    CagePotentialField,
    build_cage_potential_field,
    build_rigid_molecule,
    cage_grand_potential_multi,
    combine_cage_histograms,
    double_occupancy_fft,
    extract_cage_environment,
    generate_tip4pice_lattice,
    integrate_cage,
    make_br2_lj,
    make_br2_sigma_hole,
    make_ch3br_opls,
    make_co2_epm2,
    multi_occupancy_histogram,
    multi_occupancy_sis,
    place_molecule_batch,
)


class TestRigidMolecule(unittest.TestCase):
    def test_neutrality_validation(self) -> None:
        with self.assertRaises(ValueError):
            build_rigid_molecule(
                "BadMol",
                [("A", (0.0, 0.0, 0.0), 16.0, 3.5, 1.0, +0.1)],
            )

    def test_shape_classification(self) -> None:
        self.assertEqual(CH4_MT2022.shape, "monatomic")
        self.assertEqual(make_br2_lj().shape, "linear")
        self.assertEqual(make_br2_sigma_hole().shape, "linear")
        self.assertEqual(make_co2_epm2().shape, "linear")
        self.assertEqual(make_ch3br_opls().shape, "nonlinear")


class TestCagePotentialFieldAndIntegrator(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.ts1 = generate_tip4pice_lattice("TS1", seed=1)
        cls.env15 = extract_cage_environment(cls.ts1, cls.ts1.cage_indices(15)[0])
        cls.field15 = build_cage_potential_field(cls.env15, spacing_aa=0.10, ewald_alpha=0.36)

    def test_ewald_alpha_invariance(self) -> None:
        """Ewald electrostatic potential must be invariant to splitting parameter alpha."""
        f_a1 = build_cage_potential_field(self.env15, spacing_aa=0.25, ewald_alpha=0.32)
        f_a2 = build_cage_potential_field(self.env15, spacing_aa=0.25, ewald_alpha=0.40)
        diff = f_a1.elec_grid - f_a2.elec_grid
        # Spatial difference (excluding any constant k=0 offset) must be < 1e-5 kJ/(mol*e)
        max_spatial = float(np.max(np.abs(diff - np.mean(diff))))
        self.assertLess(max_spatial, 1e-5)

    def test_tricubic_spline_accuracy_vs_exact(self) -> None:
        """Smooth-transformed tricubic spline must match exact direct + Ewald to < 5e-3 kJ/mol."""
        rng = np.random.default_rng(123)
        for mol in [CH4_MT2022, make_br2_lj(), make_br2_sigma_hole(), make_ch3br_opls()]:
            r_max = min(1.5, self.field15.half_width_aa - mol.max_site_radius_aa - 0.1)
            com = rng.uniform(-r_max / np.sqrt(3.0), r_max / np.sqrt(3.0), size=(200, 3))
            u_rot = (
                None
                if mol.shape == "monatomic"
                else rng.random((200, 2 if mol.shape == "linear" else 3))
            )
            sc = place_molecule_batch(com, u_rot, mol)
            e_interp = self.field15.evaluate_molecule_batch(sc, mol, order=3)
            e_exact = self.field15.evaluate_molecule_exact(sc, mol)
            low = e_exact < 20.0
            self.assertTrue(np.any(low))
            rms = float(np.sqrt(np.mean((e_interp[low] - e_exact[low]) ** 2)))
            self.assertLess(rms, 1e-3, f"RMS error too large for {mol.name}: {rms}")

    def test_integration_and_roundtrip_serialization(self) -> None:
        """Verify QMC integration precision, thermodynamics, and .npz save/load."""
        br2 = make_br2_sigma_hole()
        h = integrate_cage(self.field15, br2, target_stage2_samples=262_144, seed=7)
        f273, se273 = h.free_energy(273.15)
        u273, _ = h.mean_energy(273.15)
        cv273 = h.heat_capacity(273.15)

        self.assertTrue(np.isfinite(f273))
        self.assertLess(se273, 0.05)
        self.assertLess(u273, 0.0)
        self.assertGreater(cv273, 0.0)

        with tempfile.TemporaryDirectory() as tmpdir:
            fpath = Path(tmpdir) / "field15.npz"
            hpath = Path(tmpdir) / "br2_15.npz"
            self.field15.save_npz(fpath)
            h.save_npz(hpath)

            field_loaded = CagePotentialField.load_npz(fpath)
            h_loaded = CageHistogram.load_npz(hpath)

            f_loaded, se_loaded = h_loaded.free_energy(273.15)
            self.assertAlmostEqual(f273, f_loaded, places=12)
            self.assertAlmostEqual(se273, se_loaded, places=12)

            # Verify loaded field reproduces identical energies
            pts = np.array([[[0.1, -0.2, 0.3], [0.1, -0.2, -1.98]]])
            e1 = self.field15.evaluate_molecule_batch(pts, make_br2_lj())
            e2 = field_loaded.evaluate_molecule_batch(pts, make_br2_lj())
            np.testing.assert_allclose(e1, e2, rtol=0, atol=1e-12)

    def test_combine_proton_disordered_cages(self) -> None:
        """Averaging two distinct 15-hedra should produce a valid ensemble histogram."""
        env15_b = extract_cage_environment(self.ts1, self.ts1.cage_indices(15)[1])
        field15_b = build_cage_potential_field(env15_b, spacing_aa=0.15, ewald_alpha=0.36)
        ch3br = make_ch3br_opls()
        h_a = integrate_cage(self.field15, ch3br, target_stage2_samples=131_072, seed=1)
        h_b = integrate_cage(field15_b, ch3br, target_stage2_samples=131_072, seed=2)
        h_ens = combine_cage_histograms([h_a, h_b])
        f_ens, se_ens = h_ens.free_energy(273.15)
        f_a, _ = h_a.free_energy(273.15)
        f_b, _ = h_b.free_energy(273.15)
        self.assertGreaterEqual(f_ens, min(f_a, f_b) - 0.1)
        self.assertLessEqual(f_ens, max(f_a, f_b) + 0.1)
        self.assertTrue(np.isfinite(se_ens))


class TestMultiOccupancy(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.cs2 = generate_tip4pice_lattice("CS2", seed=1)
        cls.env16 = extract_cage_environment(cls.cs2, cls.cs2.cage_indices(16)[0])
        cls.field16 = build_cage_potential_field(cls.env16, spacing_aa=0.10, ewald_alpha=0.36)

    def test_pure_and_mixed_double_occupancy_fft_vs_is_vs_sis(self) -> None:
        """3-way cross-validation of n=2 (H2+H2, Ar+Ar, and heterogeneous CH4+H2)."""
        T = 250.0
        # Pure H2 + H2
        r_fft = double_occupancy_fft(self.field16, H2_MICHELS, T)
        h_is = multi_occupancy_histogram(
            self.field16, H2_MICHELS, n_guests=2, n_samples_per_rep=32768, n_replicates=4
        )
        f2_is, _ = h_is.free_energy(T)
        r_sis = multi_occupancy_sis(
            self.field16, H2_MICHELS, T, n_max=2, n_particles=4096, n_replicates=4
        )
        self.assertAlmostEqual(r_fft.f1_a_kj, r_sis.f_kj[1], delta=0.05)
        self.assertAlmostEqual(r_fft.f2_kj, f2_is, delta=0.05)
        self.assertAlmostEqual(r_fft.f2_kj, r_sis.f_kj[2], delta=0.10)

        # Pure Ar + Ar
        r_ar = double_occupancy_fft(self.field16, AR_LJ, T)
        h_ar = multi_occupancy_histogram(
            self.field16, AR_LJ, n_guests=2, n_samples_per_rep=32768, n_replicates=4
        )
        f2_ar, _ = h_ar.free_energy(T)
        self.assertAlmostEqual(r_ar.f2_kj, f2_ar, delta=0.15)

        # Mixed CH4 + H2
        r_mix = double_occupancy_fft(self.field16, CH4_TRAPPE, T, guest_b=H2_MICHELS)
        h_mix = multi_occupancy_histogram(
            self.field16, [CH4_TRAPPE, H2_MICHELS], n_samples_per_rep=32768, n_replicates=4
        )
        f_mix, _ = h_mix.free_energy(T)
        self.assertAlmostEqual(r_mix.f2_kj, f_mix, delta=0.10)

    def test_h2_high_occupancy_ladder_and_grand_potential(self) -> None:
        """SIS n=1..4 matches IS-histogram at n=3 and gives physical grand-potential occupancy."""
        T = 250.0
        sis = multi_occupancy_sis(
            self.field16, H2_MICHELS, T, n_max=4, n_particles=4096, n_replicates=4
        )
        h3 = multi_occupancy_histogram(
            self.field16, H2_MICHELS, n_guests=3, n_samples_per_rep=65536, n_replicates=4
        )
        f3_is, _ = h3.free_energy(T)
        self.assertAlmostEqual(sis.f_kj[3], f3_is, delta=0.20)
        # Incremental binding free energy should increase monotonically with n due to crowding
        self.assertLess(sis.delta_f_kj[1], sis.delta_f_kj[2])
        self.assertLess(sis.delta_f_kj[2], sis.delta_f_kj[3])
        self.assertLess(sis.delta_f_kj[3], sis.delta_f_kj[4])

        omega, mean_n, probs = cage_grand_potential_multi(T, mu_guest_kj=145.0, f_by_n_kj=sis.f_kj)
        self.assertLess(omega, 0.0)
        self.assertAlmostEqual(sum(probs.values()), 1.0, places=12)
        self.assertGreater(mean_n, 2.5)

    def test_hs3_structure_h_lattice_and_20hedron(self) -> None:
        """sH (HS3) generates 5^12 ('12'), 4^3 5^6 6^3 ('12_1'), and 5^12 6^8 ('20') cages."""
        hs3 = generate_tip4pice_lattice("HS3", seed=1)
        self.assertEqual(hs3.structure, "HS3")
        self.assertEqual(len(hs3.cage_indices("12")), 48)
        self.assertEqual(len(hs3.cage_indices("12_1")), 32)
        self.assertEqual(len(hs3.cage_indices(12)), 80)
        self.assertEqual(len(hs3.cage_indices(20)), 16)
        self.assertEqual(len(hs3.cage_indices("20")), 16)

        env20 = extract_cage_environment(hs3, hs3.cage_indices(20)[0])
        self.assertEqual(env20.structure, "HS3")
        self.assertEqual(env20.cage_type, 20)
        self.assertEqual(env20.cage_label, "20")
        self.assertGreater(env20.wall_radius_aa, 5.1)
        self.assertLess(env20.wall_radius_aa, 5.6)

        field20 = build_cage_potential_field(env20, spacing_aa=0.20, ewald_alpha=0.36)
        r_fft = double_occupancy_fft(field20, H2_MICHELS, 250.0)
        self.assertTrue(np.isfinite(r_fft.f1_a_kj))
        self.assertTrue(np.isfinite(r_fft.f2_kj))
        self.assertLess(r_fft.f2_kj - r_fft.f1_a_kj, r_fft.f1_a_kj + 20.0)


if __name__ == "__main__":
    unittest.main()
