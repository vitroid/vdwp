"""Verification test suite for the refactored vdwp library.

Compatible with both ``python -m unittest`` and ``pytest``.
"""

from __future__ import annotations

import subprocess
import sys
import unittest
import warnings

import numpy as np
from scipy.integrate import quad

import vdwp
from vdwp import antoine, chempot, crystals, eos, equilibrium, ljd, models, physconst as pc, reference, vdWP


class TestPackagingAndImports(unittest.TestCase):
    def test_no_eager_matplotlib_import(self) -> None:
        code = "import sys, vdwp; assert 'matplotlib' not in sys.modules"
        proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)

    def test_legacy_ljd_shim(self) -> None:
        from ljd.ljd import cellpotential, fvalue2

        self.assertIs(cellpotential, ljd.cellpotential)
        self.assertIs(fvalue2, ljd.fvalue2)

    def test_antoine_import_and_values(self) -> None:
        p_273 = antoine.calculate_vapor_pressure(273.15, *antoine.WATER_ANTOINE_ABC)
        self.assertGreater(p_273, 500.0)
        self.assertLess(p_273, 700.0)
        mu_w = antoine.calculate_chemical_potential_of_water(273.15)
        self.assertIsInstance(mu_w, float)


class TestLJD(unittest.TestCase):
    def setUp(self) -> None:
        self.T = 280.0
        self.beta = 1.0 / (pc.NkB * self.T)

    def test_cellpotential_zero_limit(self) -> None:
        w0 = ljd.cellpotential(0.0, 3.1650, 154.54 * pc.NkB, 20, 3.95, a=0.3834)
        w_small = ljd.cellpotential(1e-5, 3.1650, 154.54 * pc.NkB, 20, 3.95, a=0.3834)
        self.assertAlmostEqual(w0, w_small, places=7)

        arr = ljd.cellpotential(np.array([0.0, 1e-5, 0.5]), 3.1650, 154.54 * pc.NkB, 20, 3.95, a=0.3834)
        self.assertEqual(arr.shape, (3,))
        self.assertAlmostEqual(float(arr[0]), w0, places=12)

    def _ref_quad(self, shells: list[tuple[float, int]], sig: float, eps: float, a: float) -> float:
        r_max = min(R for R, _ in shells) - a
        r_s = np.linspace(1e-5, r_max * 0.9999, 4000)
        cp_s = sum(ljd.cellpotential(r_s, sig, eps, z, R, a=a) for R, z in shells)
        cp_min = float(np.min(cp_s))

        def ig(r: float) -> float:
            if r <= 0.0 or r >= r_max:
                return 0.0
            w = sum(ljd.cellpotential(r, sig, eps, z, R, a=a) for R, z in shells)
            v = -self.beta * (w - cp_min)
            return 0.0 if v < -700.0 else float(np.exp(v) * r**2)

        val, _ = quad(ig, 0.0, r_max, limit=200, epsabs=1e-12, epsrel=1e-12)
        return float(cp_min - np.log(4.0 * np.pi * val * 1e-30) / self.beta)

    def test_single_and_multishell_against_quad(self) -> None:
        # 1-shell Kihara
        f_kih = ljd.cage_free_energy(3.95, 20, 3.1650, 154.54 * pc.NkB, self.beta, a=0.3834)
        f_ref = self._ref_quad([(3.95, 20)], 3.1650, 154.54 * pc.NkB, a=0.3834)
        self.assertAlmostEqual(f_kih, f_ref, places=10)

        # Forbidden large guest (no overflow/underflow or spurious boundary value)
        f_big = ljd.cage_free_energy(3.95, 20, 4.50, 200.0 * pc.NkB, self.beta, a=0.65)
        f_big_ref = self._ref_quad([(3.95, 20)], 4.50, 200.0 * pc.NkB, a=0.65)
        self.assertAlmostEqual(f_big, f_big_ref, places=8)

        # Multi-shell sH 5^12 6^8
        shells = [(5.0143, 12), (5.2759, 12), (5.7625, 12)]
        f_ms = ljd.cage_free_energy_multishell(shells, 3.1650, 154.54 * pc.NkB, self.beta, a=0.3834)
        f_ms_ref = self._ref_quad(shells, 3.1650, 154.54 * pc.NkB, a=0.3834)
        self.assertAlmostEqual(f_ms, f_ms_ref, places=10)

        # Deprecated fvalue wrapper still works
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            f_old = ljd.fvalue(dict(shells), 3.1650, 154.54 * pc.NkB, self.beta, a=0.3834)
        self.assertAlmostEqual(f_old, f_ms, places=12)

    def test_langmuir_constant_identity(self) -> None:
        P_test = 50.0 * pc.ATM_TO_PA
        C = ljd.langmuir_constant(3.95, 20, 3.1650, 154.54, self.T, a=0.3834)
        fc = ljd.cage_free_energy(3.95, 20, 3.1650, 154.54 * pc.NkB, self.beta, a=0.3834)
        mu = chempot.ideal_gas_chemical_potential(self.T, P_test)
        self.assertAlmostEqual(C * P_test, float(np.exp(self.beta * (mu - fc))), places=10)

    def test_invalid_radius_raises(self) -> None:
        with self.assertRaises(ValueError):
            ljd.cage_free_energy(0.3, 20, 3.1650, 154.54 * pc.NkB, self.beta, a=0.3834)


class TestEOSAndReference(unittest.TestCase):
    def test_pr_eos_pure_matches_mixture(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        f_p, phi_p, Z_p = eos.pr_eos_pure(280.0, P, models.METHANE_PP72)
        f_m, phi_m, Z_m = eos.pr_eos_mixture(280.0, P, [1.0, 0.0], [models.METHANE_PP72, models.ETHANE_PP72])
        self.assertAlmostEqual(f_p, float(f_m[0]), places=6)
        self.assertAlmostEqual(phi_p, float(phi_m[0]), places=10)
        self.assertAlmostEqual(Z_p, Z_m, places=10)
        self.assertGreater(phi_p, 0.8)
        self.assertLess(phi_p, 0.95)

    def test_binary_fluid_curve_monotone_theta(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        fc = eos.compute_binary_fluid_curve(278.0, P, [models.METHANE_PP72, models.ETHANE_PP72])
        self.assertTrue(np.all(np.diff(fc.theta) >= -1e-12))
        self.assertAlmostEqual(float(fc.theta[0]), 0.0, places=12)
        self.assertAlmostEqual(float(fc.theta[-1]), 0.5 * np.pi, places=12)

    def test_analytic_delta_mu_beta_L_vs_quad(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        s = models.SI_PP72
        dh0 = s.dh0_ice - s.dh_fus
        for T in (273.15, 276.0, 285.0):
            ana = reference.delta_mu_beta_L(T, P, s)
            integ, _ = quad(
                lambda Tp: (dh0 + s.a_cp * (Tp - 273.15) + 0.5 * s.b_cp * (Tp - 273.15) ** 2)
                / (pc.NkB * Tp**2),
                273.15,
                T,
            )
            num = (s.dmu0 / (pc.NkB * 273.15) - integ + s.dV_beta_L * 1e-9 * P / (pc.NkB * T)) * pc.NkB * T
            self.assertAlmostEqual(ana, num, places=12)


class TestLegacyVdWPAndEquilibrium(unittest.TestCase):
    def test_legacy_vdWP_scalar_and_array(self) -> None:
        T_arr = np.array([273.15, 280.0])
        fc = {12: np.array([138.0, 140.0]), 14: np.array([135.0, 137.0])}
        mu = chempot.ideal_gas_chemical_potential(T_arr, 50.0 * pc.ATM_TO_PA)
        dmu = vdWP.calculate_chemical_potential_by_occupation(T_arr, fc, mu, ["CS1"])
        self.assertEqual(dmu["CS1"].shape, (2,))
        self.assertTrue(np.all(dmu["CS1"] < 0.0))

        occ_mix = vdWP.calculate_cage_occupancies_mixture([mu[0], mu[0] - 5.0], [{12: 138.0}, {12: 140.0}], 273.15)
        self.assertEqual(len(occ_mix[12]), 2)
        self.assertLess(sum(occ_mix[12]), 1.0)

    def test_single_component_methane_50atm(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        T_diss = equilibrium.solve_dissociation_temperature(P, models.METHANE_PP72, models.SI_PP72)
        self.assertAlmostEqual(T_diss, 279.584, places=2)

        P_back = equilibrium.solve_dissociation_pressure(T_diss, models.METHANE_PP72, models.SI_PP72)
        self.assertAlmostEqual(P_back / P, 1.0, places=6)

        res_at = equilibrium.compute_single_coexistence(T_diss, P, models.METHANE_PP72, models.SI_PP72)
        self.assertAlmostEqual(res_at.water_rich.ratio, res_at.gas_rich.ratio, places=7)

        res_low = equilibrium.compute_single_coexistence(273.15, P, models.METHANE_PP72, models.SI_PP72)
        self.assertTrue(res_low.stable)
        self.assertGreater(res_low.width, 0.003)

        res_hi = equilibrium.compute_single_coexistence(T_diss + 1.0, P, models.METHANE_PP72, models.SI_PP72)
        self.assertFalse(res_hi.stable)
        self.assertEqual(res_hi.width, 0.0)

    def test_sh_structure_supported_in_hydrate_system(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        sys_sh = equilibrium.HydrateSystem(275.0, P, [models.METHANE_PP72], [models.SH_MS94])
        phi = sys_sh.phi_w("sH", [P])
        r1 = sys_sh.composition("sH", [P])[0]
        self.assertIsInstance(phi, float)
        self.assertGreater(r1, 0.0)
        self.assertLess(r1, models.SH_MS94.stoichiometric_ratio)

    def test_binary_ch4_c2h6_reentrant_transition(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        ethane_sii = models.GuestParams(
            name="C2H6", a=0.5651, sigma=3.3400, eps_k=179.62, Tc=305.32, Pc=4.872e6, omega=0.0995
        )
        guests = (models.METHANE_PP72, ethane_sii)
        structs = (models.SI_PP72, models.SII_PP72)

        ridges, quads = equilibrium.compute_binary_three_phase_ridge(P, guests, structs, n_y=40)
        self.assertEqual(len(quads), 2)
        self.assertLess(quads[0].y2_gas, 0.02)
        self.assertGreater(quads[1].y2_gas, 0.20)

        for q in quads:
            sys_q = equilibrium.HydrateSystem(q.T, P, guests, structs)
            p1 = float(sys_q.phi_w("sI", [q.f1_Pa, q.f2_Pa]))
            p2 = float(sys_q.phi_w("sII", [q.f1_Pa, q.f2_Pa]))
            self.assertAlmostEqual(p1, 0.0, places=5)
            self.assertAlmostEqual(p2, 0.0, places=5)

        sl = equilibrium.extract_binary_isothermal_domains(278.0, P, guests, structs, n_theta=100, n_s=8)
        self.assertGreater(len(sl.loops_r["sI"]), 0)
        self.assertGreater(len(sl.loops_r["sII"]), 0)
        self.assertGreater(len(sl.tielines_f), 0)

        # Verify every sI-sII tie-line satisfies Phi_sI == Phi_sII <= 0
        sys278 = equilibrium.HydrateSystem(278.0, P, guests, structs)
        for f1c, f2c in sl.tielines_f:
            p1 = float(sys278.phi_w("sI", [f1c, f2c]))
            p2 = float(sys278.phi_w("sII", [f1c, f2c]))
            self.assertAlmostEqual(p1, p2, places=4)
            self.assertLessEqual(p1, 1e-4)

    def test_water_phase_auto_and_ice_melting_temperature(self) -> None:
        P0 = 0.0
        T_m0 = reference.ice_melting_temperature(P0, models.SI_PP72)
        self.assertAlmostEqual(T_m0, 273.15, places=6)

        P50 = 50.0 * pc.ATM_TO_PA
        T_m_sI = reference.ice_melting_temperature(P50, models.SI_PP72)
        T_m_sII = reference.ice_melting_temperature(P50, models.SII_PP72)
        # Melting temperature is structure-independent and depressed by ~0.37 K at 50 atm
        self.assertAlmostEqual(T_m_sI, T_m_sII, places=8)
        self.assertLess(T_m_sI, 273.15)
        self.assertGreater(T_m_sI, 272.5)

        # Above T_ice(P): auto == liquid; below T_ice(P): auto == ice > liquid
        res_above = equilibrium.compute_single_coexistence(
            274.0, P50, models.METHANE_PP72, models.SI_PP72, water_phase="auto"
        )
        res_above_L = equilibrium.compute_single_coexistence(
            274.0, P50, models.METHANE_PP72, models.SI_PP72, water_phase="liquid"
        )
        self.assertEqual(res_above.water_phase, "liquid")
        self.assertAlmostEqual(res_above.water_rich.ratio, res_above_L.water_rich.ratio, places=12)

        res_below = equilibrium.compute_single_coexistence(
            260.0, P50, models.METHANE_PP72, models.SI_PP72, water_phase="auto"
        )
        res_below_ice = equilibrium.compute_single_coexistence(
            260.0, P50, models.METHANE_PP72, models.SI_PP72, water_phase="ice"
        )
        res_below_L = equilibrium.compute_single_coexistence(
            260.0, P50, models.METHANE_PP72, models.SI_PP72, water_phase="liquid"
        )
        self.assertEqual(res_below.water_phase, "ice")
        self.assertAlmostEqual(res_below.water_rich.ratio, res_below_ice.water_rich.ratio, places=12)
        # Ice is more stable than supercooled water -> higher f_min and higher r_min
        self.assertGreater(res_below.water_rich.fugacity_Pa, res_below_L.water_rich.fugacity_Pa)
        self.assertGreater(res_below.water_rich.ratio, res_below_L.water_rich.ratio)

    def test_binary_ch4_c3h8_handles_unstable_sI_and_vle_pinch(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        guests = (models.METHANE_PP72, models.PROPANE_PP72)
        structs = (models.SI_PP72, models.SII_PP72)
        ridges, quads = equilibrium.compute_binary_three_phase_ridge(P, guests, structs, n_y=30)
        # Pure propane cannot form sI (nan), while sII forms across the full composition range
        self.assertTrue(np.isnan(ridges["sI"][-1].T_diss))
        self.assertTrue(np.isfinite(ridges["sII"][-1].T_diss))
        self.assertEqual(len(quads), 1)
        self.assertIn("sI -> sII", quads[0].label)

        sl = equilibrium.extract_binary_isothermal_domains(
            275.0, P, guests, structs, n_theta=100, n_s=8
        )
        self.assertTrue(sl.fluid_curve.has_vle)
        pinch = sl.fluid_curve.vle_pinch
        self.assertIsNotNone(pinch)
        assert pinch is not None
        self.assertAlmostEqual(pinch.f1_Pa / 1e6, 3.70, places=1)
        self.assertAlmostEqual(pinch.f2_Pa / 1e6, 0.372, places=2)
        self.assertLess(pinch.y2_vapor, pinch.y2_liquid)
        self.assertEqual(len(sl.loops_r["sI"]), 1)
        self.assertEqual(len(sl.loops_r["sII"]), 1)
        self.assertEqual(len(sl.coexistence_bands), 1)
        self.assertGreater(len(sl.water_rich_transitions), 0)
        self.assertGreater(len(sl.fluid_rich_transitions), 0)

        # Ideal gas has no VLE pinch
        fc_ig = eos.compute_binary_fluid_curve(275.0, P, guests, use_eos=False)
        self.assertIsNone(fc_ig.vle_pinch)

    def test_coexistence_bands_polygons_and_tieline_z2r(self) -> None:
        # Exact lever-rule midpoint check in (z2, r)
        pA = (0.10, 0.05)  # r=0.15, z2=1/3
        pB = (0.04, 0.06)  # r=0.10, z2=0.6
        z_arr, r_arr = equilibrium.tieline_curve_z2r(pA, pB, n_pts=3)
        self.assertAlmostEqual(float(r_arr[1]), 0.125, places=12)
        self.assertAlmostEqual(float(z_arr[1]), 0.055 / 0.125, places=12)

        P = 50.0 * pc.ATM_TO_PA
        ethane_sii = models.GuestParams(
            name="C2H6", a=0.5651, sigma=3.3400, eps_k=179.62, Tc=305.32, Pc=4.872e6, omega=0.0995
        )
        guests = (models.METHANE_PP72, ethane_sii)
        structs = (models.SI_PP72, models.SII_PP72)
        sl = equilibrium.extract_binary_isothermal_domains(278.0, P, guests, structs, n_theta=120, n_s=8)
        self.assertEqual(len(sl.coexistence_bands), 2)
        b_lo, b_hi = sl.coexistence_bands
        self.assertLess(float(b_lo.r_first[0, 1]), float(b_hi.r_first[0, 1]))
        for band in sl.coexistence_bands:
            poly_r = band.polygon_r
            poly_z = band.polygon_z2r(n_cap=8)
            np.testing.assert_allclose(poly_r[0], poly_r[-1], atol=1e-12)
            np.testing.assert_allclose(poly_z[0], poly_z[-1], atol=1e-12)

    def test_trace_structural_transitions_across_ice_and_liquid(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        ethane_sii = models.GuestParams(
            name="C2H6", a=0.5651, sigma=3.3400, eps_k=179.62, Tc=305.32, Pc=4.872e6, omega=0.0995
        )
        guests = (models.METHANE_PP72, ethane_sii)
        structs = (models.SI_PP72, models.SII_PP72)
        tr = equilibrium.trace_structural_transitions(
            P, [260.0, 270.0, 278.0, 284.0], guests, structs, n_theta=120, n_s=6
        )
        self.assertEqual(len(tr["water_rich"]), 2)
        self.assertEqual(len(tr["fluid_rich"]), 2)
        # Low-ethane branch exists up to Q1 (~279.8 K): 3 temperatures (260, 270, 278)
        self.assertEqual(len(tr["water_rich"][0]), 3)
        self.assertEqual(len(tr["fluid_rich"][0]), 3)
        # High-ethane branch exists up to Q2 (~287.0 K): all 4 temperatures
        self.assertEqual(len(tr["water_rich"][1]), 4)
        self.assertEqual(len(tr["fluid_rich"][1]), 4)
        self.assertEqual(tr["water_rich"][1][0].water_phase, "ice")
        self.assertEqual(tr["water_rich"][1][-1].water_phase, "liquid")
        # High-ethane fluid-rich z2_first is shifted below water-rich z2_first
        self.assertLess(tr["fluid_rich"][1][1].z2_first, tr["water_rich"][1][1].z2_first)

    def test_3shell_sk08_presets(self) -> None:
        self.assertEqual(sum(z for _, z in models.SHELLS_SI_3SHELL[12]), 76)
        self.assertEqual(sum(z for _, z in models.SHELLS_SI_3SHELL[14]), 80)
        self.assertEqual(sum(z for _, z in models.SHELLS_SII_3SHELL[12]), 64)
        self.assertEqual(sum(z for _, z in models.SHELLS_SII_3SHELL[16]), 98)
        p_ch4 = equilibrium.solve_dissociation_pressure(
            273.15, models.METHANE_SK08, models.SI_3SHELL_SK08, use_eos=True
        )
        self.assertAlmostEqual(p_ch4 / 1e6, 2.635, places=2)

    def test_eutectic_pinchoff_and_floating_island_topologies(self) -> None:
        P = 50.0 * pc.ATM_TO_PA
        structs = (models.SI_3SHELL_SK08, models.SII_3SHELL_SK08)
        c3_bs00 = models.GuestParams(
            name="C3H8", a=0.6502, sigma=3.41670, eps_k=192.855, Tc=369.83, Pc=4.248e6, omega=0.1523
        )
        co2_sk08 = models.GuestParams(
            name="CO2", a=0.6805, sigma=2.97638, eps_k=175.405, Tc=304.128, Pc=7.3773e6, omega=0.2239
        )

        # Category 4 (C3H8 + C2H6): eutectic pinch-off and large Delta r
        sl_below = equilibrium.extract_binary_isothermal_domains(
            274.0, P, (c3_bs00, models.ETHANE_SK08), structs, use_eos=True, n_theta=120, n_s=8
        )
        self.assertEqual(len(sl_below.loops_r["sI"]), 1)
        self.assertEqual(len(sl_below.loops_r["sII"]), 1)
        self.assertEqual(len(sl_below.coexistence_bands), 1)
        band = sl_below.coexistence_bands[0]
        dr = float(band.r_first[0, 0] + band.r_first[0, 1] - band.r_second[0, 0] - band.r_second[0, 1])
        self.assertGreater(abs(dr), 0.05)

        # Above T_eut (~276.6 K) and below T_diss(C3H8 ~277.3 K): separated sII and sI islands
        sl_above = equilibrium.extract_binary_isothermal_domains(
            277.0, P, (c3_bs00, models.ETHANE_SK08), structs, use_eos=True, n_theta=120, n_s=8
        )
        self.assertEqual(len(sl_above.loops_r["sI"]), 1)
        self.assertEqual(len(sl_above.loops_r["sII"]), 1)
        self.assertEqual(len(sl_above.coexistence_bands), 0)
        self.assertTrue(np.any(sl_above.s_W > sl_above.s_F))

        # Category 5 (CO2 + C3H8): detached mid-composition floating sII island above T_diss(CO2)
        sl_isl = equilibrium.extract_binary_isothermal_domains(
            286.0, P, (co2_sk08, c3_bs00), structs, use_eos=True, n_theta=140, n_s=8
        )
        self.assertEqual(len(sl_isl.loops_r["sI"]), 0)
        self.assertEqual(len(sl_isl.loops_r["sII"]), 1)
        loop_f = sl_isl.loops_f["sII"][0]
        # Detached from both pure-CO2 (f2=0) and pure-C3H8 (f1=0) axes
        self.assertGreater(float(np.min(loop_f[:, 0])), 1e4)
        self.assertGreater(float(np.min(loop_f[:, 1])), 1e4)

        # Unequal W/F transition counts (CH4 + CF4 at 235 K): must match globally closest angle,
        # not cross-link an axis-terminated low-z2 W transition to a high-z2 F transition.
        cf4_kih = models.GuestParams(
            name="CF4", a=0.72783, sigma=3.1356, eps_k=153.89, Tc=227.51, Pc=3.750e6, omega=0.1785
        )
        sl_ep = equilibrium.extract_binary_isothermal_domains(
            235.0, P, (models.METHANE_SK08, cf4_kih), structs, use_eos=True, n_theta=120, n_s=6
        )
        self.assertEqual(len(sl_ep.coexistence_bands), 1)
        bd_ep = sl_ep.coexistence_bands[0]
        z2_w = float(bd_ep.r_first[0, 1] / np.sum(bd_ep.r_first[0]))
        z2_f = float(bd_ep.r_first[-1, 1] / np.sum(bd_ep.r_first[-1]))
        self.assertGreater(z2_w, 0.5)
        self.assertGreater(z2_f, 0.5)


if __name__ == "__main__":
    unittest.main()
