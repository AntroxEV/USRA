import unittest

import numpy as np

from usra.en8rsa import en8rsa


class En8RsaTests(unittest.TestCase):
    def test_default_period_grid_matches_matlab(self):
        rsa, periods = en8rsa(0.2, "A")

        self.assertEqual(periods.shape, (100,))
        self.assertAlmostEqual(periods[0], 0.02)
        self.assertAlmostEqual(periods[-1], 4.0)
        self.assertEqual(rsa.shape, periods.shape)

    def test_soil_parameters_and_piecewise_breakpoints(self):
        soil_parameters = {
            "A": (1.0, 0.15, 0.4),
            "B": (1.2, 0.15, 0.5),
            "C": (1.15, 0.2, 0.6),
            "D": (1.35, 0.2, 0.8),
            "E": (1.4, 0.15, 0.5),
        }
        ag = 0.2

        for soiltype, (soil_factor, tb, tc) in soil_parameters.items():
            with self.subTest(soiltype=soiltype):
                td = 2.0
                delta = 1e-8
                mid_plateau = (tb + tc) / 2.0
                mid_descent = (tc + td) / 2.0
                periods = np.array(
                    [
                        0.0,
                        tb,
                        tb + delta,
                        mid_plateau,
                        tc,
                        tc + delta,
                        mid_descent,
                        td,
                        td + delta,
                        4.0,
                        4.0 + delta,
                    ]
                )
                rsa, returned_periods = en8rsa(ag, soiltype, periods)
                plateau = ag * soil_factor * 2.5
                expected = np.array(
                    [
                        ag * soil_factor,
                        plateau,
                        plateau,
                        plateau,
                        plateau,
                        plateau * tc / (tc + delta),
                        plateau * tc / mid_descent,
                        plateau * tc / td,
                        plateau * tc * td / (td + delta) ** 2,
                        plateau * tc * td / 4.0**2,
                        0.0,
                    ]
                )

                np.testing.assert_allclose(rsa, expected)
                np.testing.assert_array_equal(returned_periods, periods)

    def test_period_input_shape_is_preserved_including_scalar(self):
        periods = np.array([[0.1, 0.2], [0.3, 0.4]])
        rsa, returned_periods = en8rsa(0.2, "B", periods)

        self.assertEqual(rsa.shape, periods.shape)
        self.assertEqual(returned_periods.shape, periods.shape)

        scalar_rsa, scalar_period = en8rsa(0.2, "A", 0.1)
        self.assertEqual(scalar_rsa.shape, ())
        self.assertEqual(scalar_period.shape, ())

    def test_unknown_soil_class_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "soiltype"):
            en8rsa(0.2, "F")


if __name__ == "__main__":
    unittest.main()
