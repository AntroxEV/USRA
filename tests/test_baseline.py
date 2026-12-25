import unittest

import numpy as np

from usra.baseline import baseline


class BaselineTests(unittest.TestCase):
    def test_zero_order_output_layout_and_displacement_column(self):
        result = baseline(np.array([2.0, 2.0, 2.0]), 1.0, 0)

        self.assertEqual(result.shape, (3, 5))
        np.testing.assert_allclose(result[:, 0], [0.0, 1.0, 2.0])
        np.testing.assert_allclose(result[:, 1], [2.0, 2.0, 2.0])
        np.testing.assert_allclose(result[:, 2], [0.0, 2.0, 4.0])
        np.testing.assert_allclose(result[:, 3], [0.0, 1.0, 4.0])
        np.testing.assert_allclose(result[:, 4], 0.0)

    def test_linear_baseline_trend_is_removed_and_returned(self):
        time = np.arange(5, dtype=float) * 0.5
        acceleration = 3.0 * time + 2.0

        result = baseline(acceleration, 0.5, 1)

        self.assertEqual(result.shape, (5, 5))
        np.testing.assert_allclose(result[:, 1], 0.0, atol=1e-12)
        np.testing.assert_allclose(result[:, 4], acceleration, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
