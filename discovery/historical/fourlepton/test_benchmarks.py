import math
import unittest

from heavy_flavour import poisson_upper
from replay import read_candidate_bins
from sdc import last_stage
from vbf_decay import boost


class FourLeptonBenchmarks(unittest.TestCase):
    def test_sdc_charges_flavours_and_trigger(self):
        event = [
            (11, 45.0, 0.0, 0.0, 45.0),
            (-11, -45.0, 0.0, 0.0, 45.0),
            (13, 0.0, 15.0, 0.0, 15.0),
            (-13, 0.0, -15.0, 0.0, 15.0),
        ]
        self.assertEqual(last_stage(event), 3)
        self.assertEqual(last_stage([event[0], event[0], event[2], event[2]]), 2)
        self.assertEqual(last_stage([event[0], event[2], event[3]]), 0)
        self.assertEqual(last_stage(event[:3]), 1)

    def test_statistical_unit_is_a_source_collision(self):
        def row(src, channel, mass, w, probability):
            return dict(
                source=src,
                channel=channel,
                mass_gev=mass,
                generator_weight=w,
                response_probability=probability,
            )

        rates, cov = read_candidate_bins(
            [
                row(0, 1, 100, 2, 0.5),
                row(0, 1, 100, 2, 0.1),
                row(0, 3, 169.9, 2, 0.25),
                row(1, 1, 100, -1, 1),
            ]
        )
        self.assertAlmostEqual(rates[0], 0.2)
        self.assertAlmostEqual(rates[419], 0.5)
        self.assertAlmostEqual(cov[0, 0], 2.44)
        self.assertAlmostEqual(cov[0, 419], 0.6)

    def test_poisson_bound_and_boost(self):
        self.assertAlmostEqual(poisson_upper(0), -math.log(0.05))
        self.assertAlmostEqual(poisson_upper(1), 4.7438645184)
        p = (11, 17.0, 8.0, 3.0, 19.0)
        beta = (0.1, -0.3, 0.08)
        restored = boost(boost(p, beta), [-x for x in beta])
        for a, b in zip(restored, p):
            self.assertAlmostEqual(a, b)


if __name__ == "__main__":
    unittest.main()
