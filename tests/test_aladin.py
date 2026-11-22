import datetime as dt, os, sys, unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'tools'))
import aladin


class Listing(unittest.TestCase):
    def test_runs_and_variables_from_the_directory_listing(self):
        html = ('<a href="ALADLAMB4opendata_2026112200_CLSWIND_SPEED.grb.bz2">x</a>'
                '<a href="ALADLAMB4opendata_2026112200_SURFCAPE_POS_F00.grb.bz2">x</a>'
                '<a href="ALADLAMB4opendata_2026112100_CLSWIND_SPEED.grb.bz2">x</a>')
        runs = aladin.listed_runs(html)
        self.assertEqual(runs['2026112200'], {'CLSWIND_SPEED', 'SURFCAPE_POS_F00'})
        self.assertEqual(runs['2026112100'], {'CLSWIND_SPEED'})

    def test_file_name(self):
        run = dt.datetime(2026, 11, 22, 6, tzinfo=dt.timezone.utc)
        self.assertEqual(aladin.file_name(run, 'MSLPRESSURE'), 'ALADLAMB4opendata_2026112206_MSLPRESSURE.grb.bz2')


class Weights(unittest.TestCase):
    def test_inverse_distance_weights_sum_to_one(self):
        w = aladin.idw([(1, 1.0), (2, 2.0), (3, 2.0), (4, 4.0)])
        self.assertAlmostEqual(sum(x for _, x in w), 1.0)
        self.assertGreater(dict(w)[1], dict(w)[4])

    def test_a_point_on_the_grid_takes_that_value(self):
        self.assertEqual(aladin.idw([(7, 0.01), (8, 2.0)]), [(7, 1.0)])


class Package(unittest.TestCase):
    def test_rain_without_a_step_zero_accumulation(self):
        run = dt.datetime(2026, 11, 22, 0, tzinfo=dt.timezone.utc)
        p = aladin.package(run, [0, 1, 2], {'prec': {1: [0.4], 2: [1.0]}}, [{'id': 'x'}], [], 'key')
        self.assertEqual(p['spots']['x']['rain'], [0.0, 0.4, 0.6])

    def test_units_and_derived_values(self):
        run = dt.datetime(2026, 11, 22, 0, tzinfo=dt.timezone.utc)
        steps = [0, 1, 2]
        data = {'speed': {0: [5.0], 1: [6.04], 2: [None]}, 'dir': {0: [359.6], 1: [90.0], 2: [180.0]},
                'gust_u': {0: [1.0], 1: [3.0], 2: [6.0]}, 'gust_v': {0: [1.0], 1: [4.0], 2: [8.0]},
                't2m': {0: [273.15], 1: [283.15], 2: [None]}, 'cloud': {0: [0.5], 1: [1.0], 2: [0.0]},
                'prec': {0: [0.0], 1: [1.5], 2: [1.5]}, 'pmsl': {0: [101325.0], 1: [None], 2: [100000.0]},
                'cape': {0: [-3.0], 1: [120.4], 2: [None]}}
        p = aladin.package(run, steps, data, [{'id': 'x'}], [], 'key')
        s = p['spots']['x']
        self.assertEqual(p['model'], 'ALADIN-CZ'); self.assertEqual(p['runTime'], '2026-11-22T00:00:00Z')
        self.assertEqual(s['wind']['speed'], [5.0, 6.0, None]); self.assertEqual(s['wind']['dir'], [0, 90, None])
        self.assertEqual(s['gust'], [None, 5.0, 10.0])
        self.assertEqual(s['temperature'], [0.0, 10.0, None])
        self.assertEqual(s['cloud'], [50.0, 100.0, 0.0])
        self.assertEqual(s['rain'], [0.0, 1.5, 0.0])
        self.assertEqual(s['pressure'], [1013.2, None, 1000.0])
        self.assertEqual(s['cape'], [0, 120, None])
        self.assertEqual(p['layers']['wind']['times'], [0, 60, 120])
        self.assertIn('CC BY 4.0', p['source'])


if __name__ == '__main__':
    unittest.main()
