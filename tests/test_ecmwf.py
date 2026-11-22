import datetime as dt, sys, unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'tools'))
import ecmwf


class EcmwfTest(unittest.TestCase):
    def test_steps(self):
        s = ecmwf.steps(240)
        self.assertEqual(s[:3], [0, 3, 6]); self.assertIn(144, s); self.assertIn(150, s); self.assertEqual(s[-1], 240)
        self.assertNotIn(147, s)

    def test_bilinear_weights(self):
        # Global 0.1° grid starting at 90N / 180E (-180), as in the open data files.
        pts = ecmwf.weights(46.95, 17.85, 3600, 1801, 90.0, 180.0)
        self.assertAlmostEqual(sum(w for _, w in pts), 1.0)
        j, i = divmod(pts[0][0], 3600)
        self.assertEqual(j, 430); self.assertEqual(i, 1978)

    def test_package(self):
        run = dt.datetime(2026, 11, 20, 0, tzinfo=dt.timezone.utc)
        spots = [{'id': 'a', 'lat': 47, 'lon': 18}]
        data = {0: {'10u': [0.0], '10v': [-5.0], '10fg': [0.0], '2t': [283.15], 'tp': [0.0], 'tcc': [0.5], 'msl': [101325.0]},
                3: {'10u': [3.0], '10v': [4.0], '10fg': [9.0], '2t': [284.15], 'tp': [0.003], 'tcc': [1.2], 'msl': [101000.0]}}
        p = ecmwf.package(run, [0, 3], data, spots, [], 'k')
        a = p['spots']['a']
        self.assertEqual(p['runTime'], '2026-11-20T00:00:00Z'); self.assertEqual(p['layers']['wind']['times'], [0, 180])
        self.assertEqual(a['wind']['speed'], [5.0, 5.0]); self.assertEqual(a['wind']['dir'][0], 0)  # from the north
        self.assertEqual(a['wind']['dir'][1], 217)
        self.assertEqual(a['rain'], [0.0, 1.0]); self.assertEqual(a['cloud'], [50.0, 100.0])
        self.assertEqual(a['temperature'], [10.0, 11.0]); self.assertEqual(a['pressure'], [1013.2, 1010.0])
        self.assertEqual(a['gust'], [None, 9.0])


if __name__ == '__main__':
    unittest.main()
