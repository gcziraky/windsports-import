import datetime as dt, sys, unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'tools'))
import geosphere


class GeoSphereTest(unittest.TestCase):
    def test_bilinear_and_dewpoint(self):
        lats, lons = [47.0, 47.009, 47.018], [18.0, 18.0135, 18.027]
        g = [[0, 1, 2], [10, 11, 12], [20, 21, 22]]
        self.assertAlmostEqual(geosphere.bilinear(lats, lons, g, 47.0045, 18.00675), 5.5)
        self.assertIsNone(geosphere.bilinear(lats, lons, g, 46.0, 18.0))
        self.assertAlmostEqual(geosphere.dewpoint(20.0, 50.0), 9.26, places=1)
        self.assertIsNone(geosphere.dewpoint(5.0, None))

    def test_package(self):
        run = dt.datetime(2026, 11, 20, 12, tzinfo=dt.timezone.utc)
        series = {'10u': {0: [3.0, 0.0]}, '10v': {0: [4.0, -2.0]}, '10fg': {0: [None, 9.0]}, '2t': {0: [10.0, 11.0]},
                  '2r': {0: [100.0, 50.0]}, 'tp': {0: [None, 0.4]}, 'tcc': {0: [12.0, 101.0]}, 'msl': {0: [101325.0, 101000.0]}}
        p = geosphere.package(run, [0.0, 1.0], series, [{'id': 'a'}], 'k', [])
        a = p['spots']['a']
        self.assertEqual(p['model'], 'AROME-AT'); self.assertEqual(p['layers']['wind']['times'], [0, 60])
        self.assertEqual(a['wind'], {'speed': [5.0, 2.0], 'dir': [217, 0]})
        self.assertEqual(a['gust'], [None, 9.0]); self.assertEqual(a['rain'], [0.0, 0.4]); self.assertEqual(a['cloud'], [12.0, 100])
        self.assertEqual(a['dewpoint'][0], 10.0); self.assertEqual(a['cape'], [None, None])


    def test_points_outside_the_map_box(self):
        run = dt.datetime(2026, 11, 28, 3, tzinfo=dt.timezone.utc)
        spots = [{'lat': 47.0, 'lon': 18.0}, {'lat': 45.8195, 'lon': 10.8335}, {'lat': 41.89, 'lon': 19.3}, {'lat': 43.2555, 'lon': 16.633}]
        asked = []
        def fake(points, start, end):
            asked.append(points)
            return [0.0, 1.0], {p: [[1.0 + k, 2.0 + k] for k in range(len(points))] for p in geosphere.PARAMS}
        old = geosphere.point_request; geosphere.point_request = fake
        try:
            per_param = {'10u': {0.0: [5.0, None, None, None], 1.0: [6.0, None, None, None]}}
            n = geosphere.add_points(per_param, spots, run, 1, [])
        finally:
            geosphere.point_request = old
        self.assertEqual(n, 2)  # Garda and Bol; the Hungarian spot is on the grid, Ulcinj outside the model
        self.assertEqual(asked[0], [spots[1], spots[3]])
        self.assertEqual(per_param['10u'][0.0], [5.0, 1.0, None, 2.0])
        self.assertEqual(per_param['10u'][1.0], [6.0, 2.0, None, 3.0])
        self.assertEqual(per_param['msl'][1.0][3], 3.0)


if __name__ == '__main__':
    unittest.main()
