import datetime as dt, sys, unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'tools'))
import icon


class FakeCodes:
    def __init__(self, keys): self.keys = keys
    def codes_get(self, h, k): return self.keys[k]


def d2_grid():
    # ICON-D2 regular lat-lon grid: 0.02°, south to north.
    return icon.Grid(None, FakeCodes({'Ni': 1215, 'Nj': 746, 'latitudeOfFirstGridPointInDegrees': 43.18,
        'longitudeOfFirstGridPointInDegrees': 356.06, 'latitudeOfLastGridPointInDegrees': 58.08,
        'longitudeOfLastGridPointInDegrees': 20.34, 'iDirectionIncrementInDegrees': 0.02,
        'jDirectionIncrementInDegrees': 0.02, 'jScansPositively': 1}))


class IconTest(unittest.TestCase):
    def test_urls(self):
        run = dt.datetime(2026, 11, 20, 12, tzinfo=dt.timezone.utc)
        self.assertEqual(icon.url('ICON-D2', run, 7, 'u_10m'), 'https://opendata.dwd.de/weather/nwp/icon-d2/grib/12/u_10m/'
                         'icon-d2_germany_regular-lat-lon_single-level_2026112012_007_2d_u_10m.grib2.bz2')
        self.assertTrue(icon.url('ICON-EU', run, 81, 'vmax_10m').endswith('/icon-eu/grib/12/vmax_10m/'
                        'icon-eu_europe_regular-lat-lon_single-level_2026112012_081_VMAX_10M.grib2.bz2'))
        self.assertEqual(icon.MODELS['ICON-EU']['steps'][-1], 120); self.assertNotIn(79, icon.MODELS['ICON-EU']['steps'])

    def test_d2_area_and_weights(self):
        g = d2_grid()
        self.assertTrue(g.inside(46.95, 17.85, icon.MARGIN))   # Balaton
        self.assertTrue(g.inside(47.68, 16.77, icon.MARGIN))   # Fertő
        self.assertFalse(g.inside(46.66, 20.27, icon.MARGIN))  # Szentes: too close to the edge
        self.assertFalse(g.inside(47.6, 20.59, icon.MARGIN))   # Tisza-tó
        pts = g.weights(43.18 + 0.02 * 100.5, 0.02 * 3.25)
        self.assertAlmostEqual(sum(w for _, w in pts), 1.0)
        j, i = divmod(pts[0][0], 1215)
        self.assertEqual(j, 100); self.assertEqual(i, 197 + 3)

    def test_package(self):
        run = dt.datetime(2026, 11, 20, 0, tzinfo=dt.timezone.utc)
        data = {'u_10m': {0: [3.0], 1: [0.0]}, 'v_10m': {0: [4.0], 1: [-2.0]}, 'vmax_10m': {0: [5.0], 1: [7.0]},
                't_2m': {0: [283.15], 1: [284.15]}, 'tot_prec': {0: [0.0], 1: [1.5]}, 'clct': {0: [40.0], 1: [101.0]},
                'pmsl': {0: [101325.0], 1: [101300.0]}, 'cape_ml': {0: [12.4], 1: [-1.0]}}
        p = icon.package('ICON-D2', run, [0, 1], data, [{'id': 'a'}], [], 'k')
        a = p['spots']['a']
        self.assertEqual(p['model'], 'ICON-D2'); self.assertEqual(p['layers']['wind']['times'], [0, 60])
        self.assertEqual(a['wind'], {'speed': [5.0, 2.0], 'dir': [217, 0]})
        self.assertEqual(a['gust'], [None, 7.0]); self.assertEqual(a['rain'], [0.0, 1.5])
        self.assertEqual(a['cloud'], [40.0, 100.0]); self.assertEqual(a['cape'], [12, 0]); self.assertEqual(a['dewpoint'], [None, None])


if __name__ == '__main__':
    unittest.main()
