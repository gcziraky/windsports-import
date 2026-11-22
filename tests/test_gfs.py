import unittest
import datetime as dt, os, sys, unittest, urllib.parse

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'tools'))
import gfs


class Steps(unittest.TestCase):
    def test_hourly_then_three_hourly(self):
        s = gfs.steps(240)
        self.assertEqual(s[:3], [0, 1, 2]); self.assertIn(120, s); self.assertNotIn(121, s)
        self.assertEqual(s[-2:], [237, 240]); self.assertEqual(len(s), 121 + 40)

    def test_filter_url_asks_only_for_the_box_and_fields(self):
        run = dt.datetime(2026, 11, 22, 6, tzinfo=dt.timezone.utc)
        q = urllib.parse.parse_qs(urllib.parse.urlparse(gfs.filter_url(run, 7)).query)
        self.assertEqual(q['file'], ['gfs.t06z.pgrb2.0p25.f007']); self.assertEqual(q['dir'], ['/gfs.20261122/06/atmos'])
        self.assertEqual(q['var_UGRD'], ['on']); self.assertEqual(q['lev_10_m_above_ground'], ['on'])
        self.assertEqual(q['leftlon'], ['13']); self.assertEqual(q['toplat'], ['51'])


class Inventory(unittest.TestCase):
    def test_byte_ranges_of_the_needed_fields(self):
        idx = '\n'.join([
            '1:0:d=2026112200:PRMSL:mean sea level:6 hour fcst:',
            '2:100:d=2026112200:TMP:500 mb:6 hour fcst:',
            '3:200:d=2026112200:GUST:surface:6 hour fcst:',
            '4:300:d=2026112200:APCP:surface:0-6 hour acc fcst:',
            '5:400:d=2026112200:APCP:surface:5-6 hour acc fcst:',
            '6:500:d=2026112200:UGRD:10 m above ground:6 hour fcst:',
            '7:600:d=2026112200:TCDC:entire atmosphere:0-6 hour ave fcst:'])
        self.assertEqual(gfs.ranges(idx), [(0, 99), (200, 299), (500, 599), (600, None), (300, 399)])


class Rain(unittest.TestCase):
    def test_six_hour_buckets_become_hourly_rates(self):
        steps = [0, 1, 2, 6, 7]
        series = [None, (0, 1, 1.0), (0, 2, 3.0), (0, 6, 7.0), (6, 7, 0.5)]
        self.assertEqual(gfs.rain_rates(series, steps), [0.0, 1.0, 2.0, 1.0, 0.5])

    def test_three_hourly_part(self):
        steps = [120, 123, 126]
        series = [(114, 120, 6.0), (120, 123, 3.0), (120, 126, 3.0)]
        self.assertEqual(gfs.rain_rates(series, steps), [0.0, 1.0, 0.0])

    def test_a_missing_value_does_not_invent_rain(self):
        self.assertEqual(gfs.rain_rates([None, None, (0, 2, 3.0)], [0, 1, 2]), [0.0, None, None])


class Package(unittest.TestCase):
    def test_wind_from_components(self):
        run = dt.datetime(2026, 11, 22, 0, tzinfo=dt.timezone.utc)
        data = {0: {'u': ([0.0], 0, 0), 'v': ([-5.0], 0, 0), 't2m': ([283.15], 0, 0)},
                1: {'u': ([3.0], 0, 1), 'v': ([4.0], 0, 1), 'gust': ([9.04], 0, 1), 'tcc': ([40.0], 0, 1), 'prmsl': ([101500.0], 0, 1)}}
        p = gfs.package(run, [0, 1], data, [{'id': 'x'}], [], 'k')
        s = p['spots']['x']
        self.assertEqual(s['wind']['speed'], [5.0, 5.0]); self.assertEqual(s['wind']['dir'], [0, 217])
        self.assertEqual(s['gust'], [None, 9.0]); self.assertEqual(s['temperature'], [10.0, None])
        self.assertEqual(s['cloud'], [None, 40.0]); self.assertEqual(s['pressure'], [None, 1015.0])
        self.assertEqual(p['model'], 'GFS'); self.assertIn('public domain', p['source'])


if __name__ == '__main__':
    unittest.main()


class Map(unittest.TestCase):
    def test_map_layers(self):
        import gzip, json, mapgrid
        crop = mapgrid.Crop([47.25, 47.0], [18.0, 18.25])
        run = dt.datetime(2026, 11, 22, 0, tzinfo=dt.timezone.utc)
        data = {0: {'u': ([0], 0, 0, [1, 2, 3, 4]), 'v': ([0], 0, 0, [0, 0, 0, 0]), 't2m': ([0], 0, 0, [273.15] * 4)},
                1: {'u': ([0], 0, 1, [1, 1, 1, 1]), 'v': ([0], 0, 1, [1, 1, 1, 1]), 'gust': ([0], 0, 1, [5, 5, 5, None]),
                    'tcc': ([0], 0, 1, [10, 20, 30, 40]), 'apcp': ([0], 0, 1, [1.0, 0, 0, 2.0])},
                2: {'apcp': ([0], 0, 2, [3.0, 0, 0, 2.0])}}
        blob, cat = gfs.map_pack(run, [0, 1, 2], data, crop)
        doc = lambda layer, minutes: json.loads(gzip.decompress(blob[cat['chunks'][layer][str(minutes)][0]:][:cat['chunks'][layer][str(minutes)][1]]))
        self.assertEqual(cat['model'], 'GFS'); self.assertEqual((cat['grid']['nx'], cat['grid']['ny']), (2, 2))
        self.assertEqual(doc('wind', 0)['values'][0], [1.0, 2.0, 3.0, 4.0])
        self.assertEqual(doc('gust', 60)['values'][0], [5.0, 5.0, 5.0, None])
        self.assertEqual(doc('rain', 60)['values'][0], [1.0, 0.0, 0.0, 2.0])
        self.assertEqual(doc('rain', 120)['values'][0], [2.0, 0.0, 0.0, 0.0])
        self.assertEqual(doc('temperature', 0)['values'][0], [0.0] * 4)


class Upper(unittest.TestCase):
    def test_850_hpa_wind_is_requested_besides_10_m(self):
        idx = "\n".join([
            "1:0:d=2026112200:UGRD:10 m above ground:3 hour fcst:",
            "2:100:d=2026112200:VGRD:10 m above ground:3 hour fcst:",
            "3:200:d=2026112200:UGRD:850 mb:3 hour fcst:",
            "4:300:d=2026112200:VGRD:850 mb:3 hour fcst:",
            "5:400:d=2026112200:UGRD:500 mb:3 hour fcst:",
            "6:500:d=2026112200:PRMSL:mean sea level:3 hour fcst:",
            "7:600:d=2026112200:TMP:2 m above ground:3 hour fcst:"])
        self.assertEqual(gfs.ranges(idx), [(0, 99), (100, 199), (200, 299), (300, 399), (500, 599), (600, None)])
