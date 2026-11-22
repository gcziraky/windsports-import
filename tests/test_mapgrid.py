import datetime as dt, gzip, json, sys, unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'tools'))
import mapgrid


class MapGridTest(unittest.TestCase):
    def test_crop_both_scan_directions(self):
        lats_s = [45.0 + j * 0.5 for j in range(10)]       # south to north (ICON, GeoSphere)
        lons = [15.0 + i * 0.5 for i in range(20)]
        flat = [j * 100 + i for j in range(10) for i in range(20)]
        c = mapgrid.Crop(lats_s, lons)
        self.assertEqual((c.lat, c.lon, c.dx, c.dy), (49.0, 16.0, 0.5, 0.5))
        self.assertEqual((c.ny, c.nx), (8, 15))
        self.assertEqual(c.take(flat, 20)[0], 8 * 100 + 2)   # north-west corner first
        lats_n = list(reversed(lats_s))                       # north to south (ECMWF)
        c2 = mapgrid.Crop(lats_n, [lo - 360 + 360 for lo in lons], stride=2)
        self.assertEqual(c2.lat, 49.0); self.assertEqual(c2.dx, 1.0)

    def test_pack_ranges(self):
        c = mapgrid.Crop([46, 47, 48], [16, 17, 18])
        p = mapgrid.MapPack('X', dt.datetime(2026, 11, 20, 6, tzinfo=dt.timezone.utc), c)
        p.add('wind', 60, [[1.04] * 8 + [None], [-2.0] * 9]); p.add('cloud', 60, [[55.4] * 9]); p.add('rain', 0, [[float('nan')] * 9])
        blob, cat = p.build()
        self.assertEqual(cat['run'], '20261120_0600'); self.assertEqual(cat['object'], 'X/20261120_0600.bin')
        self.assertNotIn('rain', cat['layers'])               # all-missing fields are dropped
        o, n = cat['chunks']['wind']['60']
        d = json.loads(gzip.decompress(blob[o:o + n]))
        self.assertEqual(d['validTime'], '2026-11-20T07:00:00.000Z'); self.assertEqual(d['values'][0][0], 1.0)
        self.assertEqual(d['lat'], 48); self.assertEqual(d['variables'], ['u10', 'v10'])
        o, n = cat['chunks']['cloud']['60']; self.assertEqual(json.loads(gzip.decompress(blob[o:o + n]))['values'][0][0], 55)


if __name__ == '__main__':
    unittest.main()
