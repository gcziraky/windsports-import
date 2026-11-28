import datetime as dt, sys, unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'tools'))
import mapgrid


class RegionTest(unittest.TestCase):
    def test_crops_values_and_packs_per_region(self):
        lats = [52.0 - j * 0.5 for j in range(27)]  # 52 .. 39 N
        lons = [6.0 + i * 0.5 for i in range(50)]   # 6 .. 30.5 E
        crops = mapgrid.region_crops(lats, lons, 1, 2)
        self.assertEqual(set(crops), {'hu', 'wide'})
        hu, wide = crops['hu'], crops['wide']
        self.assertEqual((hu.lat, hu.lon), (49.0, 16.0))
        self.assertEqual((wide.lat, wide.lon, wide.dx), (51.0, 8.0, 1.0))
        flat = [j * 100 + i for j in range(len(lats)) for i in range(len(lons))]
        r = mapgrid.take_regions(crops, flat, len(lons))
        self.assertIsInstance(r, mapgrid.Regional)
        self.assertEqual(len(r[0]), hu.nx * hu.ny); self.assertEqual(len(r[1]), wide.nx * wide.ny)
        data = {6: {'u': (['spot'], 0, 6, r)}}
        self.assertEqual(mapgrid.project(data, 'wide')[6]['u'][3], r[1])
        self.assertEqual(mapgrid.project(data, 'hu')[6]['u'][0], ['spot'])
        run = dt.datetime(2026, 11, 28, 0, tzinfo=dt.timezone.utc)
        pack = mapgrid.MapPack('GFS', run, wide, 'wide')
        pack.add('wind', 0, [r[1], r[1]])
        _, cat = pack.build()
        self.assertEqual(cat['object'], 'GFS@wide/20261128_0000.bin'); self.assertEqual(cat['region'], 'wide')
        self.assertEqual(mapgrid.MapPack('GFS', run, hu).build()[1]['object'], 'GFS/20261128_0000.bin')
        self.assertEqual(mapgrid.region_path('out/GFS.map', 'wide'), 'out/GFS-wide.map')
        self.assertEqual(mapgrid.region_path('out/GFS.map', 'hu'), 'out/GFS.map')

    def test_grid_outside_the_wide_area_gives_only_the_hungarian_crop(self):
        crops = mapgrid.region_crops([49.0, 48.0, 47.0, 46.0], [16.0, 17.0, 18.0])
        self.assertIn('wide', crops)  # inside the wide box too
        with self.assertRaises(ValueError):
            mapgrid.region_crops([60.0, 59.0], [0.0, 1.0])  # not even the Hungarian area


if __name__ == '__main__':
    unittest.main()
