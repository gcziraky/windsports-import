"""DWD ICON-D2 (2.2 km) and ICON-EU (~7 km) open data (CC BY 4.0) -> spot forecast package in
the same shape as src/forecast.mjs extractSpotForecast(), stored in KV under 'spots:ICON-D2' /
'spots:ICON-EU'.

Every variable and time step is its own GRIB2 file on the regular lat-lon grid. Since
2026-12-03 DWD publishes them under weather/nwp/v1/m/<model>/p/<VAR>/r/<run ISO>/s/PT<step>H00M.grib2
(uncompressed); the old icon-d2/grib/... tree with bzip2 files is gone. Spots outside the model area (with a safety margin, the edge of a limited-area
model is a relaxation zone) are left out of the package.

Usage: python tools/icon.py ICON-D2 spots.json out.json [--run YYYYMMDDHH] [--skip-url URL ...]
"""
import argparse, bz2, threading, concurrent.futures as cf, datetime as dt, json, math, os, sys, time, urllib.error, urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mapgrid

BASE = 'https://opendata.dwd.de/weather/nwp/v1/m'
VARS = ['u_10m', 'v_10m', 'vmax_10m', 't_2m', 'td_2m', 'tot_prec', 'clct', 'pmsl', 'cape_ml']
LAYERS = {'wind': ['u_10m', 'v_10m'], 'gust': ['vmax_10m'], 'temperature': ['t_2m'], 'rain': ['tot_prec'],
          'cloud': ['clct'], 'pressure': ['pmsl'], 'dewpoint': ['td_2m'], 'cape': ['cape_ml']}
MODELS = {
    'ICON-D2': {'dir': 'icon-d2', 'runs': range(0, 24, 3), 'steps': list(range(0, 49))},
    'ICON-EU': {'dir': 'icon-eu', 'runs': range(0, 24, 6), 'steps': list(range(0, 79)) + list(range(81, 121, 3))},
}
MAP_VARS = {'u_10m', 'v_10m', 'vmax_10m', 't_2m', 'tot_prec', 'clct', 'pmsl'}
MAP_STRIDE = {'ICON-D2': 2, 'ICON-EU': 1}  # ICON-D2 map at 0.04° (~4 km), ICON-EU at its native 0.0625°
WIDE_STRIDE = {'ICON-D2': 3, 'ICON-EU': 1}  # wide map (spots abroad): ICON-D2 at 0.06°, ICON-EU native
MARGIN = 0.3  # degrees kept away from the edge of a limited-area grid
DATA_MARGIN = 0.12  # ~9 km (4 ICON-D2 grid cells) of data required around a spot
UA = {'User-Agent': 'windsports.hu DWD ICON open-data reader'}


def url(model, run, step, var):
    m = MODELS[model]
    return f"{BASE}/{m['dir']}/p/{var.upper()}/r/{run.strftime('%Y-%m-%dT%H')}%3A00/s/PT{step:03d}H00M.grib2"


def fetch(u, tries=4, method='GET'):
    err = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA, method=method), timeout=90) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 404, b''
            err = e
        except Exception as e:
            err = e
        time.sleep(2 * (attempt + 1))
    raise err


def latest_run(model, now=None):
    """Newest run whose last step is published for every variable (DWD uploads file by file)."""
    m = MODELS[model]
    now = now or dt.datetime.now(dt.timezone.utc)
    run = now.replace(minute=0, second=0, microsecond=0)
    while run.hour not in m['runs']:
        run -= dt.timedelta(hours=1)
    tried = []
    for _ in range(6):
        status = {v: fetch(url(model, run, m['steps'][-1], v), method='HEAD')[0] for v in VARS}
        if all(code == 200 for code in status.values()):
            return run
        tried.append((run, {v: c for v, c in status.items() if c != 200}))
        run -= dt.timedelta(hours=m['runs'].step)
    # Which file is missing tells whether DWD is late, dropped a variable or renamed its files.
    for r, missing in tried:
        print(model, r.strftime('%Y%m%d%H'), 'hiányzik:', missing, url(model, r, m['steps'][-1], next(iter(missing), VARS[0])), flush=True)
    raise SystemExit(model + ': nincs teljes futás.')


class Grid:
    """Regular lat-lon grid of one GRIB message; either scanning direction."""

    @classmethod
    def regular(cls, south, west, nj, ni, step):
        self = cls.__new__(cls)
        self.ni, self.nj, self.di, self.dj = ni, nj, step, step
        self.lat0, self.lon0 = south, west
        self.lat1, self.lon1 = south + (nj - 1) * step, west + (ni - 1) * step
        self.south_north = True
        return self

    def __init__(self, h, eccodes):
        g = lambda k: eccodes.codes_get(h, k)
        self.ni, self.nj = g('Ni'), g('Nj')
        self.lat0, self.lon0 = g('latitudeOfFirstGridPointInDegrees'), g('longitudeOfFirstGridPointInDegrees')
        self.lat1, self.lon1 = g('latitudeOfLastGridPointInDegrees'), g('longitudeOfLastGridPointInDegrees')
        self.di, self.dj = g('iDirectionIncrementInDegrees'), g('jDirectionIncrementInDegrees')
        self.south_north = g('jScansPositively') == 1

    def crop(self, stride, wide_stride=1):
        """Crops for the Hungarian and the wide map area (region -> mapgrid.Crop)."""
        lats = [self.lat0 + (j if self.south_north else -j) * self.dj for j in range(self.nj)]
        return mapgrid.region_crops(lats, [self.lon0 + i * self.di for i in range(self.ni)], stride, wide_stride)

    def inside(self, lat, lon, margin=0.0):
        lo, hi = sorted((self.lat0, self.lat1))
        west, east = self.lon0, self.lon1 if self.lon1 >= self.lon0 else self.lon1 + 360
        lon = lon if lon >= west else lon + 360
        return lo + margin <= lat <= hi - margin and west + margin <= lon <= east - margin

    def weights(self, lat, lon):
        y = (lat - self.lat0) / self.dj if self.south_north else (self.lat0 - lat) / self.dj
        x = ((lon - self.lon0) % 360) / self.di
        j, i = int(math.floor(y)), int(math.floor(x))
        fy, fx = y - j, x - i
        out = []
        for dj, di, w in ((0, 0, (1 - fy) * (1 - fx)), (0, 1, (1 - fy) * fx), (1, 0, fy * (1 - fx)), (1, 1, fy * fx)):
            jj, ii = min(max(j + dj, 0), self.nj - 1), min(max(i + di, 0), self.ni - 1)
            out.append((jj * self.ni + ii, w))
        return out


# Since 2026-12 DWD publishes ICON on the native icosahedral grid only. The cells are resampled
# onto a virtual regular lat-lon grid around the map areas (inverse-distance mean of the 3 nearest
# cells; points farther than ~1.5 cells from any cell, i.e. outside the model area, stay missing),
# so the spot and map code below works on a regular grid exactly as before.
REGRID = {'ICON-D2': 0.02, 'ICON-EU': 0.0625}   # virtual grid step (≈ native resolution), degrees
NATIVE_KM = {'ICON-D2': 2.2, 'ICON-EU': 6.5}
REGRID_BOX = {'south': 40.0, 'north': 52.0, 'west': 7.5, 'east': 30.5}  # wide map area + margin
_remap, _remap_lock, CURRENT = None, threading.Lock(), {}


class Remap:
    def __init__(self, clat, clon, model):
        import numpy as np
        from scipy.spatial import cKDTree
        clat, clon = np.asarray(clat, float), np.asarray(clon, float)
        if np.nanmax(np.abs(clat)) < 1.6:  # radians
            clat, clon = np.degrees(clat), np.degrees(clon)
        xyz = lambda la, lo: np.stack([np.cos(np.radians(la)) * np.cos(np.radians(lo)),
                                       np.cos(np.radians(la)) * np.sin(np.radians(lo)), np.sin(np.radians(la))], -1)
        step, b = REGRID[model], REGRID_BOX
        nj, ni = int(round((b['north'] - b['south']) / step)) + 1, int(round((b['east'] - b['west']) / step)) + 1
        self.grid = Grid.regular(b['south'], b['west'], nj, ni, step)
        la = b['south'] + np.arange(nj) * step
        lo = b['west'] + np.arange(ni) * step
        LA, LO = np.meshgrid(la, lo, indexing='ij')
        dist, self.idx = cKDTree(xyz(clat, clon)).query(xyz(LA.ravel(), LO.ravel()), k=3)
        km = dist * 6371.0
        w = 1.0 / np.maximum(km, 0.05)
        self.w = w / w.sum(1, keepdims=True)
        self.outside = km[:, 0] > 1.5 * NATIVE_KM[model]
        self.ncells = len(clat)

    def apply(self, vals, missing):
        import numpy as np
        v = np.asarray(vals, float)
        if len(v) != self.ncells:
            raise ValueError(f'cellaszám eltér: {len(v)} ≠ {self.ncells}')
        v = np.where((v == missing) | ~np.isfinite(v), np.nan, v)
        out = (v[self.idx] * self.w).sum(1)
        out[self.outside] = np.nan
        return out


def remap_for(model, run):
    """Cell coordinates (CLAT/CLON) of the run, fetched once per process."""
    global _remap
    with _remap_lock:
        if _remap is None:
            import eccodes
            coords = []
            for var in ('clat', 'clon'):
                st, body = fetch(url(model, run, 0, var))
                if st != 200:
                    raise SystemExit(f'{model}: hiányzik a {var.upper()} cellakoordináta-fájl.')
                h = eccodes.codes_new_from_message(body)
                try:
                    coords.append(eccodes.codes_get_values(h))
                finally:
                    eccodes.codes_release(h)
            _remap = Remap(coords[0], coords[1], model)
            print(model, 'natív rács:', _remap.ncells, 'cella →', _remap.grid.nj, '×', _remap.grid.ni, 'pont', flush=True)
        return _remap


def decode(compressed, spots, crop=None):
    import eccodes  # only needed in the importer job, not in the unit tests
    h = eccodes.codes_new_from_message(bz2.decompress(compressed) if compressed[:3] == b'BZh' else compressed)
    try:
        grid_type, missing, vals = eccodes.codes_get(h, 'gridType'), eccodes.codes_get(h, 'missingValue'), eccodes.codes_get_values(h)
        grid = Grid(h, eccodes) if grid_type == 'regular_ll' else None
    finally:
        eccodes.codes_release(h)
    if grid is None:
        if grid_type != 'unstructured_grid':
            raise ValueError('ismeretlen rács: ' + grid_type)
        r = remap_for(CURRENT['model'], CURRENT['run'])
        grid, vals = r.grid, r.apply(vals, missing)
    out = []
    for s in spots:
        acc = wsum = 0.0
        for k, w in grid.weights(s['lat'], s['lon']):
            v = float(vals[k])
            if v != missing and math.isfinite(v):
                acc += v * w
                wsum += w
        out.append(acc / wsum if wsum > 0.5 else None)
    if crop:
        return grid, out, mapgrid.take_regions(crop, vals, grid.ni, lambda xs: [None if v == missing or v != v else float(v) for v in xs])
    return grid, out


def r1(v):
    return None if v is None or not math.isfinite(v) else round(v, 1) + 0


def package(model, run, step_list, data, spots, failures, spots_key):
    """data[var][step] -> list of values in spot order (spots already filtered to the model area)."""
    series = lambda var, n: [(data.get(var, {}).get(s) or [None] * len(spots))[n] for s in step_list]
    result = {}
    for n, s in enumerate(spots):
        speed, direction = [], []
        for x, y in zip(series('u_10m', n), series('v_10m', n)):
            if x is None or y is None:
                speed.append(None); direction.append(None)
            else:
                speed.append(r1(math.hypot(x, y)))
                direction.append(round((270 - math.degrees(math.atan2(y, x)) + 360) % 360) % 360)
        # tot_prec is accumulated from the run start (mm): mean rate of each period (mm/h).
        tp, rain = series('tot_prec', n), []
        for k, total in enumerate(tp):
            prev = tp[k - 1] if k else None
            if k == 0:
                rain.append(0.0)
            elif total is None or prev is None:
                rain.append(None)
            else:
                rain.append(r1(max(0.0, (total - prev) / (step_list[k] - step_list[k - 1]))))
        kelvin = lambda var: [None if x is None else r1(x - 273.15) for x in series(var, n)]
        result[s['id']] = {
            'wind': {'speed': speed, 'dir': direction},
            'gust': [None if x is None or k == 0 else r1(max(0.0, x)) for k, x in enumerate(series('vmax_10m', n))],
            'temperature': kelvin('t_2m'), 'dewpoint': kelvin('td_2m'), 'rain': rain,
            'cloud': [None if x is None else r1(max(0, min(100, x))) for x in series('clct', n)],
            'pressure': [None if x is None else r1(x / 100) for x in series('pmsl', n)],
            'cape': [None if x is None else round(max(0.0, x)) for x in series('cape_ml', n)],
        }
    return {
        'model': model, 'run': run.strftime('%Y%m%d%H'), 'runTime': run.strftime('%Y-%m-%dT%H:%M:%SZ'),
        'spotsKey': spots_key, 'generatedAt': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.000Z'),
        'rainKind': 'hourly',
        'units': {'wind': 'm/s', 'gust': 'm/s', 'temperature': '°C', 'dewpoint': '°C', 'cloud': '%', 'rain': 'mm/h',
                  'pressure': 'hPa', 'cape': 'J/kg'},
        'layers': {k: {'times': [s * 60 for s in step_list], 'variables': v} for k, v in LAYERS.items()},
        'spots': result, 'files': len(step_list) * len(VARS), 'failures': failures,
        'source': 'Deutscher Wetterdienst (DWD) ' + model + ' open data, CC BY 4.0',
    }


def map_pack(model, run, step_list, maps, crop, region='hu'):
    pack = mapgrid.MapPack(model, run, crop, region)
    for k, step in enumerate(step_list):
        minutes, g = step * 60, lambda v: maps[v].get(step)
        if g('u_10m') and g('v_10m'):
            pack.add('wind', minutes, [g('u_10m'), g('v_10m')])
        if step and g('vmax_10m'):
            pack.add('gust', minutes, [g('vmax_10m')])
        if g('t_2m'):
            pack.add('temperature', minutes, [[None if v is None else v - 273.15 for v in g('t_2m')]])
        if g('clct'):
            pack.add('cloud', minutes, [g('clct')])
        if g('pmsl'):
            pack.add('pressure', minutes, [[None if v is None else v / 100 for v in g('pmsl')]])
        prev = maps['tot_prec'].get(step_list[k - 1]) if k else None
        if prev and g('tot_prec'):
            hours = step - step_list[k - 1]
            pack.add('rain', minutes, [[None if a is None or b is None else max(0.0, (a - b) / hours) for a, b in zip(g('tot_prec'), prev)]])
    return pack.build()


def stored_runs(urls):
    runs = []
    for u in urls:
        try:
            status, body = fetch(u, tries=2)
            runs.append(json.loads(body).get('run') if status == 200 else None)
        except Exception:
            runs.append(None)
    return runs


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('model', choices=sorted(MODELS)); ap.add_argument('spots'); ap.add_argument('out')
    ap.add_argument('--run')
    ap.add_argument('--map', help='write the map layers to <MAP>.bin / <MAP>.json')
    ap.add_argument('--skip-url', action='append', default=[],
                    help='overview API of a target site; nothing is done when every target already has the run')
    a = ap.parse_args(argv)
    meta = json.load(open(a.spots, encoding='utf-8'))
    run = (dt.datetime.strptime(a.run, '%Y%m%d%H').replace(tzinfo=dt.timezone.utc) if a.run else latest_run(a.model))
    rid = run.strftime('%Y%m%d%H')
    if a.skip_url and all(r == rid for r in stored_runs(a.skip_url)):
        print(a.model, rid, 'már tárolva.'); return 0
    step_list, spots = MODELS[a.model]['steps'], meta['spots']
    CURRENT.update(model=a.model, run=run)
    # The grid comes from the first file; spots outside the model area are dropped.
    status, first = fetch(url(a.model, run, step_list[0], 'u_10m'))
    if status != 200:
        raise SystemExit('Hiányzó első fájl.')
    grid, _ = decode(first, spots)
    inside = [s for s in spots if grid.inside(s['lat'], s['lon'], MARGIN)]
    # The regular lat-lon files are larger than the model area itself (ICON-D2 has data only
    # to ~18.1-18.5°E): keep a spot only if the field has data around it, DATA_MARGIN degrees
    # away in every direction (the edge of a limited-area model is a relaxation zone).
    probe = [{'lat': s['lat'] + dy, 'lon': s['lon'] + dx} for s in inside
             for dy, dx in ((0, 0), (DATA_MARGIN, 0), (-DATA_MARGIN, 0), (0, DATA_MARGIN), (0, -DATA_MARGIN))]
    _, probed = decode(first, probe)
    inside = [s for k, s in enumerate(inside) if all(v is not None for v in probed[k * 5:k * 5 + 5])]
    print(a.model, rid, 'rács', grid.lat0, grid.lon0, '→', grid.lat1, grid.lon1, '·', len(inside), '/', len(spots), 'spot')
    data, maps, failures = {v: {} for v in VARS}, {v: {} for v in MAP_VARS}, []
    crop = grid.crop(MAP_STRIDE[a.model], WIDE_STRIDE[a.model])

    def job(var, step):
        st, body = fetch(url(a.model, run, step, var))
        if st != 200:
            return var, step, None
        if var in MAP_VARS:
            _, values, maps[var][step] = decode(body, inside, crop)
            return var, step, values
        return var, step, decode(body, inside)[1]

    with cf.ThreadPoolExecutor(8) as pool:
        futs = [pool.submit(job, v, s) for v in VARS for s in step_list]
        for f in cf.as_completed(futs):
            try:
                var, step, values = f.result()
                if values is None:
                    if not (var in ('vmax_10m', 'tot_prec') and step == 0):
                        failures.append(f'{step}h:{var}')
                else:
                    data[var][step] = values
            except Exception as e:
                failures.append(str(e)[:120])
    pack = package(a.model, run, step_list, data, inside, failures, meta['spotsKey'])
    json.dump(pack, open(a.out, 'w', encoding='utf-8'), separators=(',', ':'), ensure_ascii=False)
    for sid in ('balatonszeplak', 'tatai-to', 'premantura'):  # sanity line in the job log
        sp = pack['spots'].get(sid)
        if sp:
            print('minta', sid, 'szél', sp['wind']['speed'][:7], 'irány', sp['wind']['dir'][:7], 'T', (sp.get('temperature') or sp.get('temp') or [])[:4], flush=True)
    if a.map:
        for region, c in crop.items():
            blob, cat = map_pack(a.model, run, step_list, mapgrid.project(maps, region), c, region)
            mapgrid.write(mapgrid.region_path(a.map, region), blob, cat)
            print('térkép', region + ':', c.nx, '×', c.ny, 'pont,', len(blob), 'byte')
    print(a.model, rid, len(step_list), 'lépés, hibák:', len(failures), failures[:5])
    return 0


if __name__ == '__main__':
    sys.exit(main())
