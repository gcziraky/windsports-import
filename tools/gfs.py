"""NOAA/NCEP GFS (0.25°) -> spot forecast package in the same shape as tools/icon.py, stored in
KV under 'spots:GFS'. NOAA data are in the public domain (US Government work).

The fields are read from NOAA's open-data copy on AWS (noaa-gfs-bdp-pds): for every step the
.idx inventory gives the byte range of each needed field, and only those ranges are downloaded
(NOMADS refuses many cloud IP addresses). Hourly steps to 120 h, then 3-hourly to MAX_STEP.

Usage: python tools/gfs.py spots.json out.json [--run YYYYMMDDHH] [--max-step 240] [--skip-url URL ...]
"""
import argparse, datetime as dt, re, json, math, os, sys, threading, time, urllib.error, urllib.parse, urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from icon import Grid, r1, stored_runs
import mapgrid  # regular lat-lon grid helpers shared with the ICON importer

MODEL = 'GFS'
FILTER = 'https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl'
PROD = 'https://nomads.ncep.noaa.gov/pub/data/nccf/com/gfs/prod'
AWS = 'https://noaa-gfs-bdp-pds.s3.amazonaws.com'
# Spot area: the kite spots reach from Lake Como (9.3° E) to the Black Sea (28.6° E) and Ulcinj (41.9° N).
BOX = {'leftlon': 8, 'rightlon': 30, 'toplat': 51, 'bottomlat': 40.5}
FIELDS = [('UGRD', '10_m_above_ground'), ('VGRD', '10_m_above_ground'), ('GUST', 'surface'),
          ('TMP', '2_m_above_ground'), ('TCDC', 'entire_atmosphere'), ('APCP', 'surface'),
          ('PRMSL', 'mean_sea_level'), ('CAPE', 'surface')]
LAYERS = {'wind': ['u', 'v'], 'gust': ['gust'], 'temperature': ['t2m'], 'rain': ['apcp'], 'cloud': ['tcc'],
          'pressure': ['prmsl'], 'cape': ['cape']}
PACE = 0.0  # seconds between request starts (only needed for NOMADS)
UA = {'User-Agent': 'windsports.hu NOAA GFS reader'}


def steps(max_step):
    return [s for s in list(range(0, 121)) + list(range(123, 385, 3)) if s <= max_step]


def filter_url(run, step):
    q = {'dir': f"/gfs.{run.strftime('%Y%m%d')}/{run.strftime('%H')}/atmos",
         'file': f"gfs.t{run.strftime('%H')}z.pgrb2.0p25.f{step:03d}", 'subregion': ''}
    for var, lev in FIELDS:
        q['var_' + var] = 'on'; q['lev_' + lev] = 'on'
    q.update({k: str(v) for k, v in BOX.items()})
    return FILTER + '?' + urllib.parse.urlencode(q)


_lock, _last = threading.Lock(), [0.0]


def fetch(u, tries=5, method='GET', headers=None):
    err = None
    for attempt in range(tries):
        with _lock:
            wait = _last[0] + PACE - time.time()
            if wait > 0:
                time.sleep(wait)
            _last[0] = time.time()
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers={**UA, **(headers or {})}, method=method), timeout=90) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 404, b''
            err = e
        except Exception as e:
            err = e
        time.sleep(5 * (attempt + 1))
    raise err


def grib_url(run, step):
    return f"{AWS}/gfs.{run.strftime('%Y%m%d')}/{run.strftime('%H')}/atmos/gfs.t{run.strftime('%H')}z.pgrb2.0p25.f{step:03d}"


LEVELS = {'UGRD': {'10 m above ground', '850 mb'}, 'VGRD': {'10 m above ground', '850 mb'}, 'GUST': {'surface'},
          'TMP': {'2 m above ground'}, 'TCDC': {'entire atmosphere'}, 'APCP': {'surface'}, 'PRMSL': {'mean sea level'},
          'CAPE': {'surface'}}


def ranges(idx_text):
    """.idx inventory -> [(start, end_inclusive_or_None)] of the needed fields. For APCP the
    accumulation with the earliest start is taken (the run-total one when the file has both)."""
    rows = [l.split(':') for l in idx_text.strip().splitlines() if l.count(':') >= 6]
    out, apcp = [], None
    for k, f in enumerate(rows):
        var, lev, desc = f[3], f[4], f[5]
        if lev not in LEVELS.get(var, ()):
            continue
        start = int(f[1]); end = int(rows[k + 1][1]) - 1 if k + 1 < len(rows) else None
        if var == 'APCP':
            m = re.match(r'(\d+)-\d+ hour acc', desc)
            first = int(m.group(1)) if m else 10 ** 6
            if apcp is None or first < apcp[0]:
                apcp = (first, start, end)
            continue
        if (var, lev) in [v for v, _ in out]:
            continue
        out.append(((var, lev), (start, end)))
    rng = [r for _, r in out]
    if apcp:
        rng.append(apcp[1:])
    return rng


def latest_run(max_step, now=None):
    """Newest run whose last needed step is published."""
    now = now or dt.datetime.now(dt.timezone.utc)
    run = now.replace(minute=0, second=0, microsecond=0)
    run -= dt.timedelta(hours=run.hour % 6)
    last = steps(max_step)[-1]
    for _ in range(6):
        if fetch(grib_url(run, last) + '.idx', tries=2)[0] == 200:
            return run
        run -= dt.timedelta(hours=6)
    raise SystemExit(MODEL + ': nincs teljes futás.')


KEYS = {('10u', 'UGRD'): 'u', ('10v', 'VGRD'): 'v', ('u', 'UGRD'): 'u850', ('v', 'VGRD'): 'v850', ('gust', 'GUST'): 'gust', ('2t', 'TMP'): 't2m',
        ('tcc', 'TCDC'): 'tcc', ('tp', 'APCP'): 'apcp', ('prmsl', 'PRMSL'): 'prmsl', ('cape', 'CAPE'): 'cape'}


def name_of(short):
    for (s, _), n in KEYS.items():
        if s == short:
            return n
    return None


def decode(body, spots, want_map=False):
    """One GRIB2 byte string (several messages) -> {name: (values per spot, startStep, endStep, map values or None)}."""
    import eccodes  # only needed in the importer job, not in the unit tests
    out, pos = {}, 0
    while pos < len(body):
        start = body.find(b'GRIB', pos)
        if start < 0:
            break
        length = int.from_bytes(body[start + 8:start + 16], 'big')
        h = eccodes.codes_new_from_message(body[start:start + length])
        pos = start + length
        try:
            name = name_of(eccodes.codes_get(h, 'shortName'))
            if not name:
                continue
            grid, missing, vals = Grid(h, eccodes), eccodes.codes_get(h, 'missingValue'), eccodes.codes_get_values(h)
            row = []
            for s in spots:
                acc = wsum = 0.0
                for k, w in grid.weights(s['lat'], s['lon']):
                    v = float(vals[k])
                    if v != missing and math.isfinite(v):
                        acc += v * w; wsum += w
                row.append(acc / wsum if wsum > 0.5 else None)
            mapvals = None
            if want_map:
                crops = grid.crop(1)
                mapvals = mapgrid.take_regions(crops, vals, grid.ni, lambda xs: [None if v == missing else float(v) for v in xs])
                CROP[0] = crops
            eccodes.codes_set(h, 'stepUnits', 'h')
            out[name] = (row, int(eccodes.codes_get(h, 'startStep')), int(eccodes.codes_get(h, 'endStep')), mapvals)
        finally:
            eccodes.codes_release(h)
    return out


CROP = [None]  # map windows of the global grid, region -> Crop (the same for every message)


def map_pack(run, step_list, data, crop, region='hu'):
    """data[step][name] -> (spot values, start, end, map values of one region); same layers and units as the other models."""
    pack = mapgrid.MapPack(MODEL, run, crop, region)
    m = lambda st, name: (data.get(st, {}).get(name) or (None, 0, 0, None))[3]
    for st in step_list:
        minutes = st * 60
        if m(st, 'u') and m(st, 'v'):
            pack.add('wind', minutes, [m(st, 'u'), m(st, 'v')])
        if st and m(st, 'gust'):
            pack.add('gust', minutes, [m(st, 'gust')])
        if m(st, 't2m'):
            pack.add('temperature', minutes, [[None if x is None else x - 273.15 for x in m(st, 't2m')]])
        if st and m(st, 'tcc'):
            pack.add('cloud', minutes, [m(st, 'tcc')])
        if m(st, 'prmsl'):
            pack.add('pressure', minutes, [[None if x is None else x / 100 for x in m(st, 'prmsl')]])
        if m(st, 'u850') and m(st, 'v850'):
            pack.add('wind850', minutes, [m(st, 'u850'), m(st, 'v850')])
    # Rain: the same bucket logic as for the spots, point by point.
    n = crop.nx * crop.ny
    per_point = []
    for i in range(n):
        series = []
        for st in step_list:
            item = data.get(st, {}).get('apcp')
            series.append(None if item is None or item[3] is None else (item[1], item[2], item[3][i]))
        per_point.append(rain_rates(series, step_list))
    for k, st in enumerate(step_list):
        if k:
            pack.add('rain', st * 60, [[per_point[i][k] for i in range(n)]])
    return pack.build()


def rain_rates(series, step_list):
    """APCP is accumulated within 6-hour buckets ((start, end, total) per step) -> mm/h of each period."""
    rates, prev_end, prev_acc = [], None, None
    for k, item in enumerate(series):
        if k == 0:
            rates.append(0.0); prev_end, prev_acc = step_list[0], None; continue
        if item is None:
            rates.append(None); prev_end, prev_acc = step_list[k], None; continue
        start, end, total = item
        if total is None:
            rates.append(None); prev_end, prev_acc = end, None; continue
        if prev_acc is not None and prev_acc[0] == start:
            amount = total - prev_acc[1]
        elif start == prev_end:
            amount = total
        else:  # the previous value of this bucket is missing
            rates.append(None); prev_end, prev_acc = end, (start, total); continue
        rates.append(r1(max(0.0, amount / max(1, end - prev_end))))
        prev_end, prev_acc = end, (start, total)
    return rates


def package(run, step_list, data, spots, failures, spots_key):
    """data[step][name] -> (values per spot, startStep, endStep)."""
    val = lambda step, name, n: (data.get(step, {}).get(name) or ([None] * len(spots), 0, 0))[0][n]
    result = {}
    for n, s in enumerate(spots):
        speed, direction = [], []
        for st in step_list:
            u, v = val(st, 'u', n), val(st, 'v', n)
            if u is None or v is None:
                speed.append(None); direction.append(None)
            else:
                speed.append(r1(math.hypot(u, v)))
                direction.append(round((270 - math.degrees(math.atan2(v, u)) + 360) % 360) % 360)
        apcp = []
        for st in step_list:
            item = data.get(st, {}).get('apcp')
            apcp.append(None if item is None else (item[1], item[2], item[0][n]))
        series = lambda name: [val(st, name, n) for st in step_list]
        result[s['id']] = {
            'wind': {'speed': speed, 'dir': direction},
            'gust': [None if x is None else r1(max(0.0, x)) for x in series('gust')],
            'temperature': [None if x is None else r1(x - 273.15) for x in series('t2m')],
            'rain': rain_rates(apcp, step_list),
            'cloud': [None if x is None or k == 0 else r1(max(0.0, min(100.0, x))) for k, x in enumerate(series('tcc'))],
            'pressure': [None if x is None else r1(x / 100) for x in series('prmsl')],
            'cape': [None if x is None else round(max(0.0, x)) for x in series('cape')],
        }
    return {
        'model': MODEL, 'run': run.strftime('%Y%m%d%H'), 'runTime': run.strftime('%Y-%m-%dT%H:%M:%SZ'),
        'spotsKey': spots_key, 'generatedAt': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.000Z'),
        'rainKind': 'hourly',
        'units': {'wind': 'm/s', 'gust': 'm/s', 'temperature': '°C', 'cloud': '%', 'rain': 'mm/h', 'pressure': 'hPa', 'cape': 'J/kg'},
        'layers': {k: {'times': [s * 60 for s in step_list], 'variables': v} for k, v in LAYERS.items()},
        'spots': result, 'files': len(step_list), 'failures': failures,
        'source': 'NOAA/NCEP Global Forecast System (GFS), public domain',
    }


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('spots'); ap.add_argument('out')
    ap.add_argument('--run'); ap.add_argument('--max-step', type=int, default=240)
    ap.add_argument('--skip-url', action='append', default=[])
    ap.add_argument('--map', help='write the map layers to <MAP>.bin / <MAP>.json')
    a = ap.parse_args(argv)
    meta = json.load(open(a.spots, encoding='utf-8'))
    run = (dt.datetime.strptime(a.run, '%Y%m%d%H').replace(tzinfo=dt.timezone.utc) if a.run else latest_run(a.max_step))
    rid = run.strftime('%Y%m%d%H')
    if a.skip_url and all(r == rid for r in stored_runs(a.skip_url)):
        print(MODEL, rid, 'már tárolva.'); return 0
    spots = [s for s in meta['spots'] if BOX['bottomlat'] + 0.5 <= s['lat'] <= BOX['toplat'] - 0.5 and BOX['leftlon'] + 0.5 <= s['lon'] <= BOX['rightlon'] - 0.5]
    step_list, data, failures, t0 = steps(a.max_step), {}, [], time.time()
    import concurrent.futures as cf

    def job(step):
        st, idx = fetch(grib_url(run, step) + '.idx')
        if st != 200:
            raise RuntimeError(f'{step}h idx: HTTP {st}')
        body = b''
        for lo, hi in ranges(idx.decode('utf-8', 'replace')):
            st, part = fetch(grib_url(run, step), headers={'Range': f'bytes={lo}-{"" if hi is None else hi}'})
            if st not in (200, 206) or not part.startswith(b'GRIB'):
                raise RuntimeError(f'{step}h: HTTP {st}')
            body += part
        return step, decode(body, spots, want_map=bool(a.map))

    with cf.ThreadPoolExecutor(8) as pool:
        for f in cf.as_completed([pool.submit(job, s) for s in step_list]):
            try:
                step, fields = f.result()
                data[step] = fields
            except Exception as e:
                failures.append(str(e)[:120])
    if len(data) < len(step_list) * 0.9:
        raise SystemExit(f'Túl sok hiányzó lépés: {len(step_list) - len(data)} / {len(step_list)}; {failures[:5]}')
    pack = package(run, step_list, data, spots, failures, meta['spotsKey'])
    json.dump(pack, open(a.out, 'w', encoding='utf-8'), separators=(',', ':'), ensure_ascii=False)
    if a.map and CROP[0] is not None:
        for region, crop in CROP[0].items():
            blob, cat = map_pack(run, step_list, mapgrid.project(data, region), crop, region)
            mapgrid.write(mapgrid.region_path(a.map, region), blob, cat)
            print('térkép', region + ':', crop.nx, '×', crop.ny, 'pont,', len(blob), 'byte')
    s0 = spots[0]['id']
    print(MODEL, rid, len(step_list), 'lépés,', len(spots), 'spot, hibák:', len(failures), failures[:3], '·', round(time.time() - t0), 's')
    print('minta', s0, pack['spots'][s0]['wind']['speed'][:8], pack['spots'][s0]['gust'][:8], pack['spots'][s0]['rain'][:8])
    return 0


if __name__ == '__main__':
    sys.exit(main())
