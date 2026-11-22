"""NOAA/NCEP GFS (0.25°) -> spot forecast package in the same shape as tools/icon.py, stored in
KV under 'spots:GFS'. NOAA data are in the public domain (US Government work).

The NOMADS grib filter cuts each forecast step down to the needed fields over a small box
around Hungary, so every request returns a few kilobytes. Hourly steps to 120 h, then 3-hourly
to MAX_STEP. NOMADS blocks clients that send too many requests, so requests are paced.

Usage: python tools/gfs.py spots.json out.json [--run YYYYMMDDHH] [--max-step 240] [--skip-url URL ...]
"""
import argparse, datetime as dt, json, math, os, sys, threading, time, urllib.error, urllib.parse, urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from icon import Grid, r1, stored_runs  # regular lat-lon grid helpers shared with the ICON importer

MODEL = 'GFS'
FILTER = 'https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl'
PROD = 'https://nomads.ncep.noaa.gov/pub/data/nccf/com/gfs/prod'
BOX = {'leftlon': 13, 'rightlon': 25, 'toplat': 51, 'bottomlat': 44}
FIELDS = [('UGRD', '10_m_above_ground'), ('VGRD', '10_m_above_ground'), ('GUST', 'surface'),
          ('TMP', '2_m_above_ground'), ('TCDC', 'entire_atmosphere'), ('APCP', 'surface'),
          ('PRMSL', 'mean_sea_level'), ('CAPE', 'surface')]
LAYERS = {'wind': ['u', 'v'], 'gust': ['gust'], 'temperature': ['t2m'], 'rain': ['apcp'], 'cloud': ['tcc'],
          'pressure': ['prmsl'], 'cape': ['cape']}
PACE = 0.7  # seconds between request starts (NOMADS allows ~120 requests a minute)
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


def fetch(u, tries=5, method='GET'):
    err = None
    for attempt in range(tries):
        with _lock:
            wait = _last[0] + PACE - time.time()
            if wait > 0:
                time.sleep(wait)
            _last[0] = time.time()
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA, method=method), timeout=90) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 404, b''
            err = e
        except Exception as e:
            err = e
        time.sleep(5 * (attempt + 1))
    raise err


def latest_run(max_step, now=None):
    """Newest run whose last needed step is published."""
    now = now or dt.datetime.now(dt.timezone.utc)
    run = now.replace(minute=0, second=0, microsecond=0)
    run -= dt.timedelta(hours=run.hour % 6)
    last = steps(max_step)[-1]
    for _ in range(6):
        u = f"{PROD}/gfs.{run.strftime('%Y%m%d')}/{run.strftime('%H')}/atmos/gfs.t{run.strftime('%H')}z.pgrb2.0p25.f{last:03d}.idx"
        if fetch(u, tries=2, method='HEAD')[0] == 200:
            return run
        run -= dt.timedelta(hours=6)
    raise SystemExit(MODEL + ': nincs teljes futás.')


KEYS = {('10u', 'UGRD'): 'u', ('10v', 'VGRD'): 'v', ('gust', 'GUST'): 'gust', ('2t', 'TMP'): 't2m',
        ('tcc', 'TCDC'): 'tcc', ('tp', 'APCP'): 'apcp', ('prmsl', 'PRMSL'): 'prmsl', ('cape', 'CAPE'): 'cape'}


def name_of(short):
    for (s, _), n in KEYS.items():
        if s == short:
            return n
    return None


def decode(body, spots):
    """One filtered GRIB2 file (several messages) -> {name: (values per spot, startStep, endStep)}."""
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
            eccodes.codes_set(h, 'stepUnits', 'h')
            out[name] = (row, int(eccodes.codes_get(h, 'startStep')), int(eccodes.codes_get(h, 'endStep')))
        finally:
            eccodes.codes_release(h)
    return out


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
        st, body = fetch(filter_url(run, step))
        if st != 200 or not body.startswith(b'GRIB'):
            raise RuntimeError(f'{step}h: HTTP {st}')
        return step, decode(body, spots)

    with cf.ThreadPoolExecutor(3) as pool:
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
    s0 = spots[0]['id']
    print(MODEL, rid, len(step_list), 'lépés,', len(spots), 'spot, hibák:', len(failures), failures[:3], '·', round(time.time() - t0), 's')
    print('minta', s0, pack['spots'][s0]['wind']['speed'][:8], pack['spots'][s0]['gust'][:8], pack['spots'][s0]['rain'][:8])
    return 0


if __name__ == '__main__':
    sys.exit(main())
