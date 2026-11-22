"""ČHMÚ ALADIN (Central Europe, 2.3 km Lambert grid) open data (CC BY 4.0) -> spot forecast
package in the same shape as tools/icon.py, stored in KV under 'spots:ALADIN-CZ'.

ČHMÚ publishes one bzip2-compressed GRIB file per variable and run, holding every hourly
step of the run (https://opendata.chmi.cz/meteorology/weather/nwp_aladin/Lambert_2.3km/HH/).
The files are large (30-130 MB), so each is streamed to disk, decompressed to disk and read
message by message. Spot values are inverse-distance weighted from the 4 nearest grid points;
spots outside the model area (or too close to its edge) are left out.

Usage: python tools/aladin.py spots.json out.json [--run YYYYMMDDHH] [--skip-url URL ...] [--probe]
"""
import argparse, bz2, concurrent.futures as cf, datetime as dt, json, math, os, re, shutil, sys, tempfile, time, urllib.error, urllib.request

MODEL = 'ALADIN-CZ'
BASE = 'https://opendata.chmi.cz/meteorology/weather/nwp_aladin/Lambert_2.3km'
# File name part -> our variable name.
VARS = {'CLSWIND_SPEED': 'speed', 'CLSWIND_DIREC': 'dir', 'CLSU_RAF_MOD_XFU': 'gust_u', 'CLSV_RAF_MOD_XFU': 'gust_v',
        'CLSTEMPERATURE': 't2m', 'SURFNEBUL_TOTALE': 'cloud', 'SURFPREC_TOTAL': 'prec', 'MSLPRESSURE': 'pmsl',
        'SURFCAPE_POS_F00': 'cape'}
REQUIRED = ('CLSWIND_SPEED', 'CLSWIND_DIREC')
LAYERS = {'wind': ['u', 'v'], 'gust': ['gust'], 'temperature': ['t2m'], 'rain': ['prec'], 'cloud': ['cloud'],
          'pressure': ['pmsl'], 'cape': ['cape']}
EDGE_KM = 25.0        # the edge of a limited-area model is a relaxation zone: keep spots this far inside
NEAR_KM = 3.5         # the 4 nearest points of a 2.3 km grid are within ~3.3 km of a point inside it
UA = {'User-Agent': 'windsports.hu CHMI ALADIN open-data reader'}


def fetch(u, tries=4, method='GET'):
    err = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA, method=method), timeout=120) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 404, b''
            err = e
        except Exception as e:
            err = e
        time.sleep(3 * (attempt + 1))
    raise err


def download(u, path, tries=4):
    err = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=300) as r, open(path, 'wb') as f:
                shutil.copyfileobj(r, f, 1 << 20)
            return
        except Exception as e:
            err = e
            time.sleep(5 * (attempt + 1))
    raise err


def file_name(run, var):
    return f"ALADLAMB4opendata_{run.strftime('%Y%m%d%H')}_{var}.grb.bz2"


def listed_runs(listing):
    """Run id -> set of variables published, from an Apache/nginx directory listing."""
    runs = {}
    for rid, var in re.findall(r'href="ALADLAMB4opendata_(\d{10})_([A-Z0-9_]+)\.grb\.bz2"', listing):
        runs.setdefault(rid, set()).add(var)
    return runs


def latest_run(now=None):
    """Newest run (00/06/12/18 UTC) with every needed file listed."""
    now = now or dt.datetime.now(dt.timezone.utc)
    run = now.replace(minute=0, second=0, microsecond=0)
    run -= dt.timedelta(hours=run.hour % 6)
    for _ in range(8):
        status, body = fetch(f"{BASE}/{run.strftime('%H')}/")
        if status == 200 and set(VARS) <= listed_runs(body.decode('utf-8', 'replace')).get(run.strftime('%Y%m%d%H'), set()):
            return run
        run -= dt.timedelta(hours=6)
    raise SystemExit(MODEL + ': nincs teljes futás.')


def idw(points):
    """[(index, distance_km)] -> [(index, weight)], inverse distance weights summing to 1."""
    for k, d in points:
        if d < 0.05:
            return [(k, 1.0)]
    w = [(k, 1.0 / d) for k, d in points]
    total = sum(x for _, x in w)
    return [(k, x / total) for k, x in w]


def weights_for(h, eccodes, spots):
    """Nearest-point weights for every spot, or None for spots outside the usable model area."""
    out = []
    for s in spots:
        try:
            near = eccodes.codes_grib_find_nearest(h, s['lat'], s['lon'], npoints=4)
            pts = [(int(p.index), float(p.distance)) for p in near]
            if max(d for _, d in pts) > NEAR_KM:
                out.append(None); continue
            # Far enough from the edge: points EDGE_KM away in every direction must also be inside the grid.
            dlat, dlon = EDGE_KM / 111.0, EDGE_KM / (111.0 * math.cos(math.radians(s['lat'])))
            ok = True
            for la, lo in ((s['lat'] + dlat, s['lon']), (s['lat'] - dlat, s['lon']), (s['lat'], s['lon'] + dlon), (s['lat'], s['lon'] - dlon)):
                if eccodes.codes_grib_find_nearest(h, la, lo, npoints=1)[0].distance > NEAR_KM:
                    ok = False; break
            out.append(idw(pts) if ok else None)
        except Exception:
            out.append(None)
    return out


def step_hours(h, eccodes):
    try:
        eccodes.codes_set(h, 'stepUnits', 'h')
    except Exception:
        pass
    return int(eccodes.codes_get(h, 'endStep'))


def read_file(path, spots, weights=None, probe=False):
    """Decompressed GRIB file -> (weights, {step: [value per spot]})."""
    import eccodes  # only needed in the importer job, not in the unit tests
    values = {}
    with open(path, 'rb') as f:
        while True:
            h = eccodes.codes_grib_new_from_file(f)
            if h is None:
                break
            try:
                if weights is None:
                    weights = weights_for(h, eccodes, spots)
                    if probe:
                        g = lambda k: eccodes.codes_get(h, k)
                        print('rács:', g('gridType'), g('Nx') if eccodes.codes_is_defined(h, 'Nx') else '', g('Ny') if eccodes.codes_is_defined(h, 'Ny') else '',
                              'első pont', g('latitudeOfFirstGridPointInDegrees'), g('longitudeOfFirstGridPointInDegrees'),
                              'edition', g('edition'), 'shortName', g('shortName'), 'units', g('units'))
                        lats, lons = eccodes.codes_get_array(h, 'latitudes'), eccodes.codes_get_array(h, 'longitudes')
                        print('kiterjedés: lat', round(float(min(lats)), 2), '–', round(float(max(lats)), 2),
                              'lon', round(float(min(lons)), 2), '–', round(float(max(lons)), 2))
                step = step_hours(h, eccodes)
                missing = eccodes.codes_get(h, 'missingValue')
                vals = eccodes.codes_get_values(h)
                row = []
                for w in weights:
                    if w is None:
                        row.append(None); continue
                    acc = wsum = 0.0
                    for k, x in w:
                        v = float(vals[k])
                        if v != missing and math.isfinite(v):
                            acc += v * x; wsum += x
                    row.append(acc / wsum if wsum > 0.5 else None)
                values[step] = row
            finally:
                eccodes.codes_release(h)
    return weights, values


def r1(v):
    return None if v is None or not math.isfinite(v) else round(v, 1) + 0


def package(run, steps, data, spots, failures, spots_key):
    """data[var][step] -> list in spot order (spots already limited to the model area)."""
    series = lambda var, n: [((data.get(var) or {}).get(s) or [None] * len(spots))[n] for s in steps]
    result = {}
    for n, s in enumerate(spots):
        speed, direction = [], []
        for sp, d in zip(series('speed', n), series('dir', n)):
            if sp is None or d is None:
                speed.append(None); direction.append(None)
            else:
                speed.append(r1(max(0.0, sp))); direction.append(round(d) % 360)
        gust = []
        for k, (u, v) in enumerate(zip(series('gust_u', n), series('gust_v', n))):
            gust.append(None if u is None or v is None or steps[k] == 0 else r1(math.hypot(u, v)))
        # SURFPREC_TOTAL is accumulated from the run start (kg/m² = mm): mean rate of each period (mm/h).
        tp, rain = series('prec', n), []
        if tp and tp[0] is None and steps[0] == 0:
            tp[0] = 0.0  # the accumulation starts at zero; the file has no step-0 message
        for k, total in enumerate(tp):
            prev = tp[k - 1] if k else None
            if k == 0:
                rain.append(0.0)
            elif total is None or prev is None:
                rain.append(None)
            else:
                rain.append(r1(max(0.0, (total - prev) / (steps[k] - steps[k - 1]))))
        result[s['id']] = {
            'wind': {'speed': speed, 'dir': direction}, 'gust': gust,
            'temperature': [None if x is None else r1(x - 273.15) for x in series('t2m', n)],
            'rain': rain,
            'cloud': [None if x is None else r1(max(0.0, min(100.0, x * 100 if x <= 1.0001 else x))) for x in series('cloud', n)],
            'pressure': [None if x is None else r1(x / 100) for x in series('pmsl', n)],
            'cape': [None if x is None else round(max(0.0, x)) for x in series('cape', n)],
        }
    return {
        'model': MODEL, 'run': run.strftime('%Y%m%d%H'), 'runTime': run.strftime('%Y-%m-%dT%H:%M:%SZ'),
        'spotsKey': spots_key, 'generatedAt': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.000Z'),
        'rainKind': 'hourly',
        'units': {'wind': 'm/s', 'gust': 'm/s', 'temperature': '°C', 'cloud': '%', 'rain': 'mm/h', 'pressure': 'hPa', 'cape': 'J/kg'},
        'layers': {k: {'times': [s * 60 for s in steps], 'variables': v} for k, v in LAYERS.items()},
        'spots': result, 'files': len(VARS), 'failures': failures,
        'source': 'Český hydrometeorologický ústav (ČHMÚ) ALADIN open data, CC BY 4.0',
    }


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
    ap.add_argument('spots'); ap.add_argument('out')
    ap.add_argument('--run'); ap.add_argument('--probe', action='store_true', help='print the grid and the covered spots')
    ap.add_argument('--skip-url', action='append', default=[],
                    help='overview API of a target site; nothing is done when every target already has the run')
    a = ap.parse_args(argv)
    meta = json.load(open(a.spots, encoding='utf-8'))
    run = (dt.datetime.strptime(a.run, '%Y%m%d%H').replace(tzinfo=dt.timezone.utc) if a.run else latest_run())
    rid = run.strftime('%Y%m%d%H')
    if a.skip_url and all(r == rid for r in stored_runs(a.skip_url)):
        print(MODEL, rid, 'már tárolva.'); return 0
    spots = meta['spots']
    work = tempfile.mkdtemp(prefix='aladin-')
    t0 = time.time()

    def get(var):
        src, dst = os.path.join(work, var + '.bz2'), os.path.join(work, var + '.grb')
        download(f"{BASE}/{run.strftime('%H')}/{file_name(run, var)}", src)
        with bz2.open(src, 'rb') as fin, open(dst, 'wb') as fout:
            shutil.copyfileobj(fin, fout, 1 << 22)
        os.remove(src)
        return dst

    # The wind speed file first: its grid decides which spots are inside the model area.
    first = get('CLSWIND_SPEED')
    weights, speed = read_file(first, spots, probe=a.probe)
    os.remove(first)
    inside = [s for s, w in zip(spots, weights) if w is not None]
    print(MODEL, rid, len(inside), '/', len(spots), 'spot a modellterületen;', 'kimarad:', [s['id'] for s, w in zip(spots, weights) if w is None][:20])
    keep = [w for w in weights if w is not None]
    idx = [k for k, w in enumerate(weights) if w is not None]
    data, failures = {'speed': {st: [row[k] for k in idx] for st, row in speed.items()}}, []

    def job(var):
        path = get(var)
        try:
            return var, read_file(path, inside, keep)[1]
        finally:
            os.remove(path)

    with cf.ThreadPoolExecutor(3) as pool:
        for f in cf.as_completed([pool.submit(job, v) for v in VARS if v != 'CLSWIND_SPEED']):
            try:
                var, values = f.result()
                data[VARS[var]] = values
            except Exception as e:
                failures.append(str(e)[:160])
    shutil.rmtree(work, ignore_errors=True)
    steps = sorted(data['speed'])
    if any(VARS[v] not in data for v in REQUIRED):
        raise SystemExit('Hiányzó szélmező: ' + '; '.join(failures))
    pack = package(run, steps, data, inside, failures, meta['spotsKey'])
    json.dump(pack, open(a.out, 'w', encoding='utf-8'), separators=(',', ':'), ensure_ascii=False)
    print(MODEL, rid, len(steps), 'lépés', steps[:3], '…', steps[-3:], '· hibák:', failures[:5], '·', round(time.time() - t0), 's')
    if a.probe and inside:
        s = inside[0]['id']
        print('minta', s, {k: v[:6] for k, v in pack['spots'][s].items() if isinstance(v, list)}, pack['spots'][s]['wind']['speed'][:6])
    return 0


if __name__ == '__main__':
    sys.exit(main())
