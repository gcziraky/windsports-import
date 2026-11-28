"""ECMWF IFS open data (0.1°, CC BY 4.0) -> spot forecast package in the same shape as
src/forecast.mjs extractSpotForecast(), stored in KV under 'spots:ECMWF'.

Only the needed GRIB messages are downloaded, with HTTP byte ranges taken from the
.index file that sits next to every .grib2 file. Values at the spots are bilinearly
interpolated from the 0.1° grid.

Usage: python tools/ecmwf.py spots.json out.json [--run YYYYMMDDHH] [--max-step 240]
"""
import argparse, concurrent.futures as cf, datetime as dt, json, math, os, sys, time, urllib.error, urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mapgrid

SOURCES = ['https://data.ecmwf.int/forecasts', 'https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com']
PARAMS = ['10u', '10v', '10fg', '2t', '2d', 'tcc', 'tp', 'msl', 'mucape']
LAYERS = {'wind': ['10u', '10v'], 'gust': ['10fg'], 'temperature': ['2t'], 'rain': ['tp'], 'cloud': ['tcc'],
          'pressure': ['msl'], 'dewpoint': ['2d'], 'cape': ['mucape']}
# The gust parameter changes name with the output frequency: 10fg (max of the last hour) up to
# 90 h, 10fg3 (last 3 h) for 93-144 h, 10fg again (last 6 h) from 150 h. Read it as one series.
ALIASES = {'10fg': ['10fg', '10fg3', '10fg6']}
UA = {'User-Agent': 'windsports.hu ECMWF open-data reader'}


def steps(max_step):
    return [s for s in list(range(0, 145, 3)) + list(range(150, 361, 6)) if s <= max_step]


def url(source, run, step, ext):
    d, h = run.strftime('%Y%m%d'), run.strftime('%H')
    return f'{source}/{d}/{h}z/ifs/0p1/oper/{d}{h}0000-{step}h-oper-fc-sfc.{ext}'


def fetch(u, headers=None, tries=4):
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers={**UA, **(headers or {})}), timeout=120) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 404, b''
            err = e
        except Exception as e:  # network hiccup: retry
            err = e
        time.sleep(2 * (attempt + 1))
    raise err


def index(source, run, step):
    status, body = fetch(url(source, run, step, 'index'))
    if status == 404:
        return None
    return [json.loads(line) for line in body.decode().splitlines() if line.strip()]


def latest_run(max_step, now=None):
    """Newest 00/12 UTC run whose last needed step is published."""
    now = now or dt.datetime.now(dt.timezone.utc)
    run = now.replace(minute=0, second=0, microsecond=0, hour=0 if now.hour < 12 else 12)
    for _ in range(6):
        for source in SOURCES:
            try:
                if index(source, run, steps(max_step)[-1]):
                    return run, source
            except Exception as e:  # a busy mirror (503) must not stop the import
                print('index:', source, str(e)[:80])
        run -= dt.timedelta(hours=12)
    raise SystemExit('Nincs elérhető ECMWF futás.')


def weights(lat, lon, ni, nj, lat0, lon0, d=0.1):
    """Bilinear weights on a regular grid that starts at (lat0, lon0) and runs south/east."""
    y = (lat0 - lat) / d
    x = ((lon - lon0) % 360) / d
    j, i = int(math.floor(y)), int(math.floor(x))
    fy, fx = y - j, x - i
    pts = []
    for dj, di, w in ((0, 0, (1 - fy) * (1 - fx)), (0, 1, (1 - fy) * fx), (1, 0, fy * (1 - fx)), (1, 1, fy * fx)):
        jj, ii = min(j + dj, nj - 1), (i + di) % ni
        pts.append((jj * ni + ii, w))
    return pts


MAP_PARAMS = {'10u', '10v', '10fg', '2t', 'tp', 'tcc', 'msl'}
_crop = {}


def crop_for(ni, nj, lat0, lon0, d=0.1):
    """Crops for the Hungarian and the wide map area (region -> mapgrid.Crop)."""
    key = (ni, nj, lat0, lon0)
    if key not in _crop:
        _crop[key] = mapgrid.region_crops([lat0 - j * d for j in range(nj)], [lon0 + i * d for i in range(ni)])
    return _crop[key]


def decode(message, spots, with_map=False):
    import eccodes  # only needed in the importer job, not in the unit tests
    h = eccodes.codes_new_from_message(message)
    try:
        ni, nj = eccodes.codes_get(h, 'Ni'), eccodes.codes_get(h, 'Nj')
        lat0 = eccodes.codes_get(h, 'latitudeOfFirstGridPointInDegrees')
        lon0 = eccodes.codes_get(h, 'longitudeOfFirstGridPointInDegrees')
        missing = eccodes.codes_get(h, 'missingValue')
        vals = eccodes.codes_get_values(h)
    finally:
        eccodes.codes_release(h)
    out = []
    for s in spots:
        acc = wsum = 0.0
        for k, w in weights(s['lat'], s['lon'], ni, nj, lat0, lon0):
            v = float(vals[k])
            if v != missing and math.isfinite(v):
                acc += v * w
                wsum += w
        out.append(acc / wsum if wsum > 0.5 else None)
    if with_map:
        return out, mapgrid.take_regions(crop_for(ni, nj, lat0, lon0), vals, ni, lambda xs: [None if v == missing else float(v) for v in xs])
    return out


def read_step(source, run, step, spots):
    try:
        entries = index(source, run, step) or []
    except Exception:
        source = next(s for s in SOURCES if s != source)
        entries = index(source, run, step) or []
    got, maps = {}, {}
    for p in PARAMS:
        e = next((x for name in ALIASES.get(p, [p]) for x in entries if x.get('param') == name and x.get('levtype') == 'sfc'), None)
        if not e:
            continue
        a, n = e['_offset'], e['_length']
        status, body = fetch(url(source, run, step, 'grib2'), {'Range': f'bytes={a}-{a + n - 1}'})
        if status == 200 and len(body) != n:  # server ignored the range
            body = body[a:a + n]
        if p in MAP_PARAMS:
            got[p], maps[p] = decode(body, spots, True)
        else:
            got[p] = decode(body, spots)
    return step, got, maps


def r1(v):
    return None if v is None or not math.isfinite(v) else round(v, 1) + 0


def package(run, step_list, data, spots, failures, spots_key):
    minutes = [s * 60 for s in step_list]
    series = lambda p, n: [data.get(s, {}).get(p, [None] * len(spots))[n] for s in step_list]
    result = {}
    for n, s in enumerate(spots):
        u, v = series('10u', n), series('10v', n)
        speed, direction = [], []
        for x, y in zip(u, v):
            if x is None or y is None:
                speed.append(None); direction.append(None)
            else:
                speed.append(r1(math.hypot(x, y)))
                direction.append(round((270 - math.degrees(math.atan2(y, x)) + 360) % 360) % 360)
        # tp is accumulated from the run start (m): turn it into the mean rate of each period (mm/h).
        tp, rain = series('tp', n), []
        for k, total in enumerate(tp):
            prev = tp[k - 1] if k else None
            if k == 0 or total is None or prev is None:
                rain.append(None if k else 0.0)
            else:
                rain.append(r1(max(0.0, (total - prev) * 1000 / (step_list[k] - step_list[k - 1]))))
        result[s['id']] = {
            'wind': {'speed': speed, 'dir': direction},
            'gust': [None if x is None or k == 0 else r1(max(0.0, x)) for k, x in enumerate(series('10fg', n))],
            'temperature': [None if x is None else r1(x - 273.15) for x in series('2t', n)],
            'dewpoint': [None if x is None else r1(x - 273.15) for x in series('2d', n)],
            'rain': rain,
            'cloud': [None if x is None else r1(max(0, min(100, x * 100))) for x in series('tcc', n)],
            'pressure': [None if x is None else r1(x / 100) for x in series('msl', n)],
            'cape': [None if x is None else round(max(0.0, x)) for x in series('mucape', n)],
        }
    return {
        'model': 'ECMWF', 'run': run.strftime('%Y%m%d%H'), 'runTime': run.strftime('%Y-%m-%dT%H:%M:%SZ'),
        'spotsKey': spots_key, 'generatedAt': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.000Z'),
        'rainKind': 'hourly',
        'units': {'wind': 'm/s', 'gust': 'm/s', 'temperature': '°C', 'dewpoint': '°C', 'cloud': '%', 'rain': 'mm/h',
                  'pressure': 'hPa', 'cape': 'J/kg'},
        'layers': {k: {'times': minutes, 'variables': v} for k, v in LAYERS.items()},
        'spots': result, 'files': len(step_list), 'failures': failures,
        'source': 'ECMWF IFS open data, CC BY 4.0',
    }


def map_pack(run, step_list, maps, crop, region='hu'):
    """maps[step][param] -> values of one region (see mapgrid.project)."""
    pack = mapgrid.MapPack('ECMWF', run, crop, region)
    for k, step in enumerate(step_list):
        m, minutes = maps.get(step, {}), step * 60
        if '10u' in m and '10v' in m:
            pack.add('wind', minutes, [m['10u'], m['10v']])
        if step and '10fg' in m:
            pack.add('gust', minutes, [m['10fg']])
        if '2t' in m:
            pack.add('temperature', minutes, [[None if v is None else v - 273.15 for v in m['2t']]])
        if 'tcc' in m:
            pack.add('cloud', minutes, [[None if v is None else v * 100 for v in m['tcc']]])
        if 'msl' in m:
            pack.add('pressure', minutes, [[None if v is None else v / 100 for v in m['msl']]])
        prev = maps.get(step_list[k - 1], {}).get('tp') if k else None
        if k and prev and 'tp' in m:
            hours = step - step_list[k - 1]
            pack.add('rain', minutes, [[None if a is None or b is None else max(0.0, (a - b) * 1000 / hours) for a, b in zip(m['tp'], prev)]])
    return pack.build()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('spots'); ap.add_argument('out')
    ap.add_argument('--run'); ap.add_argument('--max-step', type=int, default=240)
    ap.add_argument('--map', help='write the map layers to <MAP>.bin / <MAP>.json')
    ap.add_argument('--skip-run', help='do nothing if the newest run equals this run id')
    ap.add_argument('--skip-url', action='append', default=[], help='spot API of a target site; nothing is done when every target already has the run')
    a = ap.parse_args(argv)
    meta = json.load(open(a.spots, encoding='utf-8'))
    spots, spots_key = meta['spots'], meta['spotsKey']
    if a.run:
        run, source = dt.datetime.strptime(a.run, '%Y%m%d%H').replace(tzinfo=dt.timezone.utc), SOURCES[0]
    else:
        run, source = latest_run(a.max_step)
    if a.skip_run and a.skip_run == run.strftime('%Y%m%d%H'):
        print('ECMWF', a.skip_run, 'már tárolva.'); return 0
    if a.skip_url:
        stored = []
        for u in a.skip_url:
            try:
                stored.append(json.loads(fetch(u)[1]).get('run'))
            except Exception:
                stored.append(None)
        if all(s == run.strftime('%Y%m%d%H') for s in stored):
            print('ECMWF', run.strftime('%Y%m%d%H'), 'már tárolva.'); return 0
    step_list, data, maps, failures = steps(a.max_step), {}, {}, []
    with cf.ThreadPoolExecutor(6) as pool:
        for fut in cf.as_completed([pool.submit(read_step, source, run, s, spots) for s in step_list]):
            try:
                step, got, m = fut.result(); data[step] = got; maps[step] = m
                if len(got) < len(PARAMS) and step:
                    failures.extend(f'{step}h:{p}' for p in PARAMS if p not in got and not (p in ('10fg', 'tp') and step == 0))
            except Exception as e:
                failures.append(str(e)[:120])
    pack = package(run, step_list, data, spots, failures, spots_key)
    json.dump(pack, open(a.out, 'w', encoding='utf-8'), separators=(',', ':'), ensure_ascii=False)
    if a.map:
        for region, crop in next(iter(_crop.values())).items():
            blob, cat = map_pack(run, step_list, mapgrid.project(maps, region), crop, region)
            mapgrid.write(mapgrid.region_path(a.map, region), blob, cat)
            print('térkép', region + ':', crop.nx, '×', crop.ny, 'pont,', len(blob), 'byte,', sum(len(v) for v in cat['chunks'].values()), 'mező')
    print('ECMWF', pack['run'], len(step_list), 'lépés,', len(spots), 'spot, hibák:', len(failures))
    return 0


if __name__ == '__main__':
    sys.exit(main())
