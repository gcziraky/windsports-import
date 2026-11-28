"""GeoSphere Austria C-LAEF AlpeAdria 1 km (Data Hub dataset nwp-v2-1h-1km, CC BY 4.0) -> spot package
'spots:AROME-AT' (same shape as src/forecast.mjs extractSpotForecast()) and map layers.

The grid API answers NetCDF for a lat/lon box. A request may hold at most 10 million values
(parameters × time steps × grid points), so every parameter is fetched in two time halves.
Rate limit: 5 requests/s, 240/h; one run takes 18 requests.

Usage: python tools/geosphere.py spots.json out.json [--map PREFIX] [--skip-url URL ...]
"""
import argparse, datetime as dt, json, math, os, sys, tempfile, time, urllib.error, urllib.parse, urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mapgrid

API = 'https://dataset.api.hub.geosphere.at/v1/grid/forecast/nwp-v2-1h-1km'
# Spots outside the map box (Croatian coast, Lake Garda, Lake Como, Lipno, Traunsee …) are read as
# point time series (nearest model point) from the same run: one extra request per POINT_CHUNK spots.
POINT_API = 'https://dataset.api.hub.geosphere.at/v1/timeseries/forecast/nwp-v2-1h-1km'
DOMAIN = (43.002, 5.0317, 51.498, 22.5682)  # south, west, north, east of the model area
DOMAIN_MARGIN = 0.15  # degrees kept away from the model edge (relaxation zone)
POINT_CHUNK = 25
PARAMS = ['10u', '10v', '10fg', '2t', '2r', 'tcc', 'tp', 'msl', 'cape']
EAST_LIMIT = 22.5  # the dataset ends at 22.57°E; a larger box is refused
MAP_STRIDE = 1  # full 1 km grid on the map too
# Wide map (spots abroad): wind and gust only, the model area inside mapgrid.WIDE_BBOX, every 6th
# point (about 5.4 × 8 km). A request may hold 10 million values: WIDE_STEPS hours per request.
WIDE_PARAMS = ['10u', '10v', '10fg']
WIDE_STRIDE = 6
WIDE_STEPS = 8
MAX_VALUES = 10_000_000
WIDE_DEADLINE_S = 28 * 60  # the wide pack is skipped/cut beyond this many seconds of the run
WIDE_NORTH = 49.5  # every spot abroad lies south of this (Lipno 48.7° N): a smaller box, fewer requests
WIDE_RUN_HOURS = (0, 6, 12, 18)  # the wide pack is built for every second run only (it is the slow part)
UA = {'User-Agent': 'windsports.hu GeoSphere open-data reader'}
LAYERS = {'wind': ['10u', '10v'], 'gust': ['10fg'], 'temperature': ['2t'], 'rain': ['tp'], 'cloud': ['tcc'],
          'pressure': ['msl'], 'dewpoint': ['2t', '2r'], 'cape': ['cape']}


def fetch(u, tries=4):
    err = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=300) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            err = e
            if e.code == 429:
                time.sleep(int(e.headers.get('ratelimit-reset') or 5) + 1); continue
            if e.code < 500:
                raise
        except Exception as e:
            err = e
        time.sleep(3 * (attempt + 1))
    raise err


def latest_reftime():
    meta = json.loads(fetch(API + '/metadata'))
    return dt.datetime.strptime(meta['last_forecast_reftime'][:16], '%Y-%m-%dT%H:%M').replace(tzinfo=dt.timezone.utc), meta['forecast_length']


def wide_bbox():
    """The wide map area clipped to the model area (a box beyond the dataset is refused)."""
    w = mapgrid.WIDE_BBOX
    return {'south': max(w['south'], DOMAIN[0] + 0.01), 'north': min(w['north'], WIDE_NORTH),
            'west': max(w['west'], DOMAIN[1] + 0.01), 'east': min(w['east'], EAST_LIMIT)}


def grid_request(param, start, end, bbox=None):
    """One parameter for valid times start..end (inclusive), NetCDF -> (lats, lons, leadtimes, values[t][j][i])."""
    import netCDF4
    b = bbox or mapgrid.BBOX
    east = min(b['east'], EAST_LIMIT)
    q = urllib.parse.urlencode({'parameters': param, 'bbox': f"{b['south']},{b['west']},{b['north']},{east}",
                                'start': start.strftime('%Y-%m-%dT%H:%M'), 'end': end.strftime('%Y-%m-%dT%H:%M'),
                                'output_format': 'netcdf'})
    body = fetch(API + '?' + q)
    with tempfile.NamedTemporaryFile(suffix='.nc') as f:
        f.write(body); f.flush()
        with netCDF4.Dataset(f.name) as d:
            v = d.variables[param]
            v.set_auto_mask(False)
            fill = getattr(v, '_FillValue', None)
            data = v[:].astype('float64')
            if fill is not None:
                data[data == fill] = float('nan')
            return list(map(float, d.variables['lat'][:])), list(map(float, d.variables['lon'][:])), \
                [float(x) for x in d.variables['leadtime'][:]], data


def in_map_box(s):
    b = mapgrid.BBOX
    return b['south'] <= s['lat'] <= b['north'] and b['west'] <= s['lon'] <= min(b['east'], EAST_LIMIT)


def in_domain(s):
    m = DOMAIN_MARGIN
    return DOMAIN[0] + m <= s['lat'] <= DOMAIN[2] - m and DOMAIN[1] + m <= s['lon'] <= DOMAIN[3] - m


def point_request(points, start, end):
    """All PARAMS for some spots -> (leadtimes in hours, {param: [values per lead] per point})."""
    q = [('parameters', ','.join(PARAMS))] + [('lat_lon', f"{s['lat']},{s['lon']}") for s in points] + \
        [('start', start.strftime('%Y-%m-%dT%H:%M')), ('end', end.strftime('%Y-%m-%dT%H:%M'))]
    j = json.loads(fetch(POINT_API + '?' + urllib.parse.urlencode(q)))
    times = [dt.datetime.strptime(t[:16], '%Y-%m-%dT%H:%M').replace(tzinfo=dt.timezone.utc) for t in j['timestamps']]
    leads = [(t - start).total_seconds() / 3600 for t in times]
    feats = j.get('features') or []
    if len(feats) != len(points):
        raise ValueError(f'{len(feats)} pont jött {len(points)} helyett')
    out = {p: [[None if v is None else float(v) for v in (f['properties']['parameters'].get(p) or {}).get('data', [None] * len(leads))]
               for f in feats] for p in PARAMS}
    return leads, out


def add_points(per_param, spots, run, last, failures):
    """Fills per_param[param][lead][spot] for spots outside the map box but inside the model area."""
    idx = [n for n, s in enumerate(spots) if not in_map_box(s) and in_domain(s)]
    for c in range(0, len(idx), POINT_CHUNK):
        chunk = idx[c:c + POINT_CHUNK]
        try:
            leads, vals = point_request([spots[n] for n in chunk], run, run + dt.timedelta(hours=last))
        except Exception as e:
            failures.append(f'pontok:{str(e)[:80]}'); continue
        for p in PARAMS:
            lv = per_param.setdefault(p, {})
            for i, lead in enumerate(leads):
                row = lv.setdefault(lead, [None] * len(spots))
                for k, n in enumerate(chunk):
                    series = vals[p][k]
                    row[n] = series[i] if i < len(series) else None
        time.sleep(0.5)
    return len(idx)


def bilinear(lats, lons, grid2d, lat, lon):
    """lats/lons ascending 1-D coordinates."""
    if not (lats[0] <= lat <= lats[-1] and lons[0] <= lon <= lons[-1]):
        return None
    dy, dx = lats[1] - lats[0], lons[1] - lons[0]
    y, x = (lat - lats[0]) / dy, (lon - lons[0]) / dx
    j, i = min(int(y), len(lats) - 2), min(int(x), len(lons) - 2)
    fy, fx = y - j, x - i
    acc = wsum = 0.0
    for jj, ii, w in ((j, i, (1 - fy) * (1 - fx)), (j, i + 1, (1 - fy) * fx), (j + 1, i, fy * (1 - fx)), (j + 1, i + 1, fy * fx)):
        v = float(grid2d[jj][ii])
        if math.isfinite(v):
            acc += v * w; wsum += w
    return acc / wsum if wsum > 0.5 else None


def dewpoint(t, rh):
    if t is None or rh is None or rh <= 0:
        return None
    a, b = 17.62, 243.12
    g = math.log(min(rh, 100) / 100) + a * t / (b + t)
    return b * g / (a - g)


def r1(v):
    return None if v is None or not math.isfinite(v) else round(v, 1) + 0


def package(run, leads, series, spots, spots_key, failures):
    """series[param][spot index] -> values per lead time (hours)."""
    result = {}
    for n, s in enumerate(spots):
        g = lambda p: series.get(p, {}).get(n) or [None] * len(leads)
        speed, direction = [], []
        for x, y in zip(g('10u'), g('10v')):
            if x is None or y is None:
                speed.append(None); direction.append(None)
            else:
                speed.append(r1(math.hypot(x, y)))
                direction.append(round((270 - math.degrees(math.atan2(y, x)) + 360) % 360) % 360)
        result[s['id']] = {
            'wind': {'speed': speed, 'dir': direction},
            'gust': [None if v is None or k == 0 else r1(max(0.0, v)) for k, v in enumerate(g('10fg'))],
            'temperature': [r1(v) for v in g('2t')],
            'dewpoint': [r1(dewpoint(t, rh)) for t, rh in zip(g('2t'), g('2r'))],
            'rain': [0.0 if k == 0 else (None if v is None else r1(max(0.0, v))) for k, v in enumerate(g('tp'))],
            'cloud': [None if v is None else r1(max(0, min(100, v))) for v in g('tcc')],
            'pressure': [None if v is None else r1(v / 100) for v in g('msl')],
            'cape': [None if v is None else round(max(0.0, v)) for v in g('cape')],
        }
    return {
        'model': 'AROME-AT', 'run': run.strftime('%Y%m%d%H'), 'runTime': run.strftime('%Y-%m-%dT%H:%M:%SZ'),
        'spotsKey': spots_key, 'generatedAt': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.000Z'),
        'rainKind': 'hourly',
        'units': {'wind': 'm/s', 'gust': 'm/s', 'temperature': '°C', 'dewpoint': '°C', 'cloud': '%', 'rain': 'mm/h',
                  'pressure': 'hPa', 'cape': 'J/kg'},
        'layers': {k: {'times': [int(h * 60) for h in leads], 'variables': v} for k, v in LAYERS.items()},
        'spots': result, 'files': len(PARAMS) * 2, 'failures': failures,
        'source': 'GeoSphere Austria, C-LAEF 1 km (nwp-v2-1h-1km), CC BY 4.0',
    }


def stored_runs(urls):
    runs = []
    for u in urls:
        try:
            run = str(json.loads(fetch(u, tries=2)).get('run') or '')
            runs.append(run.replace('_', '')[:10] if run else None)  # map catalogs say YYYYMMDD_HHMM
        except Exception:
            runs.append(None)
    return runs


def wide_pack(run, last, failures, deadline=None):
    """Wind and gust over the wide map area -> MapPack (region 'wide') or None. Past the deadline
    (a slow API day) no more requests are made: the pack then ends earlier, the Hungarian one is kept."""
    box, crop, maps = wide_bbox(), None, {}
    for p in WIDE_PARAMS:
        h0 = 0
        while h0 <= last:
            if deadline and time.time() > deadline:
                failures.append(f'széles:{p}:{h0}h-tól időkeret'); break
            h1 = min(last, h0 + WIDE_STEPS - 1)
            try:
                t = time.time()
                lats, lons, leads, data = grid_request(p, run + dt.timedelta(hours=h0), run + dt.timedelta(hours=h1), box)
                print(f'széles {p} {h0}-{h1}h: {time.time() - t:.0f} s', flush=True)
            except Exception as e:
                failures.append(f'széles:{p}:{h0}-{h1}h:{str(e)[:60]}'); h0 = h1 + 1; continue
            if crop is None:
                crop = mapgrid.Crop(lats, lons, WIDE_STRIDE, mapgrid.WIDE_BBOX)
            for k, lead in enumerate(leads):
                maps.setdefault(lead, {})[p] = [None if not math.isfinite(v) else v for v in crop.take2d(data[k])]
            del data
            h0 = h1 + 1
            time.sleep(0.5)
    if crop is None:
        return None
    mp = mapgrid.MapPack('AROME-AT', run, crop, 'wide')
    for lead in sorted(maps):
        m, minutes = maps[lead], int(lead * 60)
        if '10u' in m and '10v' in m:
            mp.add('wind', minutes, [m['10u'], m['10v']])
        if lead and '10fg' in m:
            mp.add('gust', minutes, [m['10fg']])
    return mp


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('spots'); ap.add_argument('out')
    ap.add_argument('--map'); ap.add_argument('--skip-url', action='append', default=[])
    a = ap.parse_args(argv)
    meta = json.load(open(a.spots, encoding='utf-8'))
    spots = meta['spots']
    t0 = time.time()
    run, length = latest_reftime()
    rid = run.strftime('%Y%m%d%H')
    if a.skip_url and all(r == rid for r in stored_runs(a.skip_url)):
        print('AROME-AT', rid, 'már tárolva.'); return 0
    last = length - 1
    halves = [(0, last // 2), (last // 2 + 1, last)]
    per_param, maps, failures, crop = {}, {}, [], None
    for p in PARAMS:
        lead_vals = {}
        for h0, h1 in halves:
            try:
                lats, lons, leads, data = grid_request(p, run + dt.timedelta(hours=h0), run + dt.timedelta(hours=h1))
            except Exception as e:
                failures.append(f'{p}:{h0}-{h1}h:{str(e)[:80]}'); continue
            if crop is None:
                crop = mapgrid.Crop(lats, lons, MAP_STRIDE)
            for k, lead in enumerate(leads):
                grid2d = data[k]
                lead_vals[lead] = [bilinear(lats, lons, grid2d, s['lat'], s['lon']) for s in spots]
                if p in ('10u', '10v', '10fg', '2t', 'tcc', 'tp', 'msl'):
                    maps.setdefault(lead, {})[p] = [None if not math.isfinite(v) else v for v in crop.take2d(grid2d)]
            time.sleep(0.5)
        per_param[p] = lead_vals
    extra = add_points(per_param, spots, run, last, failures)
    leads_all = sorted({L for v in per_param.values() for L in v})
    if not leads_all:
        raise SystemExit('AROME-AT: nem jött adat. ' + '; '.join(failures[:4]))
    series = {p: {n: [v.get(L, [None] * len(spots))[n] for L in leads_all] for n in range(len(spots))}
              for p, v in per_param.items() if v}
    pack = package(run, leads_all, series, spots, meta['spotsKey'], failures)
    json.dump(pack, open(a.out, 'w', encoding='utf-8'), separators=(',', ':'), ensure_ascii=False)
    if a.map and crop:
        mp = mapgrid.MapPack('AROME-AT', run, crop)
        for lead in leads_all:
            m, minutes = maps.get(lead, {}), int(lead * 60)
            if '10u' in m and '10v' in m:
                mp.add('wind', minutes, [m['10u'], m['10v']])
            if lead and '10fg' in m:
                mp.add('gust', minutes, [m['10fg']])
            if '2t' in m:
                mp.add('temperature', minutes, [m['2t']])
            if 'tcc' in m:
                mp.add('cloud', minutes, [m['tcc']])
            if lead and 'tp' in m:
                mp.add('rain', minutes, [m['tp']])
            if 'msl' in m:
                mp.add('pressure', minutes, [[None if x is None else x / 100 for x in m['msl']]])
        blob, cat = mp.build()
        mapgrid.write(a.map, blob, cat)
        print('térkép:', crop.nx, '×', crop.ny, 'pont,', len(blob), 'byte,', round(time.time() - t0), 's', flush=True)
        wide = wide_pack(run, last, failures, t0 + WIDE_DEADLINE_S) if run.hour in WIDE_RUN_HOURS else None
        if wide:
            blob, cat = wide.build()
            mapgrid.write(mapgrid.region_path(a.map, 'wide'), blob, cat)
            print('széles térkép:', wide.crop.nx, '×', wide.crop.ny, 'pont,', len(blob), 'byte')
    print('AROME-AT', rid, len(leads_all), 'lépés,', len(spots), 'spot (ebből', extra, 'pontként), hibák:', len(failures), failures[:3])
    return 0


if __name__ == '__main__':
    sys.exit(main())
