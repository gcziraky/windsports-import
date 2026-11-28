"""Shorelines for the map of windsports.hu outside Hungary, from OpenStreetMap (ODbL).

- lakes: the outer ring of the water area at every lake spot abroad (Lake Garda, Lake Como, Lipno,
  Traunsee, the Nové Mlýny reservoirs, Srebrno jezero), simplified to about 15 m;
- coast: the sea coastline (natural=coastline) of the Adriatic and of the Black Sea at Mamaia,
  simplified to about 40 m, as open lines.

Both are polyline-encoded (precision 1e-5, lat/lon order as in src/lakes.json of windsports.hu).
Run once by hand (workflow water.yml); the result is copied into the site repository.

Usage: python tools/water.py out.json
"""
import json, sys, time, urllib.parse, urllib.request

OVERPASS = ['https://overpass-api.de/api/interpreter', 'https://overpass.kumi.systems/api/interpreter']
UA = {'User-Agent': 'windsports.hu shoreline builder (one-off)'}
# Lake spots abroad: (name, lat, lon). The largest water area within 2 km of the point is kept.
LAKES = [('Garda – Navene', 45.8195, 10.8335), ('Garda – Campione', 45.7535, 10.7505), ('Garda – déli medence', 45.5800, 10.6500),
         ('Como – Colico', 46.1340, 9.3745), ('Como – Dervio', 46.0790, 9.3045),
         ('Lipno', 48.7375, 14.1055), ('Lipno – Frymburk', 48.6600, 14.1700), ('Traunsee', 47.8170, 13.7860),
         ('Nové Mlýny', 48.9045, 16.6505), ('Nové Mlýny – felső', 48.8890, 16.5650),
         ('Nové Mlýny – alsó', 48.8700, 16.7300), ('Srebrno jezero', 44.7760, 21.4430)]
COAST_BOXES = [(40.0, 12.0, 46.0, 20.5),   # the Adriatic with its islands (Italy, Slovenia, Croatia, Montenegro, Albania)
               (43.6, 28.2, 45.0, 29.3)]   # the Black Sea coast at Constanța and Mamaia
LAKE_TOL, COAST_TOL, MIN_COAST_LEN = 0.00015, 0.0004, 0.004
MIN_LAKE_AREA = 0.00005  # deg², about 0.4 km²


def overpass(query):
    err = None
    for url in OVERPASS * 2:
        try:
            req = urllib.request.Request(url, data=urllib.parse.urlencode({'data': query}).encode(), headers=UA)
            with urllib.request.urlopen(req, timeout=400) as r:
                return json.loads(r.read())
        except Exception as e:
            err = e; time.sleep(20)
    raise err


def encode(coords):
    """[(lon, lat)] -> polyline string (lat first, 1e-5)."""
    out, plat, plon = [], 0, 0
    for lon, lat in coords:
        ilat, ilon = round(lat * 1e5), round(lon * 1e5)
        for d in (ilat - plat, ilon - plon):
            v = ~(d << 1) if d < 0 else d << 1
            while v >= 0x20:
                out.append(chr((0x20 | (v & 0x1f)) + 63)); v >>= 5
            out.append(chr(v + 63))
        plat, plon = ilat, ilon
    return ''.join(out)


def lake_polygons(elements):
    from shapely.geometry import LineString, Polygon
    from shapely.ops import polygonize, unary_union
    polys = []
    for e in elements:
        if e['type'] == 'way' and e.get('geometry') and len(e['geometry']) > 3:
            pts = [(p['lon'], p['lat']) for p in e['geometry']]
            if pts[0] == pts[-1]:
                polys.append(Polygon(pts))
        elif e['type'] == 'relation':
            lines = [LineString([(p['lon'], p['lat']) for p in m['geometry']]) for m in e.get('members', [])
                     if m.get('role') == 'outer' and m.get('geometry') and len(m['geometry']) > 1]
            polys += list(polygonize(unary_union(lines))) if lines else []
    return [p for p in polys if p.is_valid and p.area > 0]


def main(argv=None):
    from shapely.geometry import Point, LineString
    from shapely.ops import linemerge, unary_union
    out_path = (argv or sys.argv[1:])[0]
    lakes, seen, edges = [], [], []
    for name, lat, lon in LAKES:
        q = f'[out:json][timeout:300];(way["natural"="water"](around:2000,{lat},{lon});relation["natural"="water"](around:2000,{lat},{lon}););out geom;'
        els = overpass(q).get('elements', [])
        polys = [p for p in lake_polygons(els) if p.area >= MIN_LAKE_AREA]
        if not polys:
            print('nincs víz:', name); continue
        # Every larger water area near the spot (a big lake is often split in OSM, e.g. Lake Garda).
        for poly in sorted(polys, key=lambda p: -p.area):
            if any(poly.intersection(s).area > 0.9 * poly.area for s in seen):
                continue
            seen.append(poly)
            ring = poly.exterior.simplify(LAKE_TOL, preserve_topology=False)
            lakes.append({'name': name, 'encoded': encode(list(ring.coords))})
            print('tó:', name, len(ring.coords), 'pont,', round(poly.area * 111 * 78, 1), 'km²,', round(poly.distance(Point(lon, lat)) * 111000), 'm a ponttól')
        # Outer edges of multipolygons that do not close into rings are drawn as lines (never lost).
        for e in els:
            if e['type'] != 'relation':
                continue
            lines = [LineString([(p['lon'], p['lat']) for p in m['geometry']]) for m in e.get('members', [])
                     if m.get('role') == 'outer' and m.get('geometry') and len(m['geometry']) > 1]
            covered = unary_union([p.exterior for p in seen]).buffer(0.0003) if seen else None
            for line in lines:
                if line.length > 0.01 and (covered is None or not covered.contains(line)):
                    edges.append(encode(list(line.simplify(LAKE_TOL).coords)))
        time.sleep(5)
    coast = []
    for s, w, n, e in COAST_BOXES:
        els = overpass(f'[out:json][timeout:600];way["natural"="coastline"]({s},{w},{n},{e});out geom;').get('elements', [])
        lines = [LineString([(p['lon'], p['lat']) for p in x['geometry']]) for x in els if x.get('geometry') and len(x['geometry']) > 1]
        merged = linemerge(unary_union(lines)) if lines else None
        parts = [] if merged is None else (list(merged.geoms) if hasattr(merged, 'geoms') else [merged])
        kept = 0
        for line in parts:
            if line.length < MIN_COAST_LEN:
                continue
            simple = line.simplify(COAST_TOL, preserve_topology=False)
            if len(simple.coords) >= 2:
                coast.append(encode(list(simple.coords))); kept += 1
        print('part', (s, w, n, e), len(els), 'way →', kept, 'vonal')
        time.sleep(5)
    print('nyitott tóperem:', len(edges))
    doc = {'lakes': lakes, 'coast': coast + edges, 'source': '© OpenStreetMap contributors (ODbL)',
           'built': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}
    json.dump(doc, open(out_path, 'w', encoding='utf-8'), separators=(',', ':'), ensure_ascii=False)
    print('kész:', len(lakes), 'tó,', len(coast), 'partvonal,', sum(len(c) for c in coast) + sum(len(l['encoded']) for l in lakes), 'karakter')
    return 0


if __name__ == '__main__':
    sys.exit(main())
