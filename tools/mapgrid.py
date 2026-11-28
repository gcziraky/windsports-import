"""Map layers of the externally imported models (ECMWF, ICON-D2, ICON-EU, AROME-AT).

Every importer crops its fields to the map area and hands them to MapPack. One model run
becomes ONE R2 object: gzip members back to back, one member per layer and time step, each a
JSON field in the same shape as the Worker's field() answer for HungaroMet models. The catalog
(times per layer plus the byte range of every member) goes to KV under 'mapcat:<model>'; the
Worker serves a field with a single ranged R2 read. One object and one KV write per run keeps
the write count low.

Units in the stored fields: wind and gust m/s (u/v components for wind), temperature °C,
rain mm/h (mean rate of the period ending at the time step), cloud %, pressure hPa (mean sea
level), wind850 m/s (u/v at the 850 hPa level, about 1500 m).
"""
import datetime as dt, gzip, json, math

# Map area: Hungary with a margin, plus Fertő and the Slovak spots.
BBOX = {'south': 45.3, 'north': 49.0, 'west': 15.8, 'east': 23.2}
# Wide map area for the kite spots abroad (Lake Como to the Black Sea, Ulcinj to Lipno), stored as a
# second, coarser pack per model: catalog 'mapcat:<model>@wide', object '<model>@wide/<run>.bin'.
WIDE_BBOX = {'south': 40.6, 'north': 51.4, 'west': 8.0, 'east': 29.8}
REGIONS = ('hu', 'wide')
REGION_BBOX = {'hu': BBOX, 'wide': WIDE_BBOX}


class Regional(tuple):
    """Map values of one field for every region, in REGIONS order (None where a region is not covered)."""


def region_crops(lats, lons, stride=1, wide_stride=1):
    """Crops of one model grid: the Hungarian map area always, the wide area where the grid reaches it."""
    out = {'hu': Crop(lats, lons, stride, BBOX)}
    try:
        out['wide'] = Crop(lats, lons, wide_stride, WIDE_BBOX)
    except ValueError:
        pass
    return out


def take_regions(crops, flat, ni, convert=lambda values: values):
    return Regional(convert(crops[r].take(flat, ni)) if r in crops else None for r in REGIONS)


def take2d_regions(crops, grid, convert=lambda values: values):
    return Regional(convert(crops[r].take2d(grid)) if r in crops else None for r in REGIONS)


def project(obj, region):
    """The same structure with every Regional replaced by the values of one region."""
    if isinstance(obj, Regional):
        return obj[REGIONS.index(region)]
    if isinstance(obj, dict):
        return {k: project(v, region) for k, v in obj.items()}
    if type(obj) is tuple:
        return tuple(project(v, region) for v in obj)
    return obj


def region_path(prefix, region):
    """out/ECMWF.map -> out/ECMWF-wide.map for the wide pack (the store job reads every *.map.json)."""
    if region == 'hu':
        return prefix
    return prefix[:-4] + '-' + region + '.map' if prefix.endswith('.map') else prefix + '-' + region


LAYER_VARIABLES = {'wind': ['u10', 'v10'], 'gust': ['gust'], 'temperature': ['t2m'], 'rain': ['rate'], 'cloud': ['tcc'],
                   'pressure': ['msl'], 'wind850': ['u850', 'v850']}
LAYER_UNITS = {'wind': ['m s-1', 'm s-1'], 'gust': ['m s-1'], 'temperature': ['degC'], 'rain': ['mm h-1'], 'cloud': ['%'],
               'pressure': ['hPa'], 'wind850': ['m s-1', 'm s-1']}
DIGITS = {'wind': 1, 'gust': 1, 'temperature': 1, 'rain': 2, 'cloud': 0, 'pressure': 1, 'wind850': 1}


class Crop:
    """Index window of a regular lat-lon grid inside BBOX, sampled every `stride` points.

    lats/lons: 1-D coordinates of the full grid in storage order (either direction).
    Output rows run north to south, columns west to east, as the map client expects.
    """

    def __init__(self, lats, lons, stride=1, bbox=BBOX):
        lats = [round(float(la), 6) for la in lats]
        lon_norm = [round(((float(lo) + 180) % 360) - 180, 6) for lo in lons]
        eps = 1e-6
        self.rows = [j for j, la in enumerate(lats) if bbox['south'] - eps <= la <= bbox['north'] + eps]
        self.cols = [i for i, lo in enumerate(lon_norm) if bbox['west'] - eps <= lo <= bbox['east'] + eps]
        if not self.rows or not self.cols:
            raise ValueError('A rács nem fedi a térkép területét.')
        self.rows.sort(key=lambda j: -lats[j])  # north first
        self.cols.sort(key=lambda i: lon_norm[i])
        self.rows, self.cols = self.rows[::stride], self.cols[::stride]
        self.lat = lats[self.rows[0]]
        self.lon = lon_norm[self.cols[0]]
        self.ny, self.nx = len(self.rows), len(self.cols)
        self.dy = round(abs(lats[self.rows[1]] - lats[self.rows[0]]), 6) if self.ny > 1 else 0.0
        self.dx = round(abs(lon_norm[self.cols[1]] - lon_norm[self.cols[0]]), 6) if self.nx > 1 else 0.0

    def take(self, flat, ni):
        """Values of a flat array (row-major, ni columns) inside the crop, north first."""
        return [flat[j * ni + i] for j in self.rows for i in self.cols]

    def take2d(self, grid):
        """Same for a 2-D array indexed [row][col]."""
        return [grid[j][i] for j in self.rows for i in self.cols]


def clean(values, digits, missing=None):
    out = []
    for v in values:
        if v is None:
            out.append(None); continue
        v = float(v)
        if (missing is not None and v == missing) or not math.isfinite(v) or abs(v) > 1e15:
            out.append(None)
        else:
            out.append(round(v, digits) + 0 if digits else int(round(v)))
    return out


class MapPack:
    def __init__(self, model, run, crop, region='hu'):
        self.model, self.run, self.crop, self.region = model, run, crop, region  # run: aware datetime
        self.fields = {}  # (layer, minutes) -> list of value arrays

    def add(self, layer, minutes, arrays):
        self.fields[(layer, minutes)] = [clean(a, DIGITS[layer]) for a in arrays]

    def build(self):
        """Returns (object bytes, catalog dict)."""
        run_id = self.run.strftime('%Y%m%d_%H%M')
        run_time = self.run.strftime('%Y-%m-%dT%H:%M:%SZ')
        blob, chunks, layers = bytearray(), {}, {}
        for (layer, minutes) in sorted(self.fields, key=lambda k: (k[0], k[1])):
            values = self.fields[(layer, minutes)]
            if all(v is None for a in values for v in a):
                continue
            c = self.crop
            valid = (self.run.timestamp() + minutes * 60)
            doc = {'model': self.model, 'layer': layer, 'run': run_id, 'runTime': run_time,
                   'validTime': dt.datetime.fromtimestamp(valid, dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.000Z'),
                   'minutes': minutes, 'nx': c.nx, 'ny': c.ny, 'lon': c.lon, 'lat': c.lat, 'dx': c.dx, 'dy': c.dy,
                   'variables': LAYER_VARIABLES[layer], 'units': LAYER_UNITS[layer], 'values': values, 'sources': []}
            data = gzip.compress(json.dumps(doc, separators=(',', ':')).encode(), 6)
            chunks.setdefault(layer, {})[str(minutes)] = [len(blob), len(data)]
            blob += data
            layers.setdefault(layer, {'times': [], 'variables': LAYER_VARIABLES[layer]})['times'].append(minutes)
        for d in layers.values():
            d['times'].sort()
        suffix = '' if self.region == 'hu' else '@' + self.region
        key = f'{self.model}{suffix}/{run_id}.bin'
        catalog = {'model': self.model, 'region': self.region, 'run': run_id, 'runTime': run_time, 'object': key, 'layers': layers,
                   'chunks': chunks, 'grid': {'nx': self.crop.nx, 'ny': self.crop.ny, 'dx': self.crop.dx, 'dy': self.crop.dy}}
        return bytes(blob), catalog


def write(path_prefix, blob, catalog):
    """Writes <prefix>.bin and <prefix>.json for the store job."""
    open(path_prefix + '.bin', 'wb').write(blob)
    json.dump(catalog, open(path_prefix + '.json', 'w'), separators=(',', ':'))
