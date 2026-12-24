import json, os, time, subprocess
import geopandas as gpd
from shapely.geometry import box

RAW = '/workspace/data/raw'
OUT = '/workspace/data/tiles'
os.makedirs(OUT, exist_ok=True)
DIST = 2200

routes = gpd.read_file(f'{RAW}/periph_routes_2154.geojson')
perif = routes[routes['toponyme'].isin(['Boulevard Périphérique Intérieur', 'Boulevard Périphérique Extérieur'])]
print('chaussees perif:', len(perif), 'longueurs:', [round(l) for l in perif.length], flush=True)
corridor = perif.geometry.union_all().buffer(DIST)
xmin, ymin, xmax, ymax = corridor.bounds
print('corridor bounds:', [round(v) for v in corridor.bounds], flush=True)

X0, Y0, T = 640000.0, 6854000.0, 2000.0
tiles = []
ix0 = int((xmin - X0) // T); ix1 = int((xmax - X0) // T) + 1
iy0 = int((ymin - Y0) // T); iy1 = int((ymax - Y0) // T) + 1
for ix in range(ix0, ix1 + 1):
    for iy in range(iy0, iy1 + 1):
        b = box(X0 + ix*T, Y0 + iy*T, X0 + (ix+1)*T, Y0 + (iy+1)*T)
        if b.intersects(corridor):
            tiles.append((ix, iy, b.bounds))
print('tuiles a telecharger:', len(tiles), flush=True)

BASE = 'https://data.geopf.fr/wfs/ows'
PROPS = 'geometrie,cleabs,usage_1,usage_2,nombre_d_etages,hauteur,nombre_de_logements'

def fetch(bbox, startindex):
    params = {
        'SERVICE': 'WFS', 'VERSION': '2.0.0', 'REQUEST': 'GetFeature',
        'TYPENAMES': 'BDTOPO_V3:batiment', 'OUTPUTFORMAT': 'application/json',
        'SRSNAME': 'EPSG:2154', 'COUNT': '5000', 'STARTINDEX': str(startindex),
        'BBOX': f'{bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]},EPSG:2154',
        'PROPERTYNAME': PROPS,
    }
    cmd = ['curl', '-s', '--max-time', '120', '--get', BASE]
    for k, v in params.items():
        cmd += ['--data-urlencode', f'{k}={v}']
    for attempt in range(4):
        r = subprocess.run(cmd, capture_output=True, text=True)
        try:
            d = json.loads(r.stdout)
            if 'features' in d:
                return d
        except Exception:
            pass
        print('  retry', attempt, 'startindex', startindex, str(r.stdout)[:150], flush=True)
        time.sleep(3)
    raise RuntimeError(f'echec WFS bbox={bbox} start={startindex}')

total = 0
for i, (ix, iy, bbox) in enumerate(tiles):
    out = f'{OUT}/tile_{ix}_{iy}.parquet'
    if os.path.exists(out):
        print(f'tuile {i} deja faite', flush=True)
        continue
    feats, start = [], 0
    while True:
        d = fetch(bbox, start)
        feats.extend(d['features'])
        matched = d.get('numberMatched', 0)
        returned = d.get('numberReturned', 0)
        start += returned
        if returned == 0 or start >= matched:
            break
    if feats:
        g = gpd.GeoDataFrame.from_features(feats, crs=2154)
        g = g[['cleabs', 'usage_1', 'usage_2', 'nombre_d_etages', 'hauteur', 'nombre_de_logements', 'geometry']]
        g.to_parquet(out)
        total += len(g)
    print(f'tuile {i+1}/{len(tiles)} ({ix},{iy}): {len(feats)} batiments', flush=True)
    time.sleep(0.3)
print('TERMINE. total batiments:', total, flush=True)
