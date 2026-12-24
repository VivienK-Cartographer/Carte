import numpy as np
import geopandas as gpd
from shapely.geometry import LineString, Polygon
from scipy.interpolate import splprep, splev

routes = gpd.read_file('/workspace/data/raw/periph_routes_2154.geojson')
perif = routes[routes['toponyme'].isin(['Boulevard Périphérique Intérieur', 'Boulevard Périphérique Extérieur'])]
print(perif[['toponyme']].assign(long=[round(l) for l in perif.length]))

def resample_closed(line, n):
    L = line.length
    d = np.arange(n) * (L / n)
    pts = np.array([(p.x, p.y) for p in (line.interpolate(x) for x in d)])
    i0 = int(np.argmax(pts[:, 1]))
    pts = np.roll(pts, -i0, axis=0)
    if pts[50, 0] - pts[0, 0] < 0:
        pts = pts[::-1]
        i0 = int(np.argmax(pts[:, 1]))
        pts = np.roll(pts, -i0, axis=0)
    return pts

N = 4000
curves = []
for geom in perif.geometry:
    if geom.geom_type == 'MultiLineString':
        geom = max(geom.geoms, key=lambda g: g.length)
    print('fermeture:', np.round(np.array(geom.coords[0]) - np.array(geom.coords[-1]), 2))
    curves.append(resample_closed(geom, N))
axis0 = np.mean(curves, axis=0)
print('axe moyen points:', axis0.shape)

x, y = axis0[:, 0], axis0[:, 1]
tck, _ = splprep([x, y], s=N * 25, per=True)
u = np.linspace(0, 1, N * 3, endpoint=False)
xs, ys = splev(u, tck)
dense = np.column_stack([xs, ys])

d = np.sqrt(((np.roll(dense, -1, axis=0) - dense) ** 2).sum(axis=1))
s_dense = np.concatenate([[0], np.cumsum(d)])[:-1]
L = s_dense[-1] + d[-1]
step = 5.0
s_new = np.arange(0, L, step)
x_new = np.interp(s_new, np.concatenate([s_dense, [L]]), np.concatenate([dense[:, 0], [dense[0, 0]]]), period=L)
y_new = np.interp(s_new, np.concatenate([s_dense, [L]]), np.concatenate([dense[:, 1], [dense[0, 1]]]), period=L)
pts = np.column_stack([x_new, y_new])

i0 = int(np.argmax(pts[:, 1]))
pts = np.roll(pts, -i0, axis=0)
s_new = np.arange(len(pts)) * step
if pts[50, 0] - pts[0, 0] < 0:
    pts = pts[::-1]
    i0 = int(np.argmax(pts[:, 1]))
    pts = np.roll(pts, -i0, axis=0)
    s_new = np.arange(len(pts)) * step

n = len(pts)
tx = (np.roll(pts, -1, axis=0) - np.roll(pts, 1, axis=0)) / (2 * step)
tx /= np.linalg.norm(tx, axis=1, keepdims=True)
C = pts.mean(axis=0)
n1 = np.column_stack([tx[:, 1], -tx[:, 0]])
if np.mean(np.sum(n1 * (pts - C), axis=1)) < 0:
    n1 = -n1
print('longueur axe (m):', round(n * step, 1), '| km0:', np.round(pts[0], 1), '| tangente km0:', np.round(tx[0], 3))
print('centre:', np.round(C, 1), '| sens horaire verifie (tx>0 au nord):', tx[0, 0] > 0)

samples = gpd.GeoDataFrame({'s': s_new, 'x': pts[:, 0], 'y': pts[:, 1], 'tx': tx[:, 0], 'ty': tx[:, 1], 'nx': n1[:, 0], 'ny': n1[:, 1]},
                           geometry=gpd.points_from_xy(pts[:, 0], pts[:, 1]), crs=2154)
samples.to_parquet('/workspace/data/axe_echantillons.parquet')
axis_line = LineString(np.vstack([pts, pts[:1]]))
gpd.GeoDataFrame({'nom': ['axe_peripherique']}, geometry=[axis_line], crs=2154).to_file('/workspace/data/axe_periph.geojson', driver='GeoJSON')
ring = Polygon(pts)
gpd.GeoDataFrame({'nom': ['anneau']}, geometry=[ring], crs=2154).to_file('/workspace/data/anneau_periph.geojson', driver='GeoJSON')
emprise = axis_line.buffer(18, cap_style=2, join_style=2)
gpd.GeoDataFrame({'nom': ['emprise_peripherique']}, geometry=[emprise], crs=2154).to_file('/workspace/data/emprise_periph.geojson', driver='GeoJSON')
print('sauvegardes OK | anneau valide:', ring.is_valid, '| aire anneau km2:', round(ring.area / 1e6, 1))
