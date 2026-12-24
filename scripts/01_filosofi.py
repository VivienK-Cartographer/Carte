import pandas as pd
import geopandas as gpd
import pyarrow.parquet as pq
from pyproj import Transformer
from shapely.geometry import box

SRC = '/workspace/data/filosofi_2021_200m.parquet'
t3035 = Transformer.from_crs(4326, 3035, always_xy=True)
t2154 = Transformer.from_crs(4326, 2154, always_xy=True)
lons = [2.15, 2.70, 2.70, 2.15]
lats = [48.70, 48.70, 49.00, 49.00]
xs, ys = t3035.transform(lons, lats)
BX = box(min(xs), min(ys), max(xs), max(ys))
xs2, ys2 = t2154.transform(lons, lats)
B2154 = (min(xs2), min(ys2), max(xs2), max(ys2))
print('bbox 3035:', BX.bounds)
print('bbox 2154:', B2154)

pf = pq.ParquetFile(SRC)
frames = []
cols = None
for i in range(pf.metadata.num_row_groups):
    tb = pf.read_row_group(i)
    cols = tb.column_names
    df = tb.to_pandas()
    bb = df['bbox']
    mask = (bb.map(lambda b: not (b['xmax'] < BX.bounds[0] or b['xmin'] > BX.bounds[2]
                                 or b['ymax'] < BX.bounds[1] or b['ymin'] > BX.bounds[3])))
    df = df[mask]
    if len(df):
        frames.append(df)
    print(f'row group {i+1}/{pf.metadata.num_row_groups}: {mask.sum()} carreaux dans la zone', flush=True)

full = pd.concat(frames, ignore_index=True)
print('total zone:', len(full), 'ind:', full['ind'].sum(), 'men:', full['men'].sum(), 'men_pauv:', full['men_pauv'].sum())
gdf = gpd.GeoDataFrame(full.drop(columns=['bbox']), geometry=gpd.GeoSeries.from_wkb(full['geometry']), crs=3035)
gdf = gdf.to_crs(2154)
gdf = gdf.cx[B2154[0]:B2154[2], B2154[1]:B2154[3]].copy()
print('apres reprojection:', len(gdf))
gdf.to_parquet('/workspace/data/filosofi_gp.parquet')
print(gdf.drop(columns='geometry').describe().loc[['count','mean','sum']].to_string() if False else '')
print('OK sauvegarde', len(gdf))
