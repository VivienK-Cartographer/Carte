import glob
import numpy as np
import pandas as pd
import geopandas as gpd
from scipy.spatial import cKDTree

tiles = sorted(glob.glob('/workspace/data/tiles/tile_*.parquet'))
print('tuiles:', len(tiles), flush=True)
frames, seen = [], set()
for i, f in enumerate(tiles):
    g = gpd.read_parquet(f)
    g = g.drop_duplicates('cleabs')
    g = g[~g['cleabs'].isin(seen)]
    seen.update(g['cleabs'])
    g['area'] = g.geometry.area
    c = g.geometry.centroid
    g['x'], g['y'] = c.x.values, c.y.values
    frames.append(g[['cleabs', 'usage_1', 'usage_2', 'nombre_d_etages', 'hauteur',
                     'nombre_de_logements', 'area', 'x', 'y']])
    if (i + 1) % 15 == 0:
        print(f'  {i+1}/{len(tiles)} tuiles lues', flush=True)
df = pd.concat(frames, ignore_index=True)
print('batiments consolidates:', len(df), 'cleabs uniques:', df['cleabs'].nunique(), flush=True)
print('usage_1:', df['usage_1'].value_counts(dropna=False).to_dict(), flush=True)

df['residentiel'] = df['usage_1'].eq('Résidentiel')
etages_ok = df['nombre_d_etages'].where(df['nombre_d_etages'] >= 1)
etages_defaut = pd.Series(np.where(df['hauteur'] > 0, np.maximum(1, np.round(df['hauteur'] / 3)), 1), index=df.index)
df['etages'] = etages_ok.fillna(etages_defaut)
df['sp'] = df['area'] * df['etages']
print('residentiels:', int(df['residentiel'].sum()), '| surface de plancher totale (ha):',
      round(df.loc[df['residentiel'], 'sp'].sum() / 1e4), flush=True)

grid = gpd.read_parquet('/workspace/data/filosofi_gp.parquet')[['idcar_200m', 'ind', 'men', 'men_pauv', 'geometry']]
pts = gpd.GeoDataFrame(df[['cleabs', 'x', 'y']], geometry=gpd.points_from_xy(df['x'], df['y']), crs=2154)
j = gpd.sjoin(pts, grid, predicate='intersects')
j = j.drop_duplicates('cleabs')
df = df.merge(j[['cleabs', 'idcar_200m', 'ind', 'men', 'men_pauv']], on='cleabs', how='left')
print('batiments avec carreau Filosofi:', int(df['idcar_200m'].notna().sum()), flush=True)

res = df['residentiel'] & df['idcar_200m'].notna()
sp_c = df[res].groupby('idcar_200m')['sp'].sum()
df['sp_c'] = df['idcar_200m'].map(sp_c)
valid = res & (df['sp_c'] > 0) & (df['men'] > 0) & (df['sp'] > 0)
share = df['sp'] / df['sp_c']
df['ind_b'] = np.where(valid, df['ind'] * share, np.nan)
df['men_b'] = np.where(valid, df['men'] * share, np.nan)
df['men_pauv_b'] = np.where(valid, df['men_pauv'] * share, np.nan)
df['taux_c'] = np.where(valid, df['men_pauv'] / df['men'], np.nan)
df['densite'] = np.where(valid, df['men_pauv_b'] / df['sp'], np.nan)
print('residentiels avec donnees:', int(valid.sum()), '| ind alloue total:', round(df['ind_b'].sum()), flush=True)

dep = gpd.read_file('/workspace/data/raw/departements_2154.geojson')[['code', 'nom', 'geometry']]
jd = gpd.sjoin(pts[['cleabs', 'geometry']], dep, predicate='intersects').drop_duplicates('cleabs')
df = df.merge(jd[['cleabs', 'code', 'nom']].rename(columns={'code': 'dept', 'nom': 'dept_nom'}), on='cleabs', how='left')
print('repartition departementale:', df['dept'].value_counts().to_dict(), flush=True)

ax = gpd.read_parquet('/workspace/data/axe_echantillons.parquet')
tree = cKDTree(np.column_stack([ax['x'].values, ax['y'].values]))
mask_res = df['residentiel'].values
q = df.loc[mask_res, ['x', 'y']].values
dist, idx = tree.query(q)
P = ax[['x', 'y']].values[idx]
N = ax[['nx', 'ny']].values[idx]
cross = ((q - P) * N).sum(axis=1)
df['s_b'] = np.nan
df['cross_b'] = np.nan
df['dist_axe'] = np.nan
df.loc[mask_res, 's_b'] = ax['s'].values[idx]
df.loc[mask_res, 'cross_b'] = cross
df.loc[mask_res, 'dist_axe'] = dist

df.to_parquet('/workspace/data/batiments_table.parquet')
print('sauvegarde batiments_table.parquet OK |', len(df), 'lignes', flush=True)
print('residentiels dans la bande 1800m:', int((mask_res & (np.abs(df['cross_b']) <= 1800)).sum()), flush=True)
print('residentiels avec donnees dans la bande 1800m:',
      int((mask_res & (np.abs(df['cross_b']) <= 1800) & df['ind_b'].notna()).sum()), flush=True)
