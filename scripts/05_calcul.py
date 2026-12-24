import numpy as np
import pandas as pd
import geopandas as gpd
from scipy import sparse
from scipy.spatial import cKDTree

df = pd.read_parquet('/workspace/data/batiments_table.parquet')
ax = gpd.read_parquet('/workspace/data/axe_echantillons.parquet')
L_axis = len(ax) * 5.0
N_pos = int(round(L_axis / 100))
ds = L_axis / N_pos
s_pos = np.arange(N_pos) * ds

mask = df['residentiel'] & df['ind_b'].notna() & (df['cross_b'].abs() <= 1800) & df['s_b'].notna()
b = df[mask]
s_b = b['s_b'].values
cross = b['cross_b'].values
pop = b['ind_b'].values
taux = b['taux_c'].values
dept = b['dept'].values
n_b = len(b)

base = np.floor(s_b / ds).astype(int)
cand = (base[:, None] + np.arange(-4, 5)[None, :]) % N_pos
d = np.abs(s_b[:, None] - cand * ds)
d = np.minimum(d, L_axis - d)
ok = d <= 300.0
rows = cand[ok]
cols = np.broadcast_to(np.arange(n_b)[:, None], cand.shape)[ok]

# Carreaux Filosofi : un point par carreau, projeté du centre sur l'axe
grid = gpd.read_parquet('/workspace/data/filosofi_gp.parquet')[['idcar_200m', 'ind', 'men', 'men_pauv', 'geometry']]
cent = grid.geometry.centroid
grid = grid.assign(x=cent.x.values, y=cent.y.values)
dep = gpd.read_file('/workspace/data/raw/departements_2154.geojson')[['code', 'geometry']]
jc = gpd.sjoin(gpd.GeoDataFrame(grid[['idcar_200m']], geometry=cent, crs=2154), dep, predicate='intersects')
jc = jc.drop_duplicates('idcar_200m')
grid = grid.merge(jc[['idcar_200m', 'code']].rename(columns={'code': 'dept'}), on='idcar_200m', how='left')
tree = cKDTree(np.column_stack([ax['x'].values, ax['y'].values]))
q = grid[['x', 'y']].values
_, idx = tree.query(q)
P = ax[['x', 'y']].values[idx]
N = ax[['nx', 'ny']].values[idx]
grid['s_c'] = ax['s'].values[idx]
grid['cross_c'] = ((q - P) * N).sum(axis=1)
grid['taux_c'] = np.where(grid['men'] > 0, grid['men_pauv'] / grid['men'], np.nan)
print('carreaux:', len(grid), flush=True)

DEPTS = ['75', '92', '93', '94']
results = {}
for L in (600, 1800):
    extra = (cross > 0) & (cross <= L)
    intra = (cross < 0) & (cross >= -L)
    me, mi = extra[cols], intra[cols]
    A_e = sparse.coo_matrix((np.ones(me.sum()), (rows[me], cols[me])), shape=(N_pos, n_b)).tocsr()
    A_i = sparse.coo_matrix((np.ones(mi.sum()), (rows[mi], cols[mi])), shape=(N_pos, n_b)).tocsr()

    popE, numE = A_e @ pop, A_e @ (pop * taux)
    popI, numI = A_i @ pop, A_i @ (pop * taux)
    with np.errstate(invalid='ignore', divide='ignore'):
        rateE, rateI = numE / popE, numI / popI
        lr = np.log(rateE) - np.log(rateI)
    valid = (popE >= 100) & (popI >= 100) & (rateE > 0) & (rateI > 0)
    lr_f = np.where(valid, lr, 0.0)

    popE_d = np.column_stack([A_e @ (pop * (dept == dd)) for dd in DEPTS])
    tot_d = popE_d.sum(axis=1)
    dept_pos = np.array(DEPTS)[np.argmax(popE_d, axis=1)]
    idx_ok = np.where(tot_d > 0)[0]
    for j in np.where(tot_d == 0)[0]:
        dists = np.minimum(np.abs(idx_ok - j), N_pos - np.abs(idx_ok - j))
        dept_pos[j] = dept_pos[idx_ok[np.argmin(dists)]]

    h = 1500.0
    D = s_pos[None, :] - s_pos[:, None]
    D = (D + L_axis / 2) % L_axis - L_axis / 2
    K = np.exp(-0.5 * (D / h) ** 2)
    M1, M2 = K * D, K * D * D

    def fit_loess(W, gaps):
        S0, S1, S2 = W @ K.T, W @ M1.T, W @ M2.T
        WG = W * gaps[None, :]
        T0, T1 = WG @ K.T, WG @ M1.T
        denom = S0 * S2 - S1 ** 2
        with np.errstate(invalid='ignore', divide='ignore'):
            return (T0 * S2 - T1 * S1) / denom

    W0 = ((popE + popI) * valid)[None, :]
    fit0 = fit_loess(W0, lr_f)[0]

    rng = np.random.default_rng(20211)
    R = 500
    fits = np.full((R, N_pos), np.nan)
    for r in range(R):
        w = rng.poisson(1.0, n_b)
        pr = pop * w
        pE, nE = A_e @ pr, A_e @ (pr * taux)
        pI, nI = A_i @ pr, A_i @ (pr * taux)
        with np.errstate(invalid='ignore', divide='ignore'):
            lr_r = np.log(nE / pE) - np.log(nI / pI)
        v_r = (pE >= 100) & (pI >= 100) & (nE > 0) & (nI > 0)
        W_r = ((pE + pI) * v_r)[None, :]
        fits[r] = fit_loess(W_r, np.where(v_r, lr_r, 0.0))[0]
    p5, p25, p75, p95 = [np.nanpercentile(fits, q_, axis=0) for q_ in (5, 25, 75, 95)]

    # Nuage par carreau
    mc = (grid['cross_c'].abs() <= L) & (grid['men'] > 0) & (grid['ind'] > 0) & (grid['taux_c'] > 0)
    gc = grid[mc]
    i_c = np.round(gc['s_c'].values / ds).astype(int) % N_pos
    with np.errstate(invalid='ignore', divide='ignore'):
        val_c = np.where(gc['cross_c'].values > 0,
                         np.log(gc['taux_c'].values) - np.log(rateI[i_c]),
                         np.log(rateE[i_c]) - np.log(gc['taux_c'].values))
    keep = np.isfinite(val_c)
    gc = gc[keep]
    val_c = val_c[keep]

    results[L] = dict(s_pos=s_pos, lr=lr, valid=valid, rateE=rateE, rateI=rateI,
                      popE=popE, popI=popI, fit=fit0, lo90=p5, hi90=p95, lo50=p25, hi50=p75,
                      dept_pos=dept_pos,
                      car_s=gc['s_c'].values, car_v=val_c, car_pop=gc['ind'].values,
                      car_dept=gc['dept'].values, car_cross=gc['cross_c'].values)
    ratio = np.exp(lr[valid])
    print(f'bande {L} m: valides {valid.sum()}/{N_pos} | ratio mediane {np.median(ratio):.2f} | '
          f'ratio min {ratio.min():.2f} max {ratio.max():.2f} | log|max| {np.abs(lr[valid]).max():.2f}', flush=True)
    print(f'  carreaux dans le nuage: {len(gc)} | log|v| p99 {np.percentile(np.abs(val_c),99):.2f} max {np.abs(val_c).max():.2f}', flush=True)
    out = pd.DataFrame({
        'km': s_pos / 1000, 'log_ratio': lr, 'ratio_extra_sur_intra': np.exp(lr),
        'ecart_relatif_pct': (np.exp(lr) - 1) * 100,
        'taux_extra_pct': rateE * 100, 'taux_intra_pct': rateI * 100,
        'pop_extra': popE, 'pop_intra': popI, 'valide': valid, 'dept_extra': dept_pos,
        'fit_log_ratio': fit0, 'fit_ratio': np.exp(fit0), 'fit_relatif_pct': (np.exp(fit0) - 1) * 100,
        'lo90_log': p5, 'hi90_log': p95, 'lo50_log': p25, 'hi50_log': p75})
    out.to_csv(f'/workspace/data/resultats_bande_{L}m.csv', index=False)

np.save('/workspace/data/resultats_rel.npy', results, allow_pickle=True)
print('resultats_rel sauvegardes', flush=True)
