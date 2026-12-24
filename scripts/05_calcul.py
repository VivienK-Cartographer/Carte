import numpy as np
import pandas as pd
import geopandas as gpd
from scipy import sparse

df = pd.read_parquet('/workspace/data/batiments_table.parquet')
ax = gpd.read_parquet('/workspace/data/axe_echantillons.parquet')
L_axis = len(ax) * 5.0
N_pos = int(round(L_axis / 100))
ds = L_axis / N_pos
s_pos = np.arange(N_pos) * ds
print(f'axe: {L_axis:.0f} m | {N_pos} positions de {ds:.1f} m', flush=True)

mask = df['residentiel'] & df['ind_b'].notna() & (df['cross_b'].abs() <= 1800) & df['s_b'].notna()
b = df[mask]
s_b = b['s_b'].values
cross = b['cross_b'].values
pop = b['ind_b'].values
taux = b['taux_c'].values
dept = b['dept'].values
n_b = len(b)
print('batiments residentials avec donnees (bande 1800 m):', n_b, flush=True)

base = np.floor(s_b / ds).astype(int)
cand = (base[:, None] + np.arange(-4, 5)[None, :]) % N_pos
d = np.abs(s_b[:, None] - cand * ds)
d = np.minimum(d, L_axis - d)
ok = d <= 300.0
rows = cand[ok]
cols = np.broadcast_to(np.arange(n_b)[:, None], cand.shape)[ok]
print('adhesions batiment-position:', len(rows), flush=True)

DEPTS = ['75', '92', '93', '94']
results = {}
for L in (600, 1800):
    extra = (cross > 0) & (cross <= L)
    intra = (cross < 0) & (cross >= -L)
    me = extra[cols]
    mi = intra[cols]
    A_e = sparse.coo_matrix((np.ones(me.sum()), (rows[me], cols[me])), shape=(N_pos, n_b)).tocsr()
    A_i = sparse.coo_matrix((np.ones(mi.sum()), (rows[mi], cols[mi])), shape=(N_pos, n_b)).tocsr()

    popE, numE = A_e @ pop, A_e @ (pop * taux)
    popI, numI = A_i @ pop, A_i @ (pop * taux)
    with np.errstate(invalid='ignore', divide='ignore'):
        rateE, rateI = numE / popE, numI / popI
    gap = (rateE - rateI) * 100
    valid = (popE >= 100) & (popI >= 100)
    gap_f = np.where(valid, gap, 0.0)

    i_b = np.round(s_b / ds).astype(int) % N_pos
    with np.errstate(invalid='ignore'):
        r_b = np.where(cross > 0, taux - rateI[i_b], rateE[i_b] - taux) * 100
    in_band = extra | intra
    scat = in_band & np.isfinite(r_b)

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
            out = (T0 * S2 - T1 * S1) / denom
        return out

    W0 = ((popE + popI) * valid)[None, :]
    fit0 = fit_loess(W0, gap_f)[0]

    rng = np.random.default_rng(20211)
    R = 500
    fits = np.full((R, N_pos), np.nan)
    for r in range(R):
        w = rng.poisson(1.0, n_b)
        pr = pop * w
        pE, nE = A_e @ pr, A_e @ (pr * taux)
        pI, nI = A_i @ pr, A_i @ (pr * taux)
        with np.errstate(invalid='ignore', divide='ignore'):
            g_r = ((nE / pE) - (nI / pI)) * 100
        v_r = (pE >= 100) & (pI >= 100)
        W_r = ((pE + pI) * v_r)[None, :]
        fits[r] = fit_loess(W_r, np.where(v_r, g_r, 0.0))[0]
    p5, p25, p75, p95 = [np.nanpercentile(fits, q, axis=0) for q in (5, 25, 75, 95)]

    results[L] = dict(s_pos=s_pos, gap=gap, valid=valid, rateE=rateE, rateI=rateI,
                      popE=popE, popI=popI, fit=fit0, lo90=p5, hi90=p95, lo50=p25, hi50=p75,
                      dept_pos=dept_pos,
                      scat_s=s_b[scat], scat_r=r_b[scat], scat_pop=pop[scat], scat_dept=dept[scat],
                      scat_cross=cross[scat])
    print(f'bande {L} m: positions valides {valid.sum()}/{N_pos} | ecart moyen {np.nanmean(gap[valid]):.1f} points | '
          f'mini {np.nanmin(gap[valid]):.1f} | maxi {np.nanmax(gap[valid]):.1f}', flush=True)
    print('  departements extra-muros par position:', pd.Series(dept_pos).value_counts().to_dict(), flush=True)
    print('  points de nuage:', scat.sum(), flush=True)
    out = pd.DataFrame({'km': s_pos / 1000, 'ecart_points': gap, 'taux_extra': rateE * 100,
                        'taux_intra': rateI * 100, 'pop_extra': popE, 'pop_intra': popI,
                        'valide': valid, 'dept_extra': dept_pos, 'fit': fit0,
                        'lo90': p5, 'hi90': p95, 'lo50': p25, 'hi50': p75})
    out.to_csv(f'/workspace/data/resultats_bande_{L}m.csv', index=False)

np.save('/workspace/data/resultats.npy', results, allow_pickle=True)
print('resultats sauvegardes', flush=True)
