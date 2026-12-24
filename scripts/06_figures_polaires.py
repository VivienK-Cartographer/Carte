import textwrap
import numpy as np
import geopandas as gpd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rc_context
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon as MplPolygon
from cycler import cycler
from itertools import combinations

FOND, TEXTE, SECONDAIRE, ACCENT, FILET = '#FBF7ED', '#1C302B', '#356B61', '#AD4328', '#C2C9BB'
DEPT_COULEURS = {'92': '#356B61', '93': '#7A5C88', '94': '#AD4328', '75': '#8C918A'}
DEPT_NOMS = {'92': 'Hauts-de-Seine', '93': 'Seine-Saint-Denis', '94': 'Val-de-Marne', '75': 'Paris, au-delà de l’axe'}
SCALE = 3200.0
ALPHA_CARREAU = 0.125
TICKS = [(-1.0, '+100 %'), (-0.5, '+50 %'), (-0.3, '+30 %'), (-0.2, '+20 %'), (-0.1, '+10 %'),
         (0.0, '0 %'), (0.1, '+10 %'), (0.25, '+25 %'), (0.5, '+50 %'), (1.0, '+100 %')]

rc = {
    'font.family': 'DejaVu Sans', 'text.color': TEXTE, 'axes.labelcolor': TEXTE,
    'axes.edgecolor': FILET, 'xtick.color': TEXTE, 'ytick.color': TEXTE,
    'figure.facecolor': FOND, 'axes.facecolor': FOND, 'savefig.facecolor': FOND,
    'axes.prop_cycle': cycler(color=[SECONDAIRE, ACCENT, TEXTE]), 'legend.frameon': False,
}


def verifier_textes(fig, marge_pt=1):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.text import Text
    canevas_initial = fig.canvas
    try:
        canevas = FigureCanvasAgg(fig)
        canevas.draw()
        rendu = canevas.get_renderer()
        demi_marge = rendu.points_to_pixels(marge_pt / 2)
        boites, erreurs = [], []
        ignorer = set()
        for ax in fig.axes:
            for axe in (ax.xaxis, ax.yaxis):
                axe_affiche = ax.axison and axe.get_visible()
                visibles = set(axe._update_ticks()) if axe_affiche else set()
                for graduation in (*axe.majorTicks, *axe.minorTicks):
                    if graduation not in visibles or not graduation.get_visible():
                        ignorer.update((graduation.label1, graduation.label2))
                if not axe_affiche:
                    ignorer.update((axe.label, axe.offsetText))
        for texte in fig.findobj(Text):
            if texte in ignorer or not texte.get_visible():
                continue
            if texte.axes is not None and not texte.axes.get_visible():
                continue
            libelle = texte.get_text().strip()
            if not libelle:
                continue
            boite = texte.get_window_extent(rendu)
            if boite.width <= 1 or boite.height <= 1:
                continue
            if not all(fig.bbox.contains(*coin) for coin in boite.get_points()):
                erreurs.append(f'Hors cadre : « {libelle} »')
            boites.append((libelle, boite.padded(demi_marge)))
        for (nom_a, boite_a), (nom_b, boite_b) in combinations(boites, 2):
            if boite_a.overlaps(boite_b):
                erreurs.append(f'Espacement à revoir : « {nom_a} » / « {nom_b} »')
        if erreurs:
            raise ValueError('\n'.join(erreurs))
    finally:
        fig.set_canvas(canevas_initial)


def to_linear(x):
    x = np.asarray(x, dtype=float)
    return np.sign(x) * (np.exp(np.abs(x)) - 1)


ax_g = gpd.read_parquet('/workspace/data/axe_echantillons.parquet')
P = ax_g[['x', 'y']].values
L_axis = len(ax_g) * 5.0
C = P.mean(axis=0)
vec = P - C
rho = np.linalg.norm(vec, axis=1)
U = vec / rho[:, None]
step = L_axis / len(ax_g)


def interp1(values, s_q):
    pos = (np.asarray(s_q) % L_axis) / step
    i0 = np.floor(pos).astype(int) % len(values)
    i1 = (i0 + 1) % len(values)
    w = pos - np.floor(pos)
    return values[i0] * (1 - w) + values[i1] * w


def interp2(values, s_q):
    pos = (np.asarray(s_q) % L_axis) / step
    i0 = np.floor(pos).astype(int) % len(values)
    i1 = (i0 + 1) % len(values)
    w = (pos - np.floor(pos))[:, None]
    return values[i0] * (1 - w) + values[i1] * w


def map_xy(s_q, v):
    r = interp1(rho, s_q) + np.asarray(v) * SCALE
    u = interp2(U, s_q)
    u = u / np.linalg.norm(u, axis=1, keepdims=True)
    return C + u * r[:, None]


def ring_xy(v):
    return C + U * (rho + v * SCALE)[:, None]


def fill_nan(y, reference):
    y = np.asarray(y, dtype=float).copy()
    y[~np.isfinite(y)] = reference[~np.isfinite(y)]
    return y


results = np.load('/workspace/data/resultats_rel.npy', allow_pickle=True).item()
cible = np.array([np.cos(np.deg2rad(100)), np.sin(np.deg2rad(100))])
i_tick = int(np.argmax(U @ cible))

for L in (600, 1800):
    r = results[L]
    s_pos = r['s_pos']
    N_pos = len(s_pos)
    valid = r['valid']
    idx_ok = np.where(valid)[0]
    ecart = np.abs(np.arange(N_pos)[:, None] - idx_ok[None, :])
    dist_ok = np.minimum(ecart, N_pos - ecart).min(axis=1)
    trace_ok = dist_ok * (L_axis / N_pos) <= 750
    fit = to_linear(fill_nan(r['fit'], r['fit']))
    lo90 = to_linear(fill_nan(r['lo90'], r['fit'])); hi90 = to_linear(fill_nan(r['hi90'], r['fit']))
    lo50 = to_linear(fill_nan(r['lo50'], r['fit'])); hi50 = to_linear(fill_nan(r['hi50'], r['fit']))
    dept_pos = r['dept_pos']

    with rc_context(rc):
        fig = plt.figure(figsize=(10, 13.5))
        ax = fig.add_axes([0.055, 0.145, 0.89, 0.590])
        ax.set_aspect('equal')
        ax.axis('off')

        for v, _ in TICKS:
            if v == 0.0:
                continue
            xy = ring_xy(v)
            ax.plot(np.r_[xy[:, 0], xy[0, 0]], np.r_[xy[:, 1], xy[0, 1]],
                    ls=(0, (2, 3)), lw=0.8, color=FILET, zorder=1)

        for (bas, haut, alpha) in ((lo90, hi90, 0.13), (lo50, hi50, 0.25)):
            debut = None
            for j in range(N_pos + 1):
                ok = j < N_pos and trace_ok[j]
                if ok and debut is None:
                    debut = j
                if (not ok) and debut is not None:
                    seg = np.arange(debut, j)
                    if len(seg) > 2:
                        ss = np.r_[s_pos[seg], s_pos[seg][::-1]]
                        vv = np.r_[haut[seg], bas[seg][::-1]]
                        ax.add_patch(MplPolygon(map_xy(ss, vv), closed=True, facecolor=SECONDAIRE,
                                                edgecolor='none', alpha=alpha, zorder=2))
                    debut = None

        pts_zero = np.vstack([P, P[:1]])
        ax.plot(pts_zero[:, 0], pts_zero[:, 1], color='#111111', lw=1.2, ls='-', zorder=3)

        car_s, car_v, car_pop, car_dept = r['car_s'], r['car_v'], r['car_pop'], r['car_dept']
        keep = np.abs(car_v) <= np.log(2.0)
        xy = map_xy(car_s[keep], to_linear(car_v[keep]))
        ax.scatter(xy[:, 0], xy[:, 1], s=0.06 * car_pop[keep] + 1,
                   c=[DEPT_COULEURS.get(d, FILET) for d in car_dept[keep]],
                   alpha=ALPHA_CARREAU, linewidths=0, zorder=4)
        print(f'bande {L} m : {keep.sum()}/{len(keep)} carreaux observes representes', flush=True)

        segments, colors = [], []
        for j in range(N_pos):
            k = (j + 1) % N_pos
            if not (trace_ok[j] and trace_ok[k]):
                continue
            ss = np.array([s_pos[j], s_pos[j] + (L_axis / N_pos)])
            segments.append(map_xy(ss, np.array([fit[j], fit[k]])))
            colors.append(DEPT_COULEURS.get(dept_pos[j], FILET))
        ax.add_collection(LineCollection(segments, colors=colors, linewidths=2.4, zorder=5))

        for v, label in TICKS:
            pos = ring_xy(v)[i_tick] + U[i_tick] * 120
            ax.text(pos[0], pos[1], label, fontsize=9, ha='center', va='center', color=TEXTE)

        ax.text(C[0], C[1] + 600, 'Vers le centre :\nplus de pauvreté\nintra-muros.',
                fontsize=10, ha='center', va='center')
        ax.text(C[0], C[1] - 600, 'Vers l’extérieur :\nplus de pauvreté\nextra-muros.',
                fontsize=10, ha='center', va='center')

        all_xy = np.vstack([P, ring_xy(1.0), ring_xy(-1.0)])
        ax.set_xlim(all_xy[:, 0].min() - 300, all_xy[:, 0].max() + 300)
        ax.set_ylim(all_xy[:, 1].min() - 300, all_xy[:, 1].max() + 300)

        fig.text(0.055, 0.975, 'Pauvreté extra-muros versus intra-muros :\n'
                 'écart relatif le long du Périphérique parisien\n'
                 f'(bande de {L} m de chaque côté, échelle linéaire %)',
                 fontsize=24, family='DejaVu Serif', va='top', linespacing=1.25)
        fig.text(0.055, 0.872, textwrap.fill(
            f'Bande de {L} m de chaque côté ; anneau noir = écart nul, il épouse le tracé du périphérique.', 95),
            fontsize=12, va='top', linespacing=1.35)

        handles = [Line2D([0], [0], color=DEPT_COULEURS[d], lw=2.4, label=DEPT_NOMS[d]) for d in ('92', '93', '94', '75')]
        handles += [Patch(facecolor=SECONDAIRE, alpha=0.13, label='Bootstrap 90 %'),
                    Patch(facecolor=SECONDAIRE, alpha=0.25, label='Bootstrap 50 %')]
        fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.055, 0.825),
                   ncol=2, fontsize=10, handlelength=2.2, columnspacing=1.6)
        taille_handles = [plt.scatter([], [], s=0.06 * n + 1, c='#8C918A', alpha=ALPHA_CARREAU,
                                      label=f'{n:,} habitants'.replace(',', ' ')) for n in (1000, 3000)]
        fig.legend(handles=taille_handles, loc='upper left', bbox_to_anchor=(0.055, 0.768),
                   ncol=2, fontsize=10, scatterpoints=1, handletextpad=0.4)

        source = (
            textwrap.fill('Source : Insee, Filosofi 2021, carreaux de 200 m ; IGN, BD TOPO. Calculs par désagrégation sur le bâti résidentiel.', 120)
            + '\n' + textwrap.fill('Courbe : régression locale pondérée (noyau gaussien, 600 m), colorée par département extra-muros. Points : un par carreau observé, projeté de son centre sur l’axe, surface ∝ population, très semi-transparents, couleur = département.', 120)
            + '\n' + textwrap.fill('Champ : positions tous les 100 m, fenêtres de 600 m, au moins 100 habitants estimés de chaque côté. Cônes : bootstrap 50 % et 90 %. Échelle linéaire en % d’écart de chaque rive par rapport à l’autre (intérieur : intra/extra ; extérieur : extra/intra) ; ratios au-delà de 2 ou 0,5 non représentés.', 120)
        )
        fig.text(0.055, 0.120, source, fontsize=9, va='top', linespacing=1.4)

        try:
            verifier_textes(fig)
            print(f'controle textes OK (bande {L} m)', flush=True)
        except ValueError as e:
            print(f'CONTROLE TEXTES BANDE {L} M :\n{e}', flush=True)

        out = f'/workspace/output/ecart_pauvrete_polaire_{L}m.png'
        fig.savefig(out, dpi=300, facecolor=FOND)
        plt.close(fig)
        print('figure écrite:', out, flush=True)
