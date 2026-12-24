import glob
import textwrap
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rc_context
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch, Polygon as MplPolygon
from matplotlib import patheffects
from itertools import combinations
from shapely import contains_xy

FOND, TEXTE, SECONDAIRE, ACCENT, FILET = '#FBF7ED', '#1C302B', '#356B61', '#AD4328', '#C2C9BB'
BLANC = '#F6F1E3'
CMAP = LinearSegmentedColormap.from_list('pauvrete', ['#E3DFD3', '#E30613'])
NORM = Normalize(vmin=0, vmax=5, clip=True)

rc = {
    'font.family': 'DejaVu Sans', 'text.color': TEXTE, 'axes.labelcolor': TEXTE,
    'figure.facecolor': FOND, 'axes.facecolor': FOND, 'savefig.facecolor': FOND,
    'legend.frameon': False,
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


attrs = pd.read_parquet('/workspace/data/batiments_table.parquet')[['cleabs', 'residentiel', 'densite']]
emprise = gpd.read_file('/workspace/data/emprise_periph.geojson').geometry.iloc[0]
axe = gpd.read_file('/workspace/data/axe_periph.geojson').geometry.iloc[0]

for L in (600, 1800):
    bande = axe.buffer(L)
    polys, couleurs, blancs = [], [], []
    for f in sorted(glob.glob('/workspace/data/tiles/tile_*.parquet')):
        g = gpd.read_parquet(f)
        if g.empty:
            continue
        c = g.geometry.centroid
        keep = contains_xy(bande, c.x.values, c.y.values)
        if not keep.any():
            continue
        g = g[keep]
        c = c[keep]
        g = g.merge(attrs, on='cleabs', how='left')
        for geom, res, den in zip(g.geometry, g['residentiel'], g['densite']):
            parties = [geom] if geom.geom_type == 'Polygon' else list(geom.geoms)
            for p in parties:
                if p.is_empty:
                    continue
                coords = np.array(p.simplify(0.4).exterior.coords)[:, :2]
                polys.append(coords)
                if res and np.isfinite(den):
                    couleurs.append(CMAP(NORM(den * 1000)))
                    blancs.append(False)
                else:
                    couleurs.append(None)
                    blancs.append(True)
        print(f'bande {L} m : {len(polys)} polygones cumulés', flush=True)
    couleurs = np.array(couleurs, dtype=object)
    blancs = np.array(blancs)
    print(f'bande {L} m : {len(polys)} polygones dont {(~blancs).sum()} colorés', flush=True)

    with rc_context(rc):
        fig = plt.figure(figsize=(10, 12.4))
        ax = fig.add_axes([0.055, 0.175, 0.89, 0.655])
        ax.set_aspect('equal')
        ax.axis('off')

        idx_blanc = np.where(blancs)[0]
        if len(idx_blanc):
            ax.add_collection(PolyCollection([polys[i] for i in idx_blanc],
                                             facecolor=BLANC, edgecolor='#D9D2C0', linewidths=0.08, zorder=2))
        idx_col = np.where(~blancs)[0]
        if len(idx_col):
            ax.add_collection(PolyCollection([polys[i] for i in idx_col],
                                             facecolor=list(couleurs[~blancs]), edgecolor='none', zorder=3))
        bx, by = bande.exterior.xy
        ax.plot(bx, by, ls=(0, (2, 3)), lw=1.0, color=FILET, zorder=4)
        geom_emp = [emprise] if emprise.geom_type == 'Polygon' else list(emprise.geoms)
        for p in geom_emp:
            ax.add_patch(MplPolygon(np.array(p.exterior.coords)[:, :2], closed=True,
                                    facecolor=TEXTE, edgecolor='none', zorder=5))
        xmin, ymin, xmax, ymax = bande.bounds
        ax.set_xlim(xmin - 150, xmax + 150)
        ax.set_ylim(ymin - 150, ymax + 150)

        fig.text(0.055, 0.972, 'Pauvreté au pied du Périphérique', fontsize=30,
                 family='DejaVu Serif', va='top')
        sous_titre = (
            textwrap.fill(f'Bâti de la bande de {L} m de chaque côté du périphérique. Bâti résidentiel coloré selon la densité de pauvreté : ménages pauvres pour 1 000 m² de surface de plancher résidentielle.', 95)
            + '\n' + textwrap.fill('Bâti non résidentiel ou sans donnée en blanc-cassé ; emprise routière du périphérique en sombre.', 95)
        )
        fig.text(0.055, 0.928, sous_titre, fontsize=12, va='top', linespacing=1.35)
        fig.legend(handles=[Patch(facecolor=BLANC, edgecolor='#D9D2C0', label='Bâti non résidentiel ou sans donnée'),
                            Patch(facecolor=TEXTE, label='Emprise routière du périphérique')],
                   loc='upper left', bbox_to_anchor=(0.055, 0.858), ncol=2, fontsize=10)

        cax = fig.add_axes([0.055, 0.128, 0.55, 0.014])
        cb = fig.colorbar(ScalarMappable(norm=NORM, cmap=CMAP), cax=cax, orientation='horizontal', extend='max')
        cb.set_label('Ménages pauvres pour 1 000 m² de surface de plancher (échelle saturée à 5)', fontsize=9)
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=8, colors=TEXTE)

        source = (
            textwrap.fill('Source : Insee, Filosofi 2021, carreaux de 200 m ; IGN, BD TOPO. Surface de plancher : emprise au sol × nombre d’étages (approximation par la hauteur du bâtiment si le nombre d’étages est absent).', 120)
            + '\n' + textwrap.fill('Densité : ménages pauvres du carreau alloués au bâtiment résidentiel, rapportés à sa surface de plancher.', 120)
        )
        fig.text(0.055, 0.075, source, fontsize=9, va='top', linespacing=1.4)

        try:
            verifier_textes(fig)
            print(f'controle textes OK (carte {L} m)', flush=True)
        except ValueError as e:
            print(f'CONTROLE TEXTES CARTE {L} M :\n{e}', flush=True)

        out = f'/workspace/output/carte_bati_pauvrete_{L}m.png'
        fig.savefig(out, dpi=300, facecolor=FOND)
        plt.close(fig)
        print('carte écrite:', out, flush=True)
