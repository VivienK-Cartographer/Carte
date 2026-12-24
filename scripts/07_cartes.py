import glob
import os
import textwrap
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rc_context
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch
from itertools import combinations
from shapely import contains_xy
from shapely.geometry.polygon import orient
from PIL import Image, ImageDraw

FOND, TEXTE, SECONDAIRE, ACCENT, FILET = '#FBF7ED', '#1C302B', '#356B61', '#AD4328', '#C2C9BB'
BLANC, SEINE_C, BOIS_C = '#F6F1E3', '#A9C6D8', '#C4D2B4'
CMAP = LinearSegmentedColormap.from_list('pauvrete', ['#E3DFD3', '#E30613'])
NORM = Normalize(vmin=0, vmax=5, clip=True)
FOND_RGB, BLANC_RGB = (0xFB, 0xF7, 0xED), (0xF6, 0xF1, 0xE3)
SEINE_RGB, BOIS_RGB, EMPRISE_RGB = (0xA9, 0xC6, 0xD8), (0xC4, 0xD2, 0xB4), (0x1C, 0x30, 0x2B)
E = np.deg2rad(50.0)
SIN_E, COS_E = np.sin(E), np.cos(E)
EXAG = 4.0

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


def darken(rgb, f=0.72):
    return tuple(int(c * f) for c in rgb)


def parties(geom):
    if geom.geom_type == 'Polygon':
        return [geom]
    return [p for p in geom.geoms if p.geom_type == 'Polygon']


attrs = pd.read_parquet('/workspace/data/batiments_table.parquet')[['cleabs', 'residentiel', 'densite', 'hauteur', 'etages']]
emprise = gpd.read_file('/workspace/data/emprise_periph.geojson').geometry.iloc[0]
axe = gpd.read_file('/workspace/data/axe_periph.geojson').geometry.iloc[0]
seine = gpd.read_file('/workspace/data/raw/seine.geojson').geometry.iloc[0]
bois = gpd.read_file('/workspace/data/raw/bois.geojson')


def rendre_3d(L, bande):
    xmin, ymin, xmax, ymax = bande.bounds
    records, zmax = [], 0.0
    for f in sorted(glob.glob('/workspace/data/tiles/tile_*.parquet')):
        g = gpd.read_parquet(f)
        if g.empty:
            continue
        c = g.geometry.centroid
        keep = contains_xy(bande, c.x.values, c.y.values)
        if not keep.any():
            continue
        g = g[keep].drop(columns=['hauteur'], errors='ignore').merge(attrs, on='cleabs', how='left')
        for geom, res, den, hau, eta, cy in zip(g.geometry, g['residentiel'], g['densite'],
                                                g['hauteur'], g['etages'], c.y):
            h = hau if np.isfinite(hau) and hau > 0 else eta * 3.0
            z = EXAG * h
            zmax = max(zmax, z)
            if res and np.isfinite(den):
                top_rgb = tuple(int(round(255 * v)) for v in CMAP(NORM(den * 1000))[:3])
            else:
                top_rgb = BLANC_RGB
            side_rgb = darken(top_rgb)
            for p in parties(geom):
                if p.is_empty or p.area < 1.0:
                    continue
                p = orient(p.simplify(0.4), sign=1.0)
                coords = np.array(p.exterior.coords)[:, :2]
                records.append((cy * COS_E - (z / 2) * SIN_E, coords, z, top_rgb, side_rgb))
        print(f'bande {L} m : {len(records)} polygones lus', flush=True)

    X0, X1 = xmin - 100, xmax + 100
    Y0 = ymin * SIN_E - 100
    Y1 = ymax * SIN_E + zmax * COS_E + 100
    s = min(2400 / (X1 - X0), 3000 / (Y1 - Y0))
    W, H = int((X1 - X0) * s) + 1, int((Y1 - Y0) * s) + 1

    def proj(coords, z):
        coords = np.asarray(coords, dtype=float)
        zs = np.asarray(z, dtype=float)
        if zs.ndim == 0:
            zs = np.full(len(coords), float(zs))
        X = coords[:, 0]
        Y = coords[:, 1] * SIN_E + zs * COS_E
        return np.column_stack([(X - X0) * s, (Y1 - Y) * s])

    img = Image.new('RGB', (W, H), FOND_RGB)
    draw = ImageDraw.Draw(img)

    def draw_ground(geom, color):
        for p in parties(geom):
            if p.is_empty:
                continue
            mask = Image.new('L', img.size, 0)
            md = ImageDraw.Draw(mask)
            coords = np.array(p.exterior.coords)[:, :2]
            md.polygon(proj(coords, 0.0).flatten().tolist(), fill=255)
            for ring in p.interiors:
                hole = np.array(ring.coords)[:, :2]
                md.polygon(proj(hole, 0.0).flatten().tolist(), fill=0)
            img.paste(color, (0, 0), mask)

    draw_ground(seine, SEINE_RGB)
    for geom in bois.geometry:
        draw_ground(geom, BOIS_RGB)
    draw_ground(emprise, EMPRISE_RGB)

    records.sort(key=lambda r: -r[0])
    for i, (depth, coords, z, top_rgb, side_rgb) in enumerate(records):
        for j in range(len(coords) - 1):
            p1, p2 = coords[j], coords[j + 1]
            if p2[0] - p1[0] > 0:
                quad = np.array([p1, p2, p2, p1])
                draw.polygon(proj(quad, [0.0, 0.0, z, z]).flatten().tolist(), fill=side_rgb)
        draw.polygon(proj(coords, z).flatten().tolist(), fill=top_rgb, outline=side_rgb)
        if (i + 1) % 40000 == 0:
            print(f'  bande {L} m : {i+1}/{len(records)} batiments dessines', flush=True)
    print(f'carte 3D rendu bande {L} m : {W}x{H}', flush=True)
    return img


for L in (600, 1800):
    bande = axe.buffer(L)
    map_png = f'/workspace/data/carte3d_{L}m.png'
    if os.path.exists(map_png):
        img = Image.open(map_png)
        print(f'rendu 3D reuse: {map_png}', flush=True)
    else:
        img = rendre_3d(L, bande)
        img.save(map_png)

    with rc_context(rc):
        fig = plt.figure(figsize=(10, 12.4))
        ax = fig.add_axes([0.055, 0.175, 0.89, 0.585])
        ax.imshow(img)
        ax.axis('off')

        fig.text(0.055, 0.972, 'Pauvreté au pied du Périphérique', fontsize=30,
                 family='DejaVu Serif', va='top')
        sous_titre = (
            textwrap.fill(f'Bâti de la bande de {L} m de chaque côté, extrudé en 3D : hauteur réelle × 4, ligne de vue à 50° au-dessus de l’horizon. Couleur : ménages pauvres pour 1 000 m² de surface de plancher résidentielle.', 95)
            + '\n' + textwrap.fill('La Seine, les bois de Boulogne et de Vincennes et l’emprise routière sont représentés au sol ; l’intérieur de Paris hors champ d’analyse reste non colorisé.', 95)
        )
        fig.text(0.055, 0.930, sous_titre, fontsize=12, va='top', linespacing=1.35)
        fig.legend(handles=[Patch(facecolor=BLANC, edgecolor='#D9D2C0', label='Bâti non résidentiel ou sans donnée'),
                            Patch(facecolor=TEXTE, label='Emprise routière du périphérique'),
                            Patch(facecolor=SEINE_C, label='Seine'),
                            Patch(facecolor=BOIS_C, label='Bois de Boulogne et de Vincennes')],
                   loc='upper left', bbox_to_anchor=(0.055, 0.808), ncol=2, fontsize=10)

        cax = fig.add_axes([0.055, 0.128, 0.55, 0.014])
        cb = fig.colorbar(ScalarMappable(norm=NORM, cmap=CMAP), cax=cax, orientation='horizontal', extend='max')
        cb.set_label('Ménages pauvres pour 1 000 m² de surface de plancher (échelle saturée à 5)', fontsize=9)
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=8, colors=TEXTE)

        source = (
            textwrap.fill('Source : Insee, Filosofi 2021 ; IGN, BD TOPO (bâtiments, routes, hydrographie, limites administratives). Hauteur : attribut hauteur BD TOPO, approximation par les étages sinon ; extrusion × 4.', 120)
            + '\n' + textwrap.fill('Emprises des bois déduites de la limite administrative de Paris hors anneau du périphérique ; densité : ménages pauvres alloués au bâtiment rapportés à sa surface de plancher.', 120)
        )
        fig.text(0.055, 0.075, source, fontsize=9, va='top', linespacing=1.4)

        try:
            verifier_textes(fig)
            print(f'controle textes OK (carte 3D {L} m)', flush=True)
        except ValueError as e:
            print(f'CONTROLE TEXTES CARTE 3D {L} M :\n{e}', flush=True)

        out = f'/workspace/output/carte_bati_pauvrete_{L}m.png'
        fig.savefig(out, dpi=300, facecolor=FOND)
        plt.close(fig)
        print('carte écrite:', out, flush=True)
