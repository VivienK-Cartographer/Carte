# Pauvreté au Périphérique — Filosofi 2021 × BD TOPO

Analyse de l'écart de taux de pauvreté de part et d'autre du périphérique parisien,
par position kilométrique le long de l'anneau, à deux largeurs de bande (600 m et
1 800 m de chaque côté). Livrables : 4 images HD (300 dpi), les scripts de production
et les tables de résultats.

## Sources

- **Insee, Filosofi 2021, carreaux de 200 m** : fichier `carreaux-200m-met-3035-2021.parquet`
  (data.gouv.fr, EPSG:3035). Variables utilisées : `ind` (population), `men` (ménages),
  `men_pauv` (ménages pauvres).
- **IGN, BD TOPO** via le WFS de la Géoplateforme (`data.geopf.fr`, couche `BDTOPO_V3`) :
  - `batiment` : emprises, `usage_1`, `nombre_d_etages`, `hauteur` ;
  - `route_numerotee_ou_nommee` : chaussées « Boulevard Périphérique Intérieur/Extérieur » ;
  - `departement` : limites départementales.

## Méthode

1. **Axe du périphérique** : moyenne des deux chaussées (34 984 m et 35 105 m), lissage
   par spline périodique, échantillon tous les 5 m. km 0 = point le plus au nord,
   sens horaire, 350 positions espacées d'environ 100 m (anneau de 34 980 m).
   L'anneau enumé à 85 km² : les bois de Boulogne et de Vincennes, bien que parisiens
   administratifs, sont hors de l'anneau et comptent donc extra-muros.
2. **Bâti** : 345 683 bâtiments uniques du corridor de 2 200 m autour de l'axe
   (téléchargement WFS paginé par tuiles de 2 km). Bâti résidentiel = `usage_1` =
   « Résidentiel » (237 558 bâtiments).
3. **Surface de plancher** : emprise au sol × nombre d'étages ; à défaut, approximation
   par la hauteur (hauteur / 3, arrondi, minimum 1 étage).
4. **Désagrégation** : chaque bâtiment résidentiel reçoit la part de chaque variable de
   son carreau Filosofi proportionnelle à sa surface de plancher dans le total des
   surfaces de plancher résidentielles du carreau. Le corridor de 2 200 m couvre
   intégralement tous les carreaux intersectant les bandes de 600 m et de 1 800 m,
   la répartition est donc exhaustive sur le périmètre d'analyse.
5. **Indicateurs** : à chaque position, fenêtre de 600 m le long de l'axe et bande de
   `L` m de chaque côté. Taux de pauvreté = moyenne des taux de pauvreté des ménages
   des carreaux (men_pauv / men), pondérée par la population allouée aux bâtiments.
   Écart = extra-muros − intra-muros, en points. Position valide si au moins 100
   habitants estimés de chaque côté.
6. **Nuage de points** : un point par bâtiment résidentiel de la bande ; abscisse angulaire
   = position projetée sur l'axe ; rayon = écart du taux de pauvreté du bâtiment à la
   référence (population-pondérée) de l'autre rive à sa position ; surface ∝ population
   estimée ; couleur = département. Points au-delà de ±35 points non représentés.
7. **Courbe** : régression locale linéaire pondérée par la population totale de la
   fenêtre (noyau gaussien, bande passante 1 500 m). Segments colorés selon le
   département extra-muros majoritaire de la position (92, 93, 94, ou 75 hors anneau).
8. **Bootstrap** : 500 tirages poisson sur les bâtiments ; cônes de sensibilité
   ponctuels à 50 % et 90 % autour de la courbe.
9. **Cartes** : densité de pauvreté = ménages pauvres alloués au bâtiment / surface de
   plancher résidentielle, exprimée en ménages pauvres pour 1 000 m² ; échelle bi-couleur
   gris pâle → rouge vif, saturée à 5. Bâti non résidentiel ou sans donnée en
   blanc-cassé ; emprise routière en sombre.

## Fichiers

- `images/ecart_pauvrete_polaire_600m.png`, `images/ecart_pauvrete_polaire_1800m.png` :
  graphiques polaires déformés (l'axe horizontal épouse le tracé du périphérique).
- `images/carte_bati_pauvrete_600m.png`, `images/carte_bati_pauvrete_1800m.png` :
  cartes du bâti de la bande analysée.
- `resultats/resultats_bande_600m.csv`, `resultats/resultats_bande_1800m.csv` :
  pour chaque position (km) : écart, taux extra/intra, populations, département
  extra-muros, courbe ajustée et bornes de bootstrap.
- `scripts/` : chaîne de production `01` → `07`.

## Reproductibilité

Les scripts ont été exécutés avec les données en `/workspace/data` et les images en
`/workspace/output`. Adapter ces chemins si nécessaire. Ordre :
`01_filosofi.py` → `02_telechargement_batiments.py` → `03_axe.py` →
`04_preparation.py` → `05_calcul.py` → `06_figures_polaires.py` → `07_cartes.py`.
Les compositions sont contrôlées par la fonction `verifier_textes` (charte Emploi du temps).

## Limites et choix

- Le taux de pauvreté disponible au niveau carroyé est la **part des ménages pauvres**
  (Filosofi carroyé ne fournit pas le nombre d'individus pauvres) ; les agrégats sont
  pondérés par la population.
- L'emprise routière est approximée par un buffer de 18 m autour de l'axe moyen des
  deux chaussées (les emprises surfaciques détaillées ne sont pas dans la couche WFS
  utilisée).
- Les positions sans au moins 100 habitants estimés d'un côté (principalement le long
  des bois) sont laissées sans écart ; la courbe y est interrompue plutôt qu'extrapolée.
