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
  - `departement` : limites départementales et communales ;
  - `surface_hydrographique` : emprises d'eau (Seine).

## Méthode

1. **Axe du périphérique** : moyenne des deux chaussées (34 984 m et 35 105 m), lissage
   par spline périodique, échantillon tous les 5 m. km 0 = point le plus au nord,
   sens horaire, 350 positions espacées d'environ 100 m (anneau de 34 980 m).
   L'anneau enumé 85 km² : les bois de Boulogne et de Vincennes, bien que parisiens
   administratifs, sont hors de l'anneau et comptent donc extra-muros.
2. **Bâti** : 345 683 bâtiments uniques du corridor de 2 200 m autour de l'axe
   (téléchargement WFS paginé par tuiles de 2 km). Bâti résidentiel = `usage_1` =
   « Résidentiel » (237 558 bâtiments).
3. **Surface de plancher** : emprise au sol × nombre d'étages ; à défaut, approximation
   par la hauteur (hauteur / 3, arrondi, minimum 1 étage).
4. **Désagrégation** : chaque bâtiment résidentiel reçoit la part de chaque variable de
   son carreau Filosofi proportionnelle à sa surface de plancher dans le total des
   surfaces de plancher résidentielles du carreau. Le corridor de 2 200 m couvre
   intégralement tous les carreaux intersectant les bandes de 600 m et de 1 800 m.
5. **Indicateur relatif** : à chaque position, fenêtre de 600 m le long de l'axe et bande
   de `L` m de chaque côté. Taux de pauvreté = moyenne des taux de pauvreté des ménages
   des carreaux (men_pauv / men), pondérée par la population allouée aux bâtiments.
   Les calculs sont menés sur le **logarithme du ratio extra/intra**, puis restitution sur une **échelle linéaire en pourcentage d'écart** ; les graduations sont
   exprimées en pourcentage d'écart de pauvreté de chaque rive par rapport à l'autre :
   à l'**extérieur** de l'anneau, extra/intra ; à l'**intérieur**, la référence est
   inversée (intra/extra), d'où des pourcentages **positifs** des deux côtés
   (+10 %, +20 %, +30 %, +50 %, +100 %). Position valide si au moins 100 habitants
   estimés de chaque côté.
6. **Nuage de carreaux observés** : un point par carreau de 200 m réellement observé
   (Filosofi), **très semi-transparent (alpha 0,125, deux fois plus transparent que la version précédente)**, de **surface proportionnelle à la population du
   carreau** et de **couleur = département du carreau**, positionné à la projection
   perpendiculaire de son centre sur l'axe. Les **tirages bootstrap ne sont pas
   affichés**. La plage radiale est resserrée au ratio 0,5–2 ; les carreaux au-delà ne
   sont pas représentés (86 % et 84 % des carreaux sont visibles).
7. **Courbe, anneau et graduations** : régression locale linéaire pondérée par la
   population totale de la fenêtre (noyau gaussien, **bande passante 600 m**), calculée
   sur le log-ratio. Segments colorés selon le département extra-muros majoritaire de la
   position (92, 93, 94, ou 75 hors anneau). L'**anneau noir d'écart nul est en trait
   continu, plus fin que la courbe de régression (1,2 pt contre 2,4 pt), au second
   plan**, et épouse le tracé du périphérique. Les **dix graduations**, **alignées sur un
   même rayon** pour la lisibilité de l'échelle linéaire, sont : à l'**intérieur** +10 %,
   +20 %, +30 %, +50 %, +100 % (intra/extra) ; à l'**extérieur** +10 %, +25 %, +50 %,
   +100 % (extra/intra) ; 0 % à l'anneau nul. La gradation intérieure +25 % a été
   remplacée par +30 % pour éviter tout chevauchement des libellés alignés. Les **mentions kilométriques sont supprimées** du graphique ;
   l'intérieur de l'anneau contient « Vers le centre : plus de pauvreté intra-muros.
   Vers l'extérieur : plus de pauvreté extra-muros. » Le titre est descriptif de
   l'indicateur, de la zone et de la bande analysée.
8. **Bootstrap** : les **cônes de sensibilité 50 % et 90 % sont représentés** (500
   tirages poisson sur les bâtiments, en log-ratio) ; les tirages eux-mêmes ne sont pas
   affichés.
9. **Cartes 3D** : projection orthographique oblique, **ligne de vue à 50° au-dessus de
   l'horizon**, bâtiments **extrudés à leur hauteur réelle × 4** (attribut `hauteur` BD
   TOPO, approximation par les étages sinon), faces latérales ombrées et tri « peintre »
   de loin en proche. La **Seine** (surfaces hydrographiques BD TOPO le long d'un tracé
   calibré sur des points géodésiques), les **bois de Boulogne et de Vincennes** et
   l'**emprise routière** sont représentés au sol, **polygones avec leurs trous
   respectés** (l'emprise est un anneau, elle ne remplit pas l'intérieur de Paris).
   L'intérieur de Paris hors champ d'analyse reste **non colorisé** (fond crème), hors
   Seine, bois et emprise. Couleur du bâti résidentiel : densité de pauvreté = ménages
   pauvres alloués / surface de plancher, en ménages pauvres pour 1 000 m², échelle gris
   pâle → rouge vif saturée à 5.

## Fichiers

- `images/ecart_pauvrete_polaire_600m.png`, `images/ecart_pauvrete_polaire_1800m.png` :
  graphiques polaires déformés : points des carreaux observés (très semi-transparents),
  courbe ajustée colorée par département, cônes de bootstrap 50 %/90 %, anneau nul
  continu au second plan, graduations positives alignées sur une échelle linéaire en %.
- `images/carte_bati_pauvrete_600m.png`, `images/carte_bati_pauvrete_1800m.png` :
  cartes 3D du bâti de la bande analysée, avec Seine et bois au sol.
- `resultats/resultats_bande_600m.csv`, `resultats/resultats_bande_1800m.csv` :
  pour chaque position (km) : log-ratio, ratio extra/intra, écart relatif en %, taux
  extra/intra, populations, département extra-muros, courbe ajustée et bornes de
  bootstrap 50 %/90 %.
- `scripts/` : chaîne de production `01` → `07`.

## Reproductibilité

Les scripts ont été exécutés avec les données en `/workspace/data` et les images en
`/workspace/output`. Adapter ces chemins si nécessaire. Ordre :
`01_filosofi.py` → `02_telechargement_batiments.py` → `03_axe.py` →
`04_preparation.py` → `05_calcul.py` → `06_figures_polaires.py` → `07_cartes.py`.
Le rendu 3D des cartes est mis en cache dans `/workspace/data/carte3d_<L>m.png` et réutilisé
lorsque le script est relancé. Les compositions sont contrôlées par la fonction
`verifier_textes` (charte Emploi du temps).

## Limites et choix

- Le taux de pauvreté disponible au niveau carroyé est la **part des ménages pauvres**
  (Filosofi carroyé ne fournit pas le nombre d'individus pauvres) ; les agrégats sont
  pondérés par la population.
- L'emprise routière est approximée par un buffer de 18 m autour de l'axe moyen des
  deux chaussées.
- Les **emprises des bois** sont déduites de la limite administrative de Paris hors
  anneau du périphérique, filtrée par ouverture morphologique (40 m) et conservation des
  polygones de plus de 2 km² ; il s'agit d'une approximation des limites réelles des bois.
- La Seine est reconstituée à partir des surfaces hydrographiques BD TOPO retenues le long
  d'un axe calibré (Saint-Cloud, île de la Cité, Joinville) et rognée à la zone d'étude.
- Les positions sans au moins 100 habitants estimés d'un côté (principalement le long
  des bois) sont laissées sans écart ; la courbe y est interrompue plutôt qu'extrapolée.
- Les hauteurs × 4 et la vue à 50° produisent des faces latérales marquées dans les
  secteurs denses ; la couleur de densité se lit surtout sur les toits.
- Les tirages bootstrap ne sont pas affichés individuellement ; seuls les cônes 50 %/90 %
  le sont. Les carreaux aux ratios extrêmes (au-delà de 2 ou 0,5) ne sont pas dessinés
  (14 % en bande de 600 m, 16 % en bande de 1 800 m).
