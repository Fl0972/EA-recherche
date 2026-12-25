# Pistes et idées pour la suite du projet

Recueil des idées issues des états de l'art (recherches Perplexity, articles sur Fukushima) et de nos propres analyses. Ce sont des pistes, pas des résultats : rien ici n'a encore été testé, sauf mention contraire.

Notre modélisation actuelle (noyau en 1/r², bruit gaussien relatif) n'est qu'un choix de notre part : les idées sont formulées pour le problème réel.

---

## 0. Bilan après la partie 1 (mis à jour le 23/12/2026)

**Ce que la partie 1 a établi.** Sur le cercle seul, à 5 sources, toutes les méthodes plafonnent (ML + BIC 0,87, les autres au-dessus de 1). Avec la grille, ML + BIC est quasi parfait (0,001). Trois tests faits après le rapport montrent que **la limite sur le cercle vient du manque d'information, pas de la méthode** :

- **N imposé** (`resultats/n_impose.py`) : donner le vrai nombre de sources n'apporte rien (ML + BIC, 5 sources, cercle : 0,79 avec N estimé, 0,82 avec N imposé). Un réseau qui prédirait N est donc inutile.
- **Prony avec N connu** (`resultats/prony_n_connu.py`) : imposer le rang N, ou garder les N sources les plus intenses, ne change presque rien (5 sources, cercle, σ = 1,6·10⁻³ : score médian 1,18 avec le seuil, 1,11 à 1,15 avec N connu ; détection 16 % dans tous les cas). Prony reste loin de ML + BIC (0,79).
- **Erreurs de Prony** (`resultats/prony_erreurs.py`, 5 sources, cercle) : le seuil sous-estime N dans 97 à 100 % des tirages. La source qu'on aurait obtenue au rang suivant tombe à moins de 0,5 m d'une source manquée dans 1 à 7 % des cas, contre 1 % pour un point tiré au hasard : c'est presque du hasard. Les sources mal placées (environ une par tirage) sont des fusions : leur intensité vaut la somme de celles des deux vraies sources les plus proches (rapport médian 1,03 à 1,25), elles sont à environ 1 m de ces sources et pas près de la source centrale.
- **Prony puis ML + BIC** (`resultats/prony_ml.py`) : partir de la solution de Prony donne exactement le même score que ML + BIC seul, et coûte plus cher.
- **Vote entre méthodes** (`resultats/correlation_erreurs.py`) : les méthodes ratent les mêmes sources (5 sources, cercle : 27 % des sources vues par ML + BIC, 28 % par au moins une méthode). Un vote ne gagne rien.

| Idée | État | Où |
|---|---|---|
| Bruit de comptage (Poisson) | **fait** : c'est le bruit du rapport ; la vraisemblance reste gaussienne pondérée par σ_k | `localisation/probleme.py` |
| Gauss–Newton | **fait** : aussi bon que ML + BIC à 2 sources, échoue avec la grille (départ au hasard) | rapport, résultats |
| Cramér–Rao (carte de précision) | **fait** pour une source, source centrale connue | diaporama, rapport |
| Cercle contre cercle + grille | **fait** : c'est le résultat principal | rapport |
| Sources étendues (taches) | **fait** : le cercle voit une tache ≤ 1 m comme un point bien placé ; la grille la découpe en plusieurs points ; une source centrale étalée de 10 cm gêne déjà la grille | partie2/recap_partie2.pdf |
| Mélanger les méthodes (Prony + ML, vote) | **testé, sans gain** | ci-dessus |
| Réseau qui prédit N | **abandonné** (N imposé ne gagne rien) | ci-dessus |
| Erreur sur la source centrale, auto-calibration | **fait** : avec la grille, la réestimer supprime l'effet d'une erreur d'intensité ou de position (0,003 contre 0,26 pour 1 %) ; sur le cercle, compromis ; gains faux non réglés | partie2/recap_partie2.pdf |
| Seuil de détection calibré par Monte-Carlo | **fait** : le BIC est déjà prudent (1 à 2 % de fausses alarmes) ; limite de détection ≈ 2 unités de plutonium sur le cercle | partie2/recap_partie2.pdf |
| Cramér–Rao, source centrale estimée | **fait** : gratuit avec la grille ; ×2,7 sur la position avec le cercle | partie2/recap_partie2.pdf |
| Placement optimal des capteurs (Fisher) | **fait** : +16 capteurs, 0,28 contre 0,40 pour une grille (5 sources) ; une grille suffit dès 32 | partie2/recap_partie2.pdf |
| MLEM sur une grille de cases | **fait, sans gain** : bien moins bon que ML + BIC | partie2/recap_partie2.pdf |
| Vraisemblance de Poisson exacte | **fait, sans gain** : scores identiques à 0,001 près | partie2/recap_partie2.pdf |
| Murs et blindages, 3D | capteurs en hauteur **faits** (grille bonne jusqu'à 1 m) ; 3D par étages (hauteurs discrètes) à faire ; murs : demande un code de transport | partie2/recap_partie2.pdf |
| ESPRIT, AAA, descente préconditionnée, MCMC, réseau | sur le cercle, l'optimisation n'est en cause que dans 3 % des échecs : ils n'amélioreraient pas le score ; MCMC utile pour une carte d'incertitude | partie2/recap_partie2.pdf |

## 1. Voir une source faible à côté d'une source très intense

C'est la difficulté principale du projet. Elle apparaît aussi en astronomie (planète près d'une étoile), en radioastronomie (sources faibles près d'une source brillante), en télécommunications (effet « near-far ») et en mesure nucléaire (source faible sur un fond intense).

- **Le bruit réel est un bruit de comptage (Poisson).** Son écart-type croît comme la racine du nombre de coups dus à la source forte, et non proportionnellement. Notre bruit relatif fixe est donc pessimiste : multiplier la source centrale par 10 n'augmente le bruit que d'un facteur √10 ≈ 3.
  - Limites de détection de Currie (1968), standard en mesure nucléaire, pour un fond de B coups : seuil de décision ≈ 2,33 √B, plus petite source détectable ≈ 2,71 + 4,65 √B (risques de 5 %).
  - **Le vrai paramètre de réglage est le temps de comptage** : le bruit relatif baisse comme 1/√t.
  - Traduction utile pour l'industriel : un bruit relatif σ correspond à environ 1/σ² coups par capteur. σ = 10⁻³ donne environ 10⁶ coups ; multiplié par le taux de comptage réel, on obtient un temps d'acquisition.

- **La source forte n'est jamais connue parfaitement, et c'est probablement la vraie limite.** Une erreur relative ε sur son intensité (ou sur sa position, l'efficacité des capteurs, les blindages) laisse un résidu proportionnel à son signal. Avec ε = 1 %, le résidu est aussi grand qu'une source 100 fois plus faible.
  - En radioastronomie, la plage d'intensités visible dans une image est limitée par les erreurs de calibration bien plus que par le bruit thermique.
  - Parade connue : l'**auto-calibration**, c'est-à-dire estimer la source forte (et quelques paramètres des capteurs) en même temps que les sources faibles, plutôt que de la soustraire telle quelle. ML + BIC s'y prête directement.

- **La difficulté se concentre près de la source forte.** Tous les domaines le constatent : plage visible plus faible près de la source brillante, pénalité maximale à petite séparation en astronomie à haut contraste, conditionnement qui explose pour des sources groupées en super-résolution. Cohérent avec nos sources manquées autour de la source centrale.

- **Soustraire d'abord la source forte, puis chercher les faibles** (algorithme CLEAN, annulation successive d'interférences). Notre ML + BIC fait mieux : il réajuste toutes les sources ensemble à chaque étape, ce qui évite que l'erreur sur la forte se propage.

- **Calibrer le seuil de détection par simulation.** Décider s'il y a « une source de plus » ne relève pas des théorèmes habituels : sans source, sa position n'a pas de sens. Le BIC est donc approximatif pour les sources très faibles. Mieux : un test du rapport de vraisemblance dont le seuil est fixé par Monte-Carlo pour un taux de fausses alarmes choisi (5 % par exemple). En astronomie, un seuil mal calibré peut se tromper d'un facteur 10 près de l'étoile (Mawet et al., 2014).

- **Borne de Cramér-Rao de la source faible, avec la source forte connue puis estimée.** La comparaison mesure ce que nous apporte la connaissance de la source centrale. En estimation de directions d'arrivée, la borne d'une source faible se dégrade quand la source forte, inconnue, devient plus intense.

## 2. Une physique plus réaliste

- **Réponse des capteurs calculée par simulation** au lieu de 1/r² : murs, blindages, diffusion.
  - Sugaya et al. (M&C 2017) : un calcul de transport adjoint par détecteur donne sa réponse à une source placée n'importe où.
  - Dumazert et al. (NIMA 2020, CEA) : réponse simulée par Monte-Carlo (MCNP), validée par une mesure, puis ajustée par une fonction lisse.
  - Nos trois méthodes restent valables : seul le modèle direct change. Une fonction lisse fournit aussi les dérivées dont ont besoin ML + BIC et le Frank-Wolfe.
- **Vraisemblance de Poisson** dans ML + BIC, et attache de Kullback-Leibler dans le BLASSO (qui le rapproche de MLEM).
- **Sources étendues** (dépôts répartis sur une surface) : paramètre de taille par source, choix point ou étendu par critère statistique. Attention : un disque uniforme peut produire le même signal qu'un point de même masse ; les travaux sur la reconstruction de formes à partir de moments (Golub, Milanfar, Varah) et les domaines de quadrature décrivent ces ambiguïtés.

## 2 bis. Idées tirées de la tomographie par émission (Shepp et Vardi, 1982)

L'article de référence de la tomographie par émission (algorithme MLEM) pose le même principe que nous : comptages de Poisson, intensités positives, maximum de vraisemblance. Ce qu'on peut en reprendre :

- **Le modèle par cases.** Découper le hangar en une grille, avec une intensité q_j ≥ 0 par case, rend le problème linéaire : λ_k = Σ_j a_kj q_j + b_k, où b_k est la contribution connue de la source centrale (MLEM gère directement un tel fond connu).
  - **Avantage :** la log-vraisemblance devient concave, donc plus de faux optimum (sources fusionnées, échec de la descente de gradient).
  - **Condition :** il faut assez de mesures par rapport au nombre de cases, sinon plusieurs images expliquent les mêmes données. D'où l'intérêt d'ajouter des capteurs, en particulier hors du plan, qui apportent une information de direction.
- **L'algorithme MLEM.** Mise à jour multiplicative simple : chaque itération garde les intensités positives et fait croître la vraisemblance. Il ne demande ni le nombre de sources ni une initialisation proche de la solution.
  - **Défaut connu (semi-convergence) :** les premières itérations reconstruisent les sources, les suivantes commencent à ajuster le bruit. Il faut arrêter tôt ou ajouter une pénalité.
  - **Accélération :** OSEM (sous-ensembles ordonnés de mesures) gagne environ un ordre de grandeur en vitesse ; c'est le standard en imagerie médicale.
- **Une chaîne en deux temps.** 1) MLEM sur la grille donne une image ; 2) on repère les taches, ce qui est un problème simple (seuillage, regroupement) ; 3) on affine positions et intensités par maximum de vraisemblance continu (ML + BIC). L'image sert d'initialisation robuste, sans dépendre de la géométrie en cercle comme Prony.
- **Méthode de référence pour la comparaison.** MLEM utilise exactement la même vraisemblance que ML + BIC, mais sur une grille : le comparer à nos méthodes montrerait ce que l'on gagne (ou perd) à chercher quelques sources ponctuelles plutôt qu'une image.
- **Lien avec le BLASSO.** Le BLASSO est la version sans grille du même problème (positivité, problème convexe) ; avec une attache de Kullback-Leibler au lieu des moindres carrés, il correspond exactement à la vraisemblance de Poisson de MLEM.
- **Passage en 3D.** Le modèle par cases s'étend directement à des voxels en volume, avec des capteurs à plusieurs hauteurs.

## 3. Placement des capteurs

- Nos résultats montrent que la disposition des capteurs compte plus que la méthode (5 sources, ML + BIC : 27 % des sources vues avec le cercle seul, 99 % avec la grille).
- **Plan d'expérience** : choisir les positions qui maximisent l'information de Fisher sur les sources faibles. Les capteurs proches de la source centrale sont peu informatifs.
- Les deux articles sur Fukushima confirment : la localisation ne marche que parce que le détecteur balaie la zone de près.

## 4. Méthodes à essayer

- **Matrix pencil / ESPRIT** à la place de Prony brut : même idée, mais beaucoup moins sensible au bruit (troncature de la SVD).
- **Approximation rationnelle (algorithme AAA)** : les sources sont les pôles d'une fonction rationnelle ; les pôles parasites dus au bruit forment des doublets de Froissart, ce qui donne une façon d'estimer N.
- **Gauss-Newton ou Levenberg-Marquardt** plutôt que la descente de gradient : invariants par changement d'échelle, donc insensibles au rapport d'intensité qui fait échouer la descente.
- **Descente de gradient préconditionnée** (gradient de la position de chaque source divisé par I²) : compenserait en théorie le facteur x² du conditionnement. Non testé.
- **Approches bayésiennes** (MCMC à sauts réversibles) : estiment N et donnent des incertitudes, au prix d'un calcul plus long.
- **Inférence par simulation** (réseau entraîné sur notre générateur de données) : cartes de probabilité de présence des sources, utiles pour décider où intervenir. Un réseau ne peut pas battre la borne de Cramér-Rao quand ML + BIC l'atteint déjà ; son intérêt serait la vitesse et la robustesse à un modèle imparfait.

## 5. Arguments pour la soutenance et le rapport (utilisés en partie 1)

- **MLEM sur une grille de cases est la version discrète de notre BLASSO** ; le Frank-Wolfe en est la version sans grille, donc non limitée par la taille des cases.
- **Les articles sur Fukushima résolvent la partie linéaire du problème** (positions connues ou sur une grille) ; nous traitons la partie non linéaire : positions, nombre de sources, sources faibles.
- **Notre théorème d'unicité** évite le piège des systèmes sous-déterminés (plus d'inconnues que de mesures), où la solution dépend du point de départ (Sugaya et al.).
- **L'échec de la descente de gradient de l'industriel** s'explique par le conditionnement de la perte, qui croît comme le carré du rapport d'intensité ; ce n'est pas un défaut de mise en œuvre.

## 6. Expériences proposées, par ordre d'intérêt

1. **Erreur sur la source centrale** : fausser son intensité et sa position de 1 %, 5 %, 10 %, puis comparer « soustraite telle quelle » et « réestimée avec les autres ». *À faire.*
2. **Bruit de Poisson et temps de comptage** : taux de détection des sources faibles en fonction du temps d'acquisition. *Fait dans la partie 1 (robustesse selon σ).*
3. **Seuil calibré par Monte-Carlo** contre BIC, à 5 % de fausses alarmes. *À faire.*
4. **Borne de Cramér-Rao de la source faible**, source centrale connue contre estimée. *À faire (la version « connue » est faite).*
5. **Placement des capteurs** par information de Fisher. *À faire.*



## Références utiles (à vérifier par leur DOI avant citation)

- Currie L. A., *Limits for qualitative detection and quantitative determination*, Anal. Chem. 40(3), 586–593 (1968).
- Mawet D. et al., *Fundamental limitations of high contrast imaging set by small sample statistics*, Astrophys. J. 792(2), 97 (2014), DOI 10.1088/0004-637X/792/2/97.
- Hellfeld D. et al., *Gamma-ray point-source localization and sparse image reconstruction using Poisson likelihood*, IEEE Trans. Nucl. Sci. 66(9), 2088–2099 (2019).
- Morelande M. R., Ristic B., *Radiological source detection and localisation using Bayesian techniques*, IEEE Trans. Signal Process. (2009), DOI 10.1109/TSP.2009.2026618.
- Sugaya S., Endo T., Yamamoto A., *Inverse estimation of unknown radioactive source using detection probability and adjoint calculation*, M&C 2017.
- Dumazert J. et al., *Inverse problem approach for the underwater localization of Fukushima Daiichi fuel debris with fission chambers*, NIMA 954, 161347 (2020), DOI 10.1016/j.nima.2018.10.025.
- Batenkov D. et al., *Super-resolution of near-colliding point sources*, Inf. Inference 10(2), 515 (2021).
- Denoyelle Q., Duval V., Peyré G., Soubies E., *The sliding Frank-Wolfe algorithm*, Inverse Problems 36(1), 014001 (2020).
- Nakatsukasa Y., Sète O., Trefethen L. N., *The AAA algorithm for rational approximation*, SIAM J. Sci. Comput. 40(3) (2018).
- Cranmer K., Brehmer J., Louppe G., *The frontier of simulation-based inference*, PNAS 117(48) (2020).

Les rapports Perplexity contiennent des liens qui ne correspondent pas toujours à la référence citée : toujours repartir du DOI.
