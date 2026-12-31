#import "../Rapport intermédiaire/rapport v1/template.typ": *

#show: rapport.with(
  titre: "Partie 2 : premières pistes testées",
  sous-titre: "Localisation de sources radioactives. Document de travail",
  auteurs: ("Florian Guillaumey", "Solal Benhaim", "Cyril Flury-Hérard"),
  date: "",
  titre-court: "Partie 2 : récapitulatif des pistes",
  sommaire: true,
)

#let retenir(corps) = block(breakable: false, fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[*À retenir.* #corps]
#let encours(corps) = block(fill: rgb(255, 246, 200), inset: 8pt, radius: 4pt, width: 100%)[*Calcul en cours.* #corps]

= Introduction

Ce document reprend les pistes listées à la fin de la partie 1 et donne, pour chacune, ce qui a été testé, le résultat et ce qu'on en retient. Les pistes sont rangées par intérêt : d'abord celles qui changent la conclusion de la partie 1 (placement des capteurs, source centrale mal connue), puis celles qui la confirment (seuil de détection, vraisemblance exacte, méthodes sur cases).

#block(fill: luma(248), stroke: 0.4pt + luma(200), inset: 10pt, radius: 4pt, width: 100%)[
  *Protocole commun* (sauf mention contraire, le même que dans le rapport).
  - *Deux cas.* « 2 sources » : $N = 1$, $I_c = 100 S$. « 5 sources » : $N = 4$, intensités tirées au hasard de somme $S$, $I_c = 25 S$. Avec $S = 100$ unités de plutonium.
  - *Cadre du projet* : bruit de comptage de niveau $sigma = 1","6 dot 10^(-3)$, positions tirées au hasard, mêmes tirages que dans le rapport.
  - *Capteurs* : « cercle » (64 capteurs sur le cercle de rayon $sqrt(125) approx 11","2$ m) ou « grille » (cercle + grille intérieure de $16 times 32$, 576 capteurs).
  - *Méthode de référence* : ML + BIC, la meilleure méthode de la partie 1.
  - *Score* : score de transport moyen ($tau = 0","5$ ; 0 : parfait, 1 : rien annoncé). En partie 1, ML + BIC fait 0,14 (2 sources) et 0,87 (5 sources) sur le cercle, 0,001 et 0,002 avec la grille.
]

== Bilan des pistes

#figure(
  table(
    columns: (auto, 1fr, auto),
    align: (left, left, center),
    stroke: 0.4pt + luma(180),
    table.header([*Piste*], [*Résultat principal*], [*Verdict*]),
    [Prony avec $N$ connu], [Gain faible : 1,18 → 1,11 (médiane, 5 sources). Prony fusionne des sources voisines], [−],
    [Placement par Fisher], [Avec 16 capteurs ajoutés : score 0,28 contre 0,40 pour une grille régulière (5 sources)], [+],
    [Source centrale estimée], [Gratuit avec la grille ; sur le cercle, incertitude de position multipliée par 2,7], [+],
    [Seuil de détection], [Le BIC est déjà prudent (1 à 2 % de fausses alarmes). Limite de détection : 1,7 unité de plutonium sur le cercle], [=],
    [Vraisemblance de Poisson], [Scores identiques à 0,001 près : l'approximation gaussienne suffit], [=],
    [MLEM et cases], [Beaucoup moins bon que ML + BIC (0,8 à 1,8 contre 0,001 à 0,8)], [−],
    [MCMC], [Même score que ML + BIC (0,86 contre 0,87 à 5 sources), mais il dit quelles sources sont sûres. Probabilités trop optimistes à 5 sources avec une loi a priori large, fiables avec la loi a priori des situations. Sur la grille, incertitudes de position justes si démarré de ML + BIC], [+],
    [Optimisation ou information], [Sur le cercle, l'optimisation n'est en cause que dans 3 % des échecs : il faut plus d'information, pas une meilleure recherche], [=],
    [Capteurs en hauteur], [La grille reste très bonne jusqu'à 1 m de hauteur (score 0,010)], [=],
    [Source centrale mal connue], [Avec la grille, la réestimer supprime l'effet d'une erreur sur son intensité ou sa position (0,003 contre 0,26 pour 1 % d'erreur). Les gains faux restent un problème], [+],
    [Sources étalées], [Le cercle voit une tache jusqu'à 1 m comme un point bien placé ; la grille la découpe en plusieurs points. Une source centrale étalée de 10 cm gêne déjà la grille], [+],
  ),
  caption: [Bilan des pistes testées. + : piste à approfondir ; = : confirme la partie 1 ; − : à abandonner.],
) <tab:bilan>

= Prony avec un nombre de sources connu

*Question.* Prony choisit le nombre de sources par un seuil sur les valeurs singulières de la matrice de Hankel. Ce seuil est fixe. On teste Prony quand on lui donne le vrai $N$ : il garde alors les $N$ premières valeurs singulières, sans seuil.

*Variantes* (cercle, 100 tirages) : « seuil » (partie 1), « rang $N$ » (on impose $N$), « $N$ plus forts » (on garde un rang plus grand, puis les $N$ sources les plus intenses), « seuil + $N$ » (le plus petit des deux).

#figure(
  table(
    columns: 4,
    align: (left, center, center, center),
    stroke: 0.4pt + luma(180),
    table.header([*Score médian, 5 sources*], [$sigma = 1","6 dot 10^(-3)$], [$sigma = 5 dot 10^(-3)$], [$sigma = 1","6 dot 10^(-2)$]),
    [Seuil (partie 1)], [1,18], [1,55], [1,77],
    [Rang $N$], [1,11], [1,43], [1,79],
    [$N$ plus forts], [1,15], [1,46], [1,68],
    [ML + BIC (référence)], [0,79], [], [],
  ),
  caption: [Prony avec $N$ connu, 5 sources, cercle. La détection ne bouge pas (16 % à $sigma = 1","6 dot 10^(-3)$). À 2 sources, imposer $N$ est pire quand le bruit monte (0,37 et 1,41 contre 0,35 et 1,00).],
) <tab:prony>

*Pourquoi si peu de gain.* Le seuil sous-estime $N$ dans 97 à 100 % des tirages à 5 sources, mais la source suivante (rang $r + 1$) n'est pas une bonne source : elle tombe à moins de 0,5 m d'une source manquée dans 1 à 7 % des cas seulement (1 % au hasard), à 2,5 à 2,9 m en médiane (4,0 à 4,4 m au hasard). Elle est un peu mieux placée qu'au hasard, mais pas assez pour être utile.

*Les sources en trop.* Environ une par tirage est à plus de 0,5 m de toute vraie source, en général à 1 m des vraies. Son intensité vaut 1,0 à 1,25 fois la somme des deux vraies sources les plus proches : *c'est une fusion*. Elle est plus proche du barycentre des deux sources que de la source la plus proche dans 60 % des cas. Elle n'est presque jamais près de la source centrale (2 à 6 % à moins de 1 m) : le résidu de la source centrale n'est pas en cause.

#retenir[
  + *Connaître $N$ n'aide presque pas Prony* (1,18 → 1,11). Son défaut est la fusion de sources voisines, pas le choix du rang.
  + *ML + BIC reste nettement meilleur* sur le cercle (0,79).
]

= Placement des capteurs par information de Fisher

*Idée.* La borne de Cramér–Rao (l'inverse de l'information de Fisher) donne le meilleur écart type possible sur la position d'une source, sans lancer aucune méthode. On s'en sert pour choisir où ajouter des capteurs au cercle.

*Méthode.* On part du cercle. On ajoute les capteurs un par un, parmi 3 200 emplacements possibles (pas de 25 cm), en prenant à chaque fois celui qui réduit le plus la moyenne du logarithme de l'écart type minimal sur la position, moyennée sur 1 500 positions de source tirées dans le hangar (source $I = 25$, $I_c = 2 500$). C'est un choix glouton, rapide grâce à une mise à jour de rang 1 de l'information de Fisher. On compare à trois dispositions de même nombre : grille régulière, capteurs au hasard, capteurs sur les murs.

#figure(
  image("images/fig_placement_cartes.png", width: 100%),
  caption: [Écart type minimal sur la position d'une source d'intensité 25 (borne de Cramér–Rao), selon la position de la source. (a) 16 capteurs placés par Fisher ; (b) 16 capteurs en grille régulière ; (c) 32 capteurs par Fisher. Points orange : capteurs ajoutés ; étoile : source centrale.],
) <fig:placement-cartes>

*Où Fisher place les capteurs.* En anneau, à 4 à 6 m de la source centrale (@fig:placement-cartes). Il évite le centre, où le bruit de la source centrale est fort, et les bords, déjà couverts par le cercle. Avec 16 capteurs, l'écart type médian passe de 14,4 cm (cercle seul) à 2,2 cm, contre 4,0 cm pour la grille régulière. Fisher gagne en médiane mais laisse quelques zones moins bien couvertes : 90 % du hangar est sous 11 cm, contre 8 cm pour la grille.

#figure(
  image("images/fig_placement_score.png", width: 100%),
  caption: [Score moyen de ML + BIC selon le nombre de capteurs ajoutés au cercle, pour quatre dispositions, 100 tirages. Pointillés : grille complète (512 capteurs ajoutés).],
) <fig:placement-score>

*Ce que ça donne avec ML + BIC* (@fig:placement-score). À 5 sources, avec 16 capteurs ajoutés, le score moyen passe de 0,87 à 0,28 (Fisher), contre 0,40 (grille ou hasard) et 0,54 (murs). La détection passe de 27 % à 60 %. À partir de 32 capteurs, la grille régulière rattrape Fisher (0,10 contre 0,11). Les murs restent nettement moins bons (0,36 à 32 capteurs) : un capteur au bord ne voit bien que le bord.

#retenir[
  + *Avec peu de capteurs (16 ou moins), le placement compte* : Fisher fait mieux qu'une grille régulière (0,28 contre 0,40 à 5 sources, 16 capteurs).
  + *Avec 32 capteurs ou plus, une grille régulière suffit.*
  + *Les capteurs sur les murs sont le mauvais choix.*
  + Le critère ne demande aucune simulation de méthode : il se calcule en quelques secondes et peut servir pour un autre hangar.
]

= Source centrale estimée

*Question.* En partie 1, la source centrale est connue exactement et retirée des mesures. En pratique, l'industriel connaît sa position et son intensité à quelques pour cent près. Que coûte de l'estimer en même temps que les sources cherchées ?

== Borne de Cramér–Rao

On calcule l'information de Fisher à 6 paramètres : position et intensité de la source cherchée, position et intensité de la source centrale. Trois cas : source centrale connue, intensité seule estimée, source centrale entièrement estimée.

#figure(
  image("images/fig_crb_centrale.png", width: 80%),
  caption: [Cercle seul : écart type minimal quand la source centrale est entièrement estimée, divisé par celui quand elle est connue, selon la position de la source cherchée ($I = 25$, $I_c = 2 500$). (a) position ; (b) intensité.],
) <fig:crb-centrale>

*Sur le cercle*, l'écart type médian sur la position passe de 14 cm (connue) à 22 cm (intensité estimée) puis 39 cm (tout estimé). Sur l'intensité, de 3 % à 8 % puis 21 %. La perte est forte près du centre (@fig:crb-centrale) : à moins de 2 m de la source centrale, l'écart type est multiplié par 44. Vue du cercle, une source proche du centre ressemble à un déplacement de la source centrale.

*Avec la grille*, le rapport vaut 1,00 partout (au plus 1,03) : les capteurs intérieurs voient la source centrale de près et la fixent sans ambiguïté.

== Source centrale mal connue

*Protocole.* On simule trois erreurs : intensité de la source centrale fausse de 0,1 % à 3 % ; position fausse de 1 mm à 3 cm ; gains des capteurs faux (chaque capteur a un gain $1 + gamma epsilon_k$, avec $epsilon_k$ tiré au hasard et $gamma$ de 0,1 % à 1 %, comme un étalonnage imparfait). On compare deux façons de faire : *soustraire* la source centrale supposée (partie 1), ou la *réestimer* en la mettant comme première source de ML + BIC, initialisée à sa valeur supposée, puis en retirant de la réponse la source la plus intense. 50 tirages, au plus 10 sources annoncées.

#figure(
  image("images/fig_centrale.png", width: 100%),
  caption: [Score moyen selon la taille de l'erreur sur la source centrale, 50 tirages. Haut : cercle ; bas : grille. Orange : source centrale soustraite ; bleu : réestimée. Traits fins horizontaux : même méthode quand la source centrale est connue exactement.],
) <fig:centrale>

*Avec la grille, réestimer règle le problème* (@fig:centrale, en bas). La soustraction est très sensible : à 5 sources, 0,1 % d'erreur sur l'intensité fait passer le score moyen de 0,003 à 0,036, et 1 % à 0,26 ; 1 mm d'erreur sur la position donne 0,021, et ML annonce alors 8 sources au lieu de 4. Le résidu de la source centrale, énorme pour les capteurs proches, est expliqué par de fausses sources autour du centre. La réestimation reste à 0,003 quelle que soit l'erreur, et retrouve la source centrale.

*Sur le cercle, c'est un compromis.* Quand la source centrale est exacte, la réestimer coûte cher : 0,70 contre 0,15 à 2 sources, 1,41 contre 0,83 à 5 sources, comme le prévoit la borne de Cramér–Rao. Mais la soustraction se dégrade vite : à 2 sources, la réestimation devient meilleure dès 0,3 % d'erreur sur l'intensité ou 1 cm sur la position. À 5 sources, la soustraction reste meilleure jusqu'à 3 % d'erreur sur l'intensité.

*Les gains faux ne sont réglés par aucune des deux méthodes.* La réestimation est même la pire : la source centrale se coupe en plusieurs points proches, dont un seul est retiré. Sur le cercle à 2 sources, avec 1 % d'erreur de gain, la source centrale retrouvée ne fait que 6 600 unités de plutonium sur 10 000 ; le reste est annoncé comme sources cherchées (score moyen 31). Une erreur de gain n'est pas une erreur sur la source centrale : il faudrait estimer les gains eux-mêmes, par exemple par une mesure d'étalonnage sans source cherchée.

#retenir[
  + *Avec la grille, il faut réestimer la source centrale* : c'est gratuit quand elle est connue, et cela supprime l'effet d'une erreur sur son intensité ou sa position. Soustraite, 0,1 % d'erreur suffit à faire annoncer de fausses sources.
  + *Sur le cercle, réestimer coûte cher* (écart type multiplié par 2,7 en médiane, par 44 à moins de 2 m du centre). On ne le fera que si la source centrale est connue à moins de 0,3 % près en intensité et 1 cm en position.
  + *Une erreur d'étalonnage des capteurs se traite à part*, par une mesure d'étalonnage.
]

= Seuil de détection

*Question.* Le BIC choisit le nombre de sources avec un seuil théorique : on ajoute une source si le $chi^2$ baisse de plus de $3 log K$. Ce seuil est-il bien réglé ? Et quelle est la plus petite source qu'on peut détecter ?

*Méthode.* On tire 400 mesures sans aucune source cherchée, et on regarde de combien le $chi^2$ baisse quand ML ajoute quand même une source : c'est la distribution des fausses alarmes. On en déduit le seuil qui donne 5 % de fausses alarmes. Puis on calcule, pour chaque position, la plus petite intensité détectée 95 fois sur 100 avec ce seuil (limite de détection de Currie, classique en mesure nucléaire). On vérifie cette limite par simulation en trois points : détectée dans 94, 96 et 96 % des tirages, pour 95 % attendus.

#figure(
  image("images/fig_seuil.png", width: 100%),
  caption: [(a) Baisse du $chi^2$ quand ML ajoute une source alors qu'il n'y en a aucune, 400 tirages, $I_c = 25 S$. Traits pleins : seuil du BIC ; tirets : seuil à 5 % de fausses alarmes. (b, c) Limite de détection : plus petite source détectée 95 fois sur 100, selon sa position.],
) <fig:seuil>

*Le BIC est prudent.* Il donne 1,2 % de fausses alarmes sur le cercle et 2 % avec la grille. Le régler à 5 % ou 1 % de fausses alarmes ne change pas les scores (5 sources, cercle : 0,87 avec le BIC, 0,86 et 0,87 avec les seuils réglés).

*La limite de détection* est de 1,7 unité de plutonium en médiane sur le cercle (90 % du hangar sous 2,8) pour $I_c = 25 S$, et de 3,5 pour $I_c = 100 S$. Avec la grille, elle tombe à 0,02 à 0,05.

*Conséquence.* Sur le cercle, à 5 sources, les sources manquées font environ 25 unités de plutonium, dix fois plus que la limite de détection. Elles ne sont donc pas manquées parce qu'elles sont trop faibles, mais parce qu'elles sont confondues ou fusionnées avec une voisine.

*Une remarque sur la grille.* Dans 21 % des tirages sans source, la fausse source se place à moins de 5 cm d'un capteur : un point placé sur un capteur explique le bruit de ce seul capteur. Ce n'est pas gênant ici, mais ce serait une source de fausses alarmes avec un capteur défaillant.

#retenir[
  + *Le seuil du BIC est bien réglé*, un peu prudent : le régler par simulation ne change rien.
  + *Limite de détection* : environ 2 unités de plutonium sur le cercle, 0,03 avec la grille.
  + *L'échec du cercle à 5 sources vient de la confusion entre sources*, pas de leur faiblesse.
]

= Vraisemblance de Poisson exacte

*Question.* ML + BIC minimise un $chi^2$, c'est-à-dire suppose un bruit gaussien. Les comptages suivent en réalité une loi de Poisson. On part de la solution de ML + BIC et on minimise la vraie log-vraisemblance de Poisson, au même nombre de sources. 100 tirages, au niveau de bruit du cadre et à un bruit dix fois plus fort.

*Résultat.* Les scores sont identiques à 0,001 près dans tous les cas (5 sources, cercle : 0,794 et 0,794 ; à bruit dix fois plus fort : 1,520 et 1,521). Les sources bougent de moins d'un millimètre. Chaque capteur compte au moins 1 800 coups, même au bruit le plus fort : à ce niveau, la loi de Poisson est gaussienne.

#retenir[
  + *L'approximation gaussienne est exacte dans notre cadre.* Elle ne deviendrait fausse qu'avec quelques dizaines de coups par capteur, soit des mesures des milliers de fois plus courtes que dans le cadre.
]

= Méthodes sur cases : MLEM

*Idée.* MLEM est la méthode standard en imagerie nucléaire. On découpe le hangar en cases de 25 cm (3 321 cases) et on estime l'intensité de chaque case par des mises à jour multiplicatives qui maximisent la vraisemblance de Poisson. Les sources sont ensuite les pics de l'image. On compare aussi à la résolution exacte du même problème sur cases (moindres carrés positifs).

#figure(
  image("images/fig_mlem.png", width: 100%),
  caption: [Images obtenues sur un tirage à 5 sources. (a) MLEM, cercle ; (b) MLEM, grille ; (c) résolution exacte sur cases, grille. Cercles rouges : vraies sources (taille selon l'intensité) ; étoile : source centrale.],
) <fig:mlem>

#figure(
  table(
    columns: 5,
    align: (left, center, center, center, center),
    stroke: 0.4pt + luma(180),
    table.header([*Score médian*], [2 sources, cercle], [2 sources, grille], [5 sources, cercle], [5 sources, grille]),
    [ML + BIC], [0,12], [0,001], [0,79], [0,001],
    [MLEM, pics (10 000 itérations)], [1,03], [0,86], [1,00], [0,82],
    [Cases exactes, pics], [1,63], [0,25], [1,59], [0,23],
    [ML + BIC démarré de MLEM], [0,12], [0,001], [0,79], [0,001],
  ),
  caption: [Méthodes sur cases, 100 tirages. Les scores sont des médianes : la moyenne n'a pas été calculée pour cette étude.],
) <tab:mlem>

*MLEM ne converge pas.* Après 10 000 itérations, l'image reste floue (@fig:mlem b), et c'est déjà le cas sans bruit. La source centrale, connue, domine le signal : les mises à jour multiplicatives sont alors minuscules. MLEM ne retrouve que 50 à 90 unités de plutonium sur 100 et détecte moins de 11 % des sources.

*Même résolu exactement, le problème sur cases est moins bon* (0,23 contre 0,001 avec la grille) : une source entre deux cases se répartit sur plusieurs cases, et les pics la placent mal.

#retenir[
  + *Les méthodes sur cases perdent nettement contre ML + BIC*, qui place les sources sans grille.
  + MLEM n'est pas une bonne initialisation non plus : ML + BIC démarré de MLEM donne le même résultat que seul.
]

= Capteurs en hauteur

*Question.* Les capteurs de la grille sont supposés au niveau du sol, juste au-dessus des sources. En pratique, ils sont suspendus. On met tous les capteurs à une hauteur $h$ : le signal d'une source à distance $r$ devient proportionnel à $1 \/ (r^2 + h^2)$. C'est un premier pas vers la 3D.

#figure(
  image("images/fig_hauteur.png", width: 90%),
  caption: [Score moyen de ML + BIC selon la hauteur des capteurs, 100 tirages. Échelle logarithmique.],
) <fig:hauteur>

*Résultat* (@fig:hauteur). Le cercle bouge peu, car ses capteurs sont déjà loin des sources. La grille se dégrade : à 5 sources, 0,002 au sol, 0,010 à 1 m, 0,046 à 2 m (détection 99 % puis 88 %). En hauteur, un capteur voit plusieurs sources à peu près à la même distance, et perd son avantage de proximité. Elle reste cependant vingt fois meilleure que le cercle.

#retenir[
  + *La grille reste très bonne jusqu'à 1 m de hauteur* (score 0,010 à 5 sources).
  + Il faut garder en tête que les résultats de la partie 1 avec la grille sont un cas favorable.
]

= Sources étalées

*Question.* En pratique, le plutonium peut être réparti sur une tache plutôt qu'en un point (dépôt, fuite). On remplace chaque source cherchée par un disque uniforme de rayon $rho$ de 0 à 2 m (100 points), et on regarde si ML + BIC, qui cherche des points, retrouve la tache. On teste aussi une source centrale étalée (rayon de 0 à 1 m), soustraite comme un point ou réestimée. Les capteurs de la grille sont mis à 1 m de hauteur : au sol, un capteur placé sur une tache recevrait un signal infini.

*Lecture du score.* Le score compare la réponse à la tache entière. Même un point parfaitement placé au centre de chaque tache a un score non nul : 0,33 pour $rho = 0","25$ m, 0,67 pour 0,5 m, 1,33 pour 1 m (pointillés de @fig:taches a). C'est la référence pour une méthode qui annonce des points. 50 tirages.

#figure(
  image("images/fig_taches.png", width: 100%),
  caption: [Score moyen avec des sources étalées, 50 tirages. (a) Sources cherchées en disques de rayon $rho$ ; pointillés : un point parfait au centre de chaque tache. (b) Source centrale en disque de rayon $rho_c$, soustraite comme un point ou réestimée. Grille à 1 m de hauteur. Échelle logarithmique en (b).],
) <fig:taches>

*Sur le cercle, ML + BIC trouve le centre des taches.* À 2 sources, son score suit exactement celui du point parfait (0,38 contre 0,33 à 0,25 m, 1,35 contre 1,33 à 1 m). Vue de 5 à 10 m, une tache de 1 m ressemble à un point : ML + BIC la ramène à un point bien placé. Comparé aux centres des taches, son score médian ne passe que de 0,12 à 0,18 jusqu'à 1 m. Prony fait de même à 2 sources, et reste moins bon à 5 sources.

*Avec la grille, ML + BIC peint la tache.* Il annonce plusieurs points sur chaque tache (2,5 sources pour une seule tache de 0,25 m, 5 pour 1 m), et fait mieux que le point parfait : 0,43 contre 0,67 à 0,5 m, 0,67 contre 1,33 à 1 m (2 sources). La masse est bien retrouvée et bien placée, mais l'industriel recevrait une liste de points là où il y a une tache. À 5 sources et au-delà de 0,5 m, la limite de 10 sources annoncées est atteinte.

*Source centrale étalée* (@fig:taches b). Soustraite comme un point, elle laisse un résidu près du centre. Sur le cercle, l'effet est faible jusqu'à 0,5 m (5 sources : 0,83 → 0,87). Avec la grille, il est fort : à 5 sources, le score moyen passe de 0,010 à 0,040 pour $rho_c = 0","1$ m et 0,31 pour 0,5 m, avec de fausses sources autour du centre. La réestimer comme un point est pire avec la grille (score de 11 à 19, hors de la figure) : la source centrale se coupe en plusieurs points proches, dont un seul est retiré, et les autres, de plusieurs centaines d'unités de plutonium, sont annoncés comme sources cherchées. C'est le même défaut qu'avec les gains faux.

#retenir[
  + *Sur le cercle, une tache jusqu'à 1 m est vue comme un point bien placé.* Le cercle ne peut pas dire si une source est étalée.
  + *Avec la grille, ML + BIC découpe chaque tache en plusieurs points.* Un modèle de tache (centre, rayon, masse : un paramètre de plus par source) donnerait une réponse plus lisible.
  + *Une source centrale étalée de 10 cm suffit à gêner la grille.* Il faut la modéliser comme une tache de rayon inconnu, réestimée avec les autres sources, et retirer de la réponse tous les points qui la composent.
]

= Optimisation ou limite d'information ?

*Question.* À 5 sources sur le cercle, ML + BIC échoue dans 94 tirages sur 100 (score supérieur à 0,2). Est-ce parce que l'optimisation rate la bonne solution, ou parce que les mesures ne permettent pas de la distinguer ? La réponse dit s'il vaut la peine d'améliorer la recherche (éclatement des sources, MCMC, réseau de neurones) ou s'il faut d'autres capteurs.

*Méthode.* Pour chaque tirage, on relance ML depuis les vraies sources, au vrai nombre de sources, sans ajout ni retrait : on obtient la meilleure solution proche de la vérité. On compare son critère ($chi^2 + 3 K log M$) et son $chi^2$ à ceux de la solution de ML + BIC. Trois cas :
- le critère de la vérité est meilleur : *l'optimisation a échoué* ;
- le $chi^2$ de la vérité est meilleur, mais pas assez pour payer les sources en plus : *la pénalité tranche* ;
- le $chi^2$ de la vérité n'est pas meilleur : *limite d'information*.

*Résultat.* Sur les 94 échecs, l'optimisation n'est en cause que dans 3 %. La pénalité tranche dans 67 % des cas, mais la vérité n'explique les mesures que de 4 points de $chi^2$ en mieux (médiane), alors que trois paramètres de plus font gagner environ 3 points de $chi^2$ sur du bruit pur : ces cas relèvent aussi de la limite d'information. Les 30 % restants sont des cas de limite d'information franche. Même démarrée des vraies sources, au vrai nombre, ML obtient un score moyen de 0,80, à peine mieux que 0,87. À 2 sources, les 24 échecs sont tous de ce type : la solution de ML est celle qu'on obtient en partant de la vérité.

#retenir[
  + *Sur le cercle, ML + BIC trouve déjà la meilleure solution que permettent les mesures* : l'optimisation n'est en cause que dans 3 % des échecs.
  + *Une meilleure recherche (éclatement, MCMC, réseau) n'améliorera pas le score* sur le cercle. Le MCMC reste utile pour dire à quel point la réponse est incertaine.
  + *Le levier est l'information : ajouter des capteurs*, placés par Fisher.
]

= MCMC à nombre de sources variable

*Idée.* Au lieu d'une seule réponse, le MCMC tire un grand nombre de configurations (nombre, positions et intensités des sources), chacune en proportion de sa probabilité au vu des mesures. On obtient la probabilité de chaque nombre de sources et, pour chaque zone du hangar, la probabilité qu'il y ait une source.

*Méthode.* Loi a priori : nombre de sources uniforme de 0 à 10, positions uniformes dans le hangar, intensités uniformes de 0 à 200 unités de plutonium. Mouvements : déplacement d'une source, changement d'intensité, ajout ou retrait d'une source, éclatement d'une source en deux voisines ou fusion de deux voisines. Quatre chaînes à des températures différentes échangent leurs états pour ne pas rester bloquées. 20 000 itérations par tirage, démarrées de la solution de ML + BIC. Contrôle : sans données, le MCMC retrouve bien la loi a priori (nombre de sources uniforme). Cercle, 100 tirages.

#figure(
  table(
    columns: 3,
    align: (left, center, center),
    stroke: 0.4pt + luma(180),
    table.header([*Score moyen, cercle*], [2 sources], [5 sources]),
    [ML + BIC], [0,14], [0,87],
    [MCMC : meilleure configuration au nombre de sources le plus probable], [0,17], [0,86],
    [MCMC : carte moyenne], [0,26], [0,87],
    [MCMC : moyenne des configurations tirées], [0,26], [0,92],
    [Nombre de sources exact : ML + BIC], [99 %], [18 %],
    [Nombre de sources exact : le plus probable pour le MCMC], [97 %], [24 %],
  ),
  caption: [MCMC et ML + BIC sur le cercle, 100 tirages, environ 2 à 4 minutes de calcul par tirage.],
) <tab:mcmc>

*Pas de gain sur le score*, comme prévu par la section précédente : 0,86 contre 0,87 à 5 sources. Le nombre de sources le plus probable est juste dans 24 % des tirages, contre 18 % pour ML + BIC. Le MCMC donne en moyenne 53 % de probabilité à 3 sources et 28 % à 4. Il préfère souvent 3 sources, ce qui est cohérent : les intensités étant tirées au hasard, l'une des quatre sources est souvent faible.

*Ce que le MCMC apporte : une incertitude fiable source par source.* Pour chaque vraie source, on regarde la probabilité donnée par le MCMC qu'une source soit à moins de 0,5 m. À 5 sources :
- 139 sources sur 400 ont une probabilité supérieure à 0,8 : ML + BIC les trouve toutes ;
- 181 ont une probabilité inférieure à 0,2 : ML + BIC n'en trouve qu'1 % ;
- les 80 restantes, entre 0,2 et 0,8, sont les cas douteux : ML + BIC en trouve la moitié.
Le MCMC dit donc à l'avance quelles sources de ML + BIC sont sûres et lesquelles sont douteuses, ce que ML + BIC seul ne dit pas.

*Calibration.* Une probabilité est fiable si, parmi les zones annoncées à 70 %, sept sur dix contiennent vraiment une source. On le vérifie sur une grille de points tous les 0,5 m : pour chaque point, le MCMC donne la probabilité qu'une source soit à moins de 0,5 m, et on compare à la réalité (100 tirages à 5 sources, 50 à 2 sources). Pour vérifier la convergence, le MCMC est lancé deux fois par tirage, une fois depuis la solution de ML + BIC et une fois depuis un hangar vide.

#figure(
  image("images/fig_calibration.png", width: 90%),
  caption: [Calibration du MCMC sur le cercle : fréquence réelle d'une source à moins de 0,5 m, selon la probabilité annoncée. Points regroupés par classe de probabilité. Deux lancements indépendants par tirage, avec la loi a priori large (orange) et la loi a priori des situations (bleu).],
) <fig:calibration>

- *À 2 sources, le MCMC est bien calibré* et converge : les deux lancements donnent la même réponse (écart des lois du nombre de sources de 0,01 en médiane). Il est même un peu prudent : les zones annoncées à 60 % contiennent une source 7 fois sur 10.
- *À 5 sources, il est trop sûr de lui* : les zones annoncées à 60 % ne contiennent une source que 4 fois sur 10, et celles à 95 % 7 fois sur 10. Les deux lancements ne s'accordent pas toujours : leurs lois du nombre de sources diffèrent de plus de 0,2 dans 17 % des tirages. Une partie de l'écart vient donc de la convergence. Le reste peut venir de la loi a priori du MCMC (nombre de sources de 0 à 10, intensités uniformes), différente de celle qui a servi à tirer les situations.
- Les zones annoncées à plus de 98 % contiennent une source dans 95 à 99 % des cas, à 2 comme à 5 sources.

*Avec la loi a priori des situations.* Même test, avec la loi qui a servi à tirer les situations : nombre de sources fixé à N, positions uniformes, intensités de Dirichlet de somme S. Le nombre de sources étant fixé, les mouvements changent : déplacement d'une source par petits pas, transfert d'intensité entre deux sources (la somme reste S), saut d'une source vers une zone désignée par le résidu. Contrôle : sans données, la chaîne retrouve la loi a priori. Départs : ML + BIC ramené à N sources, et N sources au hasard. Environ 4 minutes par tirage.
- *Le MCMC devient bien calibré à 5 sources* : zones annoncées à 59 % → source dans 55 % des cas, 80 % → 79 %, 94 % → 95 % (départ de ML + BIC). Le départ au hasard est un peu moins bon au-dessus de 70 % (80 % → 74 %, 95 % → 91 %). L'excès de confiance venait donc surtout de la loi a priori, et un peu de la convergence.
- *Le score s'améliore aussi* : la configuration la plus vraisemblable obtient 0,82 contre 0,87 pour ML + BIC à 5 sources, et 0,11 contre 0,15 à 2 sources. La moyenne des configurations tirées reste moins bonne (0,90 et 0,16).
- *Limite* : cette loi suppose connus le nombre de sources et leur masse totale, ce qui n'est pas le cas en pratique. Elle montre que la calibration dépend surtout de la justesse de la loi a priori. Pour l'industriel, il faudrait une loi a priori tirée de son expérience (nombre typique de sources, ordre de grandeur des masses).

*Sur la grille.* Même MCMC (loi a priori large), cercle + grille, 100 tirages à 5 sources et 50 à 2 sources. Sur la grille, la probabilité est concentrée au millimètre : avec les pas du cercle (30 et 5 cm), la chaîne ne bougeait plus. On ajoute un pas de position et un pas d'intensité réglés pendant la chauffe (30 % d'acceptation), puis figés. Environ 13 minutes par tirage. La carte à 0,5 m n'a plus d'intérêt (tout y vaut 0 ou 1) : on vérifie plutôt l'incertitude de position, en comptant combien de fois la vraie source tombe dans l'ellipse de confiance à 50 % et à 90 % donnée par le MCMC.

#figure(
  table(
    columns: 3,
    align: (left, center, center),
    stroke: none,
    table.hline(),
    table.header([], [*2 sources*], [*5 sources*]),
    table.hline(stroke: 0.5pt),
    [Score de ML + BIC], [0,001], [0,002],
    [MCMC démarré de ML + BIC : score], [0,001], [0,002],
    [MCMC démarré du hangar vide : score], [0,15], [0,05],
    [Départ vide bloqué dans une moins bonne solution], [54 %], [62 %],
    [Vraie position dans l'ellipse à 50 % / à 90 %], [51 % / 88 %], [51 % / 89 %],
    [Vraie intensité dans l'intervalle à 50 % / à 90 %], [55 % / 86 %], [50 % / 89 %],
    [Incertitude de position (écart type médian)], [0,13 mm], [0,33 mm],
    table.hline(),
  ),
  caption: [MCMC sur cercle + grille. « Bloqué » : χ² minimal supérieur de plus de 10 à celui du départ de ML + BIC.],
)

- *Démarré de ML + BIC, le MCMC confirme la solution* : bon nombre de sources avec une probabilité de 0,98 en moyenne à 5 sources, même score.
- *Ses incertitudes sont justes* : la vraie source tombe dans l'ellipse à 90 % dans 88 à 89 % des cas, dans celle à 50 % dans 51 % des cas. Même chose pour les intensités. On peut donc donner à l'industriel la position de chaque source à quelques dixièmes de millimètre près (dans le modèle).
- *Démarré du hangar vide, il échoue* plus d'une fois sur deux : il reste bloqué avec des sources en trop qu'il annonce sûres (les zones à plus de 98 % ne contiennent une vraie source que dans 30 % des cas à 2 sources). Les échanges entre températures ne suffisent pas, car les écarts de χ² sont énormes avec 576 capteurs. Sur la grille, le MCMC ne remplace donc pas ML + BIC : il vient après, pour donner les incertitudes.

#figure(
  image("images/fig_incertitude.png", width: 100%),
  caption: [Zones d'incertitude du MCMC sur un même tirage à 5 sources (score de ML + BIC proche de la moyenne sur le cercle), MCMC démarré de ML + BIC. (a) Cercle : le nuage des positions tirées s'étale sur plusieurs mètres autour de la source manquée par ML + BIC (vers x = 5 m, y = 12 m) et reste serré autour des sources sûres. (b) Cercle + grille : les quatre sources sont trouvées et les zones sont invisibles à cette échelle ; à droite, zoom sur chacune, en millimètres. La vraie source 2 tombe hors de l'ellipse à 90 %, ce qui arrive une fois sur dix.],
) <fig:incertitude>

#retenir[
  + *Avec une loi a priori large, le MCMC ne fait pas mieux que ML + BIC sur le score* (0,86 contre 0,87 à 5 sources). Avec la loi des situations (N et masse totale connus), il fait un peu mieux (0,82).
  + *Il dit quelles sources sont sûres* : les sources qu'il donne à plus de 80 % sont toutes trouvées par ML + BIC, celles qu'il donne à moins de 20 % presque jamais.
  + *Sur la grille, démarré de ML + BIC, il donne des incertitudes justes* (vraie source dans l'ellipse à 90 % dans 89 % des cas), mais démarré du hangar vide il reste bloqué une fois sur deux.
  + *Ses probabilités sont fiables à 2 sources. À 5 sources, elles sont trop optimistes avec une loi a priori large, et fiables avec la loi des situations.* La calibration dépend surtout de la loi a priori : avant de donner ces probabilités à l'industriel, il faut une loi a priori tirée de son expérience.
]

= Pistes non testées

- *Murs et atténuation.* Il faudrait un code de transport des rayonnements pour savoir comment les murs et les objets atténuent le signal. Ce n'est pas faisable sans données de l'industriel.
- *ESPRIT et méthodes voisines de Prony.* Elles n'utilisent, comme Prony, que le cercle, et font la même hypothèse. Vu la section sur Prony, le gain attendu est faible.
- *Réseaux de neurones.* Ils n'amélioreraient pas le score sur le cercle (section sur l'optimisation). Ils pourraient accélérer le MCMC en lui proposant des configurations, utile surtout avec la grille.
- *Descente préconditionnée.* Gauss–Newton en est déjà une, et ne faisait pas mieux que ML + BIC en partie 1.

= Suite proposée

+ *Placement des capteurs* : tester Fisher avec un critère adapté à 5 sources (et pas à une seule), et regarder la robustesse à une source centrale mal placée.
+ *Source centrale* : faire de la réestimation la méthode par défaut avec la grille, et ajouter l'estimation des gains des capteurs.
+ *Taches* : ajouter un modèle de tache (centre, rayon, masse), pour les sources cherchées et surtout pour la source centrale.
+ *Hauteur* : passer à des sources en 3D. La hauteur d'une source dépend de l'étage du hangar où elle se trouve : elle ne prend qu'un petit nombre de valeurs connues. On ajoute donc à chaque source une variable discrète (son étage) plutôt qu'une hauteur continue. Pour ML + BIC, cela revient à essayer chaque étage pour chaque source ajoutée, ce qui reste peu coûteux.
+ *Cercle, 5 sources* : l'éclatement des sources annoncées en deux ne corrigerait que 3 % des échecs. Il vaut mieux un MCMC pour quantifier l'incertitude, et des capteurs en plus pour la réduire.

= Annexe : scripts

Les scripts sont dans le dossier `partie2/` à la racine du dépôt. Chacun écrit ses résultats dans `partie2/sorties/` ; `figures.py` produit les figures de ce document.

#table(
  columns: (auto, 1fr),
  stroke: 0.4pt + luma(180),
  [`commun.py`], [cadre commun : capteurs, bruit, ML + BIC, score],
  [`etude_placement.py`], [placement glouton par Fisher, comparaison des dispositions],
  [`etude_crb_centrale.py`], [Cramér–Rao avec la source centrale estimée],
  [`etude_centrale.py`], [source centrale mal connue : soustraite ou réestimée],
  [`etude_seuil.py`], [fausses alarmes, seuil Monte-Carlo, limite de détection],
  [`etude_poisson.py`], [vraisemblance de Poisson exacte],
  [`etude_mlem.py`], [MLEM et cases exactes],
  [`etude_hauteur.py`], [capteurs en hauteur],
  [`etude_taches.py`], [sources étalées],
  [`etude_identifiabilite.py`], [optimisation ou limite d'information],
  [`mcmc.py`, `etude_mcmc.py`], [MCMC à nombre de sources variable],
  [`figure_incertitude.py`], [illustration des zones d'incertitude du MCMC],
  [`etude_calibration.py`], [calibration et convergence du MCMC (options `realiste` : loi a priori des situations, `grille` : cercle + grille)],
  [`figures.py`], [figures],
)
