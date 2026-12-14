// Texte oral de la soutenance du 15/12/2026, diapo par diapo (fichier commun).
// Chacun remplace les « À compléter » de ses diapos. Compiler : typst compile texte_oral.typ
// Les numéros de diapo sont ceux du pied de page de diapo_v3.pdf.

#set document(title: "Soutenance du 15/12 : texte oral")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1 / 1")
#set text(lang: "fr", size: 10.5pt)
#set par(justify: true, spacing: 0.9em)
#set list(spacing: 0.55em, indent: 0.3em)
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.6em, below: 0.8em,
  text(size: 15pt, fill: rgb("#1f4e79"), it.body))
#show heading.where(level: 2): it => block(above: 1.3em, below: 0.6em, width: 100%,
  stroke: (bottom: 0.5pt + rgb("#9db3c9")), inset: (bottom: 3pt),
  text(size: 11.5pt, fill: rgb("#1f4e79"), it.body))

// Repères visuels
#let afaire = text(fill: rgb("#b03a2e"), style: "italic")[À compléter]
#let orateur(nom, duree) = text(size: 9.5pt, fill: luma(90))[Orateur : *#nom* · Durée : #duree]
#let note(corps) = block(fill: rgb("#eef3f8"), inset: 8pt, radius: 3pt, width: 100%, corps)
#let case = box(width: 0.8em, height: 0.8em, stroke: 0.6pt, baseline: 0.1em)

#align(center)[
  #text(size: 18pt, weight: "bold", fill: rgb("#1f4e79"))[Soutenance du 15/12 : texte oral]
  #v(-0.3em)
  #text(size: 11pt, fill: luma(80))[Diapo par diapo · diaporama `diapo_v3.typ` · 25 à 30 minutes]
]

#note[
  *Comment l'utiliser.* Chacun remplit les sections de ses diapos (remplacer #afaire), en puces courtes : ce qu'on dit, pas ce qui est déjà écrit sur la diapo. Indiquer l'orateur et la durée. Avant la répétition, relire ensemble les « Points de cohérence » en fin de document.
]

= Répartition et minutage

#table(
  columns: (1fr, auto, auto, auto),
  align: (left, center, center, center),
  stroke: none, inset: 5pt,
  table.hline(),
  [*Partie*], [*Diapos*], [*Orateur*], [*Durée*],
  table.hline(stroke: 0.5pt),
  [Le problème], [1 à 6], afaire, afaire,
  [Descente de gradient], [8], afaire, afaire,
  [Méthode de Prony], [9], [Florian], [2 min 30],
  [BLASSO], [10], afaire, afaire,
  [ML + BIC], [11], afaire, afaire,
  [Résultats], [12 à 16], [Florian], [6 min 30],
  [Conclusion], [17], afaire, afaire,
  table.hline(stroke: 0.5pt),
  [*Total*], [], [], [*25 à 30 min*],
  table.hline(),
)

= 1. Le problème

== Page de titre et diapo 1 — intercalaire « Le problème »
#orateur(afaire, afaire)

#afaire

== Diapo 2 — Le problème
#orateur(afaire, afaire)

#afaire

== Diapo 3 — Ce que l'on veut minimiser
#orateur(afaire, afaire)

#afaire

== Diapo 4 — Pourquoi c'est difficile
#orateur(afaire, afaire)

#afaire

== Diapo 5 — Cadre expérimental
#orateur(afaire, afaire)

#afaire

#note[
  *À dire ici, car tout le monde s'en sert ensuite.* « 2 sources » = la source centrale + *une* source cherchée (N = 1) ; « 5 sources » = la source centrale + quatre sources cherchées. Dans les deux cas, la source centrale est 100 fois plus intense qu'une source cherchée moyenne.
]

== Diapo 6 — Noter une reconstruction
#orateur(afaire, afaire)

#afaire

#note[
  *À dire ici.* Score de transport : 0 = parfait, 1 = ne rien annoncer, au-dessus de 1 = pire que de ne rien annoncer. Il est pondéré par l'intensité : manquer une petite source coûte peu. Déplacer de l'intensité de plus de $tau = 50$ cm coûte plus cher que de ne pas l'annoncer.
]

= 2. Les méthodes

#note[
  Le même *cas test* sert aux quatre méthodes : deux sources cherchées d'intensités 10 et 90, à 2,7 m l'une de l'autre, cercle seul, cadre du projet. Le présenter une fois, sur la diapo de la descente ; les autres y renvoient.
]

== Diapo 7 — intercalaire « Les méthodes »
#orateur(afaire, afaire)

#afaire

== Diapo 8 — Descente de gradient (méthode de l'industriel)
#orateur(afaire, afaire)

#afaire

== Diapo 9 — Méthode de Prony
#orateur([Florian], [2 min 30])

- *Idée de départ.* Les capteurs sont régulièrement répartis sur un cercle. On peut donc voir les mesures comme un signal qui dépend de l'angle du capteur, et le décomposer en harmoniques, comme un son : une partie constante, une partie qui oscille une fois sur le tour, deux fois, etc. Ce sont les coefficients de Fourier.
- *Ce que fait une source sur ces harmoniques.* Le calcul montre que chaque source y laisse une suite géométrique : chaque harmonique vaut la précédente multipliée par un même nombre, la raison de la suite.
  - La raison donne la *position* de la source : sa direction, et sa distance au centre rapportée au rayon du cercle.
  - Le premier terme de la suite donne son *intensité*.
  - C'est la formule affichée : $c_n$ est l'harmonique numéro $n$, $u_i$ la raison de la source $i$, $w_i$ son premier terme.
  - Cette raison est plus petite que 1 : la suite s'éteint, et d'autant plus vite que la source est proche du centre. Une source proche du centre ne marque que les premières harmoniques.
- *Retrouver les sources revient donc à démêler plusieurs suites géométriques additionnées.* C'est un problème classique, résolu dès 1795 par Prony : on obtient les raisons comme racines d'un polynôme, par un calcul direct.
- *Combien de sources ? (graphique du bas).* On range les harmoniques dans un tableau où chaque ligne est la précédente décalée d'un cran.
  - Sans bruit, ce tableau ne contient que N directions indépendantes, une par source.
  - Pour les compter, on mesure le poids de chaque direction : ce sont les « valeurs singulières » du graphique, rangées de la plus grande à la plus petite. N sont grandes, les autres sont nulles.
  - Avec du bruit, les autres ne sont plus nuls. On simule le bruit seul des capteurs et on regarde jusqu'où il peut monter : c'est le pointillé. On ne garde que les valeurs au-dessus. Le seuil est réglé pour qu'une fausse source n'apparaisse qu'une fois sur cent.
- *Sur le cas test.* La première valeur, la source forte, est largement au-dessus du seuil. La deuxième, la source faible, tombe juste en dessous, au niveau du bruit : Prony n'annonce qu'une source.
  - Cette source fait 98 : elle absorbe la source faible, et elle est placée à environ 50 cm de la forte, entre les deux.
  - Score 1,14 : au-delà de 50 cm d'erreur, déplacer de l'intensité coûte plus cher que de ne rien annoncer.
  - Ce n'est pas un problème de réglage : même avec ce seuil, le meilleur que nous ayons, la source faible est vraiment dans le bruit.
- *Points forts.* Pas d'itération ni de point de départ à choisir : quelques centièmes de seconde. Sans bruit, la méthode retrouve tout, nombre de sources compris.
- *Points faibles.*
  - Il faut des capteurs sur un cercle : des capteurs ailleurs ne servent à rien.
  - L'information d'une source décroît d'une harmonique à la suivante, alors que le bruit de la source centrale touche toutes les harmoniques de la même façon. Une source faible, ou proche du centre, se perd dans le bruit.

== Diapo 10 — BLASSO (résolu par Frank–Wolfe)
#orateur(afaire, afaire)

#afaire

== Diapo 11 — ML + BIC
#orateur(afaire, afaire)

#afaire

= 3. Résultats

== Diapo 12 — intercalaire « Résultats » (transition)
#orateur([Florian], [20 s])

- « Pour comparer les méthodes, on part du cas idéal, sans bruit, puis on passe au cadre du projet. »
- Rappeler les deux cas : « 2 sources », c'est la source centrale et une seule source cherchée ; « 5 sources », la source centrale et quatre sources cherchées.
- Rappeler le score : 0 pour une reconstruction parfaite, 1 si l'on n'annonce rien, au-dessus de 1 c'est pire que de ne rien annoncer.

== Diapo 13 — Sans bruit
#orateur([Florian], [1 min 45])

- *Pourquoi commencer sans bruit.* On voit ce que chaque méthode sait faire dans le meilleur des cas : une méthode qui échoue ici échouera aussi avec du bruit.
- *Lire le graphique.* Une barre par méthode. Pleine : capteurs sur le cercle seul. Hachurée : cercle plus grille de capteurs dans le hangar. Le pointillé à 1, c'est « ne rien annoncer ».
- *Une méthode de plus : Gauss–Newton.* C'est la descente de gradient, mais qui tient compte de la courbure du critère pour choisir la taille de ses pas. On l'a ajoutée pour comprendre pourquoi la descente échoue. Comme la descente, on lui donne le nombre de sources.
- *ML + BIC et Prony retrouvent les sources*, à 2 comme à 5 sources (Prony à 0,002 : quasi parfait).
- *La descente échoue dès 5 sources, même sur le cercle (1,04).* Une source faible change très peu les mesures : le critère est presque plat dans sa direction, et la descente y avance à tout petits pas. Elle atteint sa limite de 20 000 itérations sans converger. Gauss–Newton, qui adapte ses pas, descend à 0,10 : c'est donc bien la lenteur de la descente qui est en cause.
- *Le BLASSO annonce trop de sources à 5 sources (0,52).* Le BLASSO fait payer chaque unité d'intensité annoncée, et ce prix est réglé sur le niveau du bruit. Sans bruit, il est presque nul : rien ne l'empêche d'ajouter de petites sources en trop.
- *Avec la grille, la descente et Gauss–Newton échouent (autour de 1).* Ils partent d'un point au hasard et restent coincés dans un creux du critère qui n'est pas le plus profond, près de leur point de départ.
- Prony n'a qu'une barre : il n'utilise que le cercle.

== Diapo 14 — Dans le cadre du projet
#orateur([Florian], [1 min 45])

- *Le cadre du projet* : le bruit réel des capteurs, qui comptent des particules, et une source centrale 100 fois plus forte qu'une source cherchée moyenne. Chaque barre est une moyenne sur 100 configurations tirées au hasard.
- *À 2 sources, le cercle suffit.* Toutes les méthodes sont autour de 0,13–0,14, sauf la descente (0,19). Ce score vient presque entièrement du déplacement : la source est trouvée, à une dizaine de centimètres près. C'est la précision que permettent les mesures du cercle, quelle que soit la méthode.
- *À 5 sources sur le cercle, aucune méthode ne fait mieux que ne rien annoncer.* Toutes sont autour de 1 ou au-dessus ; la meilleure, ML + BIC, est à 0,87. Elles retrouvent à peu près la quantité totale de plutonium, mais la placent au mauvais endroit.
- *Connaître le nombre de sources n'aide pas* : Gauss–Newton, à qui on le donne, ne fait pas mieux (0,89).
- *Avec la grille, ML + BIC (0,001) et le BLASSO (0,007) sont quasi parfaits.*

== Diapo 15 — Un exemple à 5 sources
#orateur([Florian], [1 min 15])

- *Un seul tirage, pour voir ce que cachent les moyennes.* Ronds verts : vraies sources ; croix orange : sources annoncées.
- *ML + BIC sur le cercle* : les deux sources proches, en haut, sont fusionnées en une seule. Il annonce 3 sources au lieu de 4.
- *La descente sur le cercle*, à qui on donne 4 sources : elle fusionne aussi les deux sources du haut, et place sa quatrième source, une fausse, près de la source centrale.
- *Attention* : sur ce tirage, la descente (0,61) fait aussi bien que ML + BIC (0,62). C'est un hasard du tirage : en moyenne, la descente est à 1,18 et ML + BIC à 0,87.
- *Avec la grille, ML + BIC retrouve les 4 sources* (score 0,00).

== Diapo 16 — Synthèse
#orateur([Florian], [1 min 30])

- *Sur le cercle, à 2 sources, toutes les méthodes se valent*, sauf la descente, moins précise et cent fois plus lente que Gauss–Newton.
- *ML + BIC est la meilleure méthode dans tous les cas* : meilleur score, ou égal au meilleur à quelques centièmes près. Trois raisons :
  - il tient compte du bruit de chaque capteur : un capteur peu fiable compte moins ;
  - il choisit le nombre de sources sans réglage, en n'ajoutant une source que si elle améliore assez l'accord avec les mesures ;
  - il part d'un bon point : chaque nouvelle source est placée là où il reste le plus de signal inexpliqué.
- *Temps de calcul* : de l'ordre de la seconde, négligeable devant la durée d'une campagne de mesures.
- *Message principal : ce qui limite, c'est la disposition des capteurs, pas la méthode.* Avec le cercle seul, on localise une source à côté de la source centrale, mais pas quatre. Des capteurs dans le hangar changent complètement le résultat.

= 4. Conclusion

== Diapo 17 — Conclusion
#orateur(afaire, afaire)

#afaire (la diapo est encore vide dans `diapo_v3.typ`).

= 5. Questions possibles

#table(
  columns: (1fr, 1.6fr, auto),
  align: (left, left, center),
  stroke: none, inset: 5pt,
  table.hline(),
  [*Question*], [*Réponse*], [*Qui*],
  table.hline(stroke: 0.5pt),
  [Pourquoi Prony et le BLASSO ont le même score (1,14) sur le cas test ?],
  [Les deux n'annoncent qu'une source, au même endroit (à 1 cm près) et de même intensité (98) : la source forte, qui absorbe la faible.],
  [Florian],
  [Score au-dessus de 1 alors que la source forte est trouvée ?],
  [Elle est placée à 53 cm. Au-delà de 50 cm, le déplacement coûte plus cher que l'absence d'annonce : nettoyer au mauvais endroit est un échec.],
  [Florian],
  [Pourquoi pas de grille pour Prony ?],
  [La méthode décompose le signal selon l'angle sur le cercle : des capteurs placés ailleurs n'entrent pas dans ce calcul.],
  [Florian],
  [Le BLASSO échoue-t-il à cause de l'algorithme ou du modèle ?],
  [Du modèle, surtout. Il existe une condition théorique (Duval et Peyré) qui garantit que le BLASSO retrouve les vraies sources : à 5 sources sur le cercle, elle n'est vérifiée que dans 6 % des tirages, contre 72 % avec la grille (diapo de secours).],
  afaire,
  [Et un temps de mesure plus long ?],
  [Sur le cercle à 5 sources, même une mesure cent fois plus longue laisse ML + BIC à 0,37 : le verrou est la disposition des capteurs.],
  [Florian],
  [D'où vient le $log K$ du BIC ?],
  [Diapo de secours « D'où vient le $log K$ de ML + BIC ? ».],
  afaire,
  afaire, [], [],
  table.hline(),
)

= 6. Points de cohérence à vérifier ensemble

#set list(marker: case)
- *Mêmes chiffres partout* : les scores cités à l'oral sont ceux du tableau de synthèse (diapo 16) et du rapport (tableau 1).
- *Même définition du score* dans toutes les bouches : 0 parfait, 1 ne rien annoncer, au-dessus de 1 pire que rien.
- *« 2 sources » veut dire $N = 1$* (une source cherchée) : le dire une fois au cadre expérimental, puis s'y tenir.
- *Le cas test (10 et 90, à 2,7 m)* est présenté une seule fois, sur la descente ; les autres y renvoient.
- *BLASSO et Frank–Wolfe* : BLASSO = le problème, Frank–Wolfe = l'algorithme qui le résout. Dire « le BLASSO » pour la méthode.
- *Ce que la diapo BLASSO annonce* (trop de sources quand $lambda$ est petit) colle avec les résultats (0,52 sans bruit à 5 sources).
- *Ce que la diapo ML + BIC annonce* (proche de la meilleure précision possible) colle avec les résultats (quasi parfait avec la grille).
- *Le message final* est le même en synthèse et en conclusion : la disposition des capteurs compte plus que la méthode.
- *Durées* : la somme du tableau de répartition tient en 25 à 30 minutes, avec un peu de marge.
