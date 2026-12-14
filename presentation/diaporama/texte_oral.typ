// Texte oral de la soutenance du 15/12/2026, diapo par diapo (fichier commun).
// Chacun remplace les « À compléter » de ses diapos. Compiler : typst compile texte_oral.typ
// Les numéros de diapo sont ceux du pied de page de diapo_v4.pdf.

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
  #text(size: 11pt, fill: luma(80))[Diapo par diapo · diaporama `diapo_v4.typ` · 25 à 30 minutes]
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
  [Plan et le problème : contexte, état de l'art, modélisation, difficultés], [1 à 7], [Solal], afaire,
  [Méthodes : descente, BLASSO, ML + BIC], [9, 11, 12], [Cyril], afaire,
  [Méthode de Prony], [10], [Florian], [2 min 30],
  [Cadre expérimental], [14], [Cyril], afaire,
  [Évaluer une reconstruction (score)], [15], [Solal], afaire,
  [Résultats], [16 à 19], [Florian], [5 min 30],
  [Ouverture : les taches, pistes pour la suite], [21 à 24], [Solal], afaire,
  table.hline(stroke: 0.5pt),
  [*Total*], [], [], [*25 à 30 min*],
  table.hline(),
)

= 1. Le problème

== Page de titre et diapo 1 — Plan
#orateur([Solal], afaire)

#afaire

== Intercalaire « Le problème »
#orateur([Solal], afaire)

#afaire

== Diapo 3 — Contexte
#orateur([Solal], afaire)

#afaire

== Diapo 4 — État de l'art
#orateur([Solal], afaire)

#afaire

== Diapo 5 — Modélisation
#orateur([Solal], afaire)

#afaire

== Diapo 6 — Pour résumer ce que l'on veut minimiser
#orateur([Solal], afaire)

#afaire

== Diapo 7 — Les difficultés
#orateur([Solal], afaire)

#afaire

= 2. Les méthodes

#note[
  Le même *cas test* sert aux quatre méthodes : deux sources cherchées d'intensités 10 et 90, à 2,7 m l'une de l'autre, cercle seul, cadre du projet. Le présenter une fois, sur la diapo de la descente ; les autres y renvoient.
]

== Intercalaire « Les méthodes »
#orateur([Cyril], afaire)

#afaire

== Diapo 9 — Descente de gradient (méthode de l'industriel)
#orateur([Cyril], afaire)

#afaire

== Diapo 10 — Méthode de Prony
#orateur([Florian], [2 min 30])

- *Idée de départ* : capteurs régulièrement répartis sur un cercle → chaque capteur repéré par son angle, de 0 à 360°
  - mesure de chaque capteur en fonction de son angle = une courbe qui fait le tour du cercle (comme sur la diapo « Les difficultés ») ; une bosse en face de chaque source
  - courbe qui revient à son départ après un tour → décomposée en harmoniques = coefficients de Fourier
- *Chaque source = une suite géométrique* dans ces harmoniques 
  - raison → *position* (direction + distance au centre / rayon du cercle)
  - premier terme → *intensité*
  - formule affichée : $c_n$ = harmonique $n$, $u_i$ = raison de la source $i$, $w_i$ = premier terme
  - raison < 1 → la suite s'éteint, d'autant plus vite que la source est proche du centre
- *Retrouver les sources = démêler plusieurs suites additionnées* : problème classique, Prony (1795) → raisons = racines d'un polynôme, calcul direct
- *Combien de sources ? (graphique du bas)* — rester simple, ne pas entrer dans l'algèbre
  - avec les harmoniques, on remplit une matrice (dite de Hankel)
  - propriété connue : sans bruit, elle a autant de « valeurs singulières » non nulles que de sources
  - en clair : chaque source apporte une composante, la valeur singulière = sa taille
  - graphique du bas : ces valeurs, de la plus grande à la plus petite (échelle log)
  - avec bruit : plus de zéros, le bruit seul crée de petites valeurs → pointillé = jusqu'où le bruit peut monter (simulé)
  - compter les sources = compter les points au-dessus du pointillé
- *Cas test*
  - 1#super[re] valeur (source forte) : largement au-dessus
  - 2#super[e] (source faible) : juste en dessous, au niveau du bruit → 1 seule source annoncée
  - source de 98 : absorbe la faible, placée à ~50 cm de la forte, entre les deux
  - score 1,14 : au-delà de 50 cm d'erreur, déplacer coûte plus cher que ne rien annoncer
  - pas un problème de réglage : même avec notre meilleur seuil, la faible est dans le bruit
- *Points forts* : pas d'itération, pas de point de départ → quelques centièmes de seconde ; sans bruit, retrouve tout, N compris
- *Points faibles*
  - capteurs sur un cercle obligatoires : des capteurs ailleurs ne servent à rien
  - information d'une source qui décroît d'harmonique en harmonique ; bruit de la source centrale partout pareil → source faible ou proche du centre perdue

== Diapo 11 — BLASSO (résolu par Frank–Wolfe)
#orateur([Cyril], afaire)

#afaire

== Diapo 12 — ML + BIC
#orateur([Cyril], afaire)

#afaire

= 3. Résultats

== Intercalaire « Résultats »
#orateur([Cyril], afaire)

#afaire

== Diapo 14 — Cadre expérimental
#orateur([Cyril], afaire)

#afaire

#note[
  *À dire ici, car tout le monde s'en sert ensuite.* « 2 sources » = la source centrale + *une* source cherchée (N = 1) ; « 5 sources » = la source centrale + quatre sources cherchées. Dans les deux cas, la source centrale est 100 fois plus intense qu'une source cherchée moyenne.
]

== Diapo 15 — Évaluer une reconstruction
#orateur([Solal], afaire)

#afaire

#note[
  *À dire ici.* Score de transport : 0 = parfait, 1 = ne rien annoncer, au-dessus de 1 = pire que de ne rien annoncer. Il est pondéré par l'intensité : manquer une petite source coûte peu. Déplacer de l'intensité de plus de $tau = 50$ cm coûte plus cher que de ne pas l'annoncer.
]

== Diapo 16 — Sans bruit
#orateur([Florian], [1 min 30])

- d'abord le cas idéal sans bruit, puis le cadre du projet
- *Pourquoi sans bruit* : meilleur cas possible ; échec ici = échec avec bruit
- *Lecture* : pleine = cercle seul, hachurée = cercle + grille ; pointillé à 1 = ne rien annoncer
- *Gauss–Newton* : descente qui tient compte de la courbure ; ajouté pour diagnostiquer la descente ; reçoit aussi N
- *ML + BIC et Prony retrouvent les sources*, à 2 comme à 5
- *Descente : échec dès 5 sources, même sur le cercle*
  - source faible → critère presque plat dans sa direction → la descente n'avance plus
  - Gauss–Newton → 0,10 : c'est bien la descente qui est en cause
- *BLASSO : trop de sources à 5* : pénalité réglée sur le bruit → sans bruit, presque nulle → petites sources en trop
- *Grille : descente et Gauss–Newton échouent* : départ au hasard → minimum local près du départ

== Diapo 17 — Dans le cadre du projet
#orateur([Florian], [1 min 30])

- *Cadre du projet* : bruit de comptage réel ; centrale 100 × une source cherchée moyenne
- *2 sources : le cercle suffit*
  - toutes à 0,13–0,14, sauf la descente
  - score ≈ que du déplacement : source trouvée à ~10 cm = précision permise par le cercle, quelle que soit la méthode
- *5 sources sur le cercle : rien ne fait mieux que ne rien annoncer*
  - toutes autour de 1 ; meilleure : ML + BIC, 0,87
  - bonne quantité de plutonium, mais mal placée
- *Connaître N n'aide pas* : Gauss–Newton, qui le reçoit, ne fait pas mieux
- *Grille : ML + BIC et BLASSO quasi parfaits*

== Diapo 18 — Un exemple à 5 sources
#orateur([Florian], [1 min])

- *Un tirage, pour voir ce que cachent les moyennes* ; ronds verts = vraies, croix orange = annoncées
- *Descente, cercle* : rate une des 2 sources proches du bas, met une fausse source près de la centrale → 1,09
- *ML + BIC, cercle* : les 2 sources proches du bas fusionnées → 3 annoncées, 0,67
- *Grille : ML + BIC retrouve les 4* → 0

== Diapo 19 — Synthèse
#orateur([Florian], [1 min 30])

- *Cercle, 2 sources : tout se vaut*, sauf la descente
- *ML + BIC meilleur partout* ; 3 raisons :
  - pondère chaque capteur par son bruit
  - choisit N sans réglage (BIC)
  - bon point de départ : chaque source ajoutée là où le résidu est le plus fort
- *Temps* : ~1 s, négligeable devant une campagne de mesures
- *Message principal : la disposition des capteurs limite, pas la méthode*
  - cercle seul : 1 source à côté de la centrale oui, 4 non
  - capteurs dans le hangar → tout change

= 4. Ouverture

== Intercalaire « Ouverture »
#orateur([Solal], afaire)

#afaire

== Diapo 21 — Des sources ponctuelles aux taches
#orateur([Solal], afaire)

#afaire

== Diapo 22 — Une tache est un segment de points
#orateur([Solal], afaire)

#afaire

== Diapo 23 — Ce que voient vraiment les capteurs
#orateur([Solal], afaire)

#afaire

== Diapo 24 — Pistes pour la suite
#orateur([Solal], afaire)

#afaire

= 5. Diapos de secours (annexes)

- *Diapo 26 — Comment marche Gauss–Newton ?* : à afficher si une question porte sur Gauss–Newton.
- *Diapo 27 — Comment marche Prony ?* (Florian) : harmoniques et formule de $c_n$, pourquoi le rang de la matrice de Hankel donne $N$, seuil du bruit (une fausse source sur cent), étapes de l'algorithme. À afficher pour les questions sur Prony.

= 6. Questions possibles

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
  [Comment est fixé le seuil de Prony ?],
  [On simule le bruit seul des capteurs et on prend le niveau qu'il ne dépasse que 1 fois sur 100 : le bruit seul ne crée une fausse source qu'une fois sur cent Diapo de secours 27.],
  [Florian],
  [Pourquoi la matrice a-t-elle autant de valeurs singulières non nulles que de sources ?],
  [Pour une source, les harmoniques forment une suite géométrique : les lignes de la matrice sont toutes proportionnelles, une seule composante. N sources → N composantes Diapo de secours 27.],
  [Florian],
  [Prony n'est-il pas exact sans bruit ? Son score vaut 0,002.],
  [Quasi exact : 0,002 sur une échelle où 1 = ne rien annoncer.],
  [Florian],
  [Pourquoi la descente échoue-t-elle sans bruit à 5 sources ?],
  [Une source faible rend le critère presque plat dans sa direction : la descente atteint sa limite de 20 000 itérations sans converger. Gauss–Newton, qui tient compte de la courbure, descend à 0,10.],
  [Florian],
  [Pourquoi ce tirage-là ?],
  [Choisi proche des moyennes sur 100 tirages : descente 1,09 (moyenne 1,18), ML + BIC cercle 0,67 (0,87), grille 0 (0,001).],
  [Florian],
  [Combien de tirages derrière chaque barre ?],
  [100 configurations tirées au hasard, les mêmes pour toutes les méthodes.],
  [Florian],
  [D'où vient le $log K$ du BIC ?],
  [Diapo de secours « D'où vient le $log K$ de ML + BIC ? ».],
  afaire,
  afaire, [], [],
  table.hline(),
)

= 7. Points de cohérence à vérifier ensemble

#set list(marker: case)
- *Mêmes chiffres partout* : les scores cités à l'oral sont ceux du tableau de synthèse (diapo 19) et du rapport (tableau 1).
- *Même définition du score* dans toutes les bouches : 0 parfait, 1 ne rien annoncer, au-dessus de 1 pire que rien.
- *« 2 sources » veut dire $N = 1$* (une source cherchée) : le dire une fois au cadre expérimental, puis s'y tenir.
- *Le cas test (10 et 90, à 2,7 m)* est présenté une seule fois, sur la descente ; les autres y renvoient.
- *BLASSO et Frank–Wolfe* : BLASSO = le problème, Frank–Wolfe = l'algorithme qui le résout. Dire « le BLASSO » pour la méthode.
- *Ce que la diapo BLASSO annonce* (trop de sources quand $lambda$ est petit) colle avec les résultats (0,52 sans bruit à 5 sources).
- *Ce que la diapo ML + BIC annonce* (proche de la meilleure précision possible) colle avec les résultats (quasi parfait avec la grille).
- *Le message final* est le même en synthèse et en conclusion : la disposition des capteurs compte plus que la méthode.
- *Durées* : la somme du tableau de répartition tient en 25 à 30 minutes, avec un peu de marge.
