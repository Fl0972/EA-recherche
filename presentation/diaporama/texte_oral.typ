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
  #text(size: 11pt, fill: luma(80))[Diapo par diapo · diaporama `diapo_v3.typ` · 20 minutes]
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
  [Méthode de Prony], [9], [Florian], [1 min 30],
  [BLASSO], [10], afaire, afaire,
  [ML + BIC], [11], afaire, afaire,
  [Résultats], [12 à 16], [Florian], [4 min 30],
  [Conclusion], [17], afaire, afaire,
  table.hline(stroke: 0.5pt),
  [*Total*], [], [], [*20 min*],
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
#orateur([Florian], [1 min 30])

- *Idée.* Quand les capteurs sont régulièrement répartis sur un cercle, on décompose les mesures en série de Fourier selon l'angle du capteur.
- *Chaque source laisse une suite géométrique* dans ces coefficients $c_n$ : la raison $u_i$ donne la *position* ($u_i = overline(z_i) \/ R$, de module $< 1$), le coefficient $w_i$ donne l'*intensité*.
- *Retrouver les sources, c'est démêler $N$ suites géométriques mélangées* : un problème algébrique classique, résolu par la méthode de Prony.
- *Comment on obtient $N$ (graphique du bas).* On range les coefficients dans une matrice de Hankel.
  - Sans bruit, elle a exactement $N$ valeurs singulières non nulles.
  - Avec du bruit, on compte celles qui dépassent un seuil fixé par le bruit simulé des capteurs (le pointillé). Ce seuil est réglé pour qu'une fausse source n'apparaisse qu'une fois sur cent.
- *Le cas test.*
  - La 2#super[e] valeur singulière passe juste sous le seuil : Prony annonce une seule source.
  - Elle vaut 98 : elle absorbe la faible, et elle est placée à environ 50 cm de la forte, entre les deux.
  - Score 1,14 : déplacer de l'intensité de plus de 50 cm coûte plus cher que de ne rien annoncer.
- *Points forts.* Calcul direct, sans itération : quelques centièmes de seconde. Sans bruit, la méthode est quasi exacte et donne $N$ toute seule.
- *Points faibles.*
  - Il faut des capteurs sur un cercle ; la méthode ne profite pas de capteurs supplémentaires.
  - Très sensible au bruit : l'information d'une source décroît comme $(abs(z_i) \/ R)^n$, alors que le bruit de la source centrale touche tous les coefficients.
  - Une source faible, ou proche d'une autre, passe sous le seuil.

== Diapo 10 — BLASSO (résolu par Frank–Wolfe)
#orateur(afaire, afaire)

#afaire

== Diapo 11 — ML + BIC
#orateur(afaire, afaire)

#afaire

= 3. Résultats

== Diapo 12 — intercalaire « Résultats » (transition)
#orateur([Florian], [15 s])

- « On a quatre méthodes. Pour les comparer, on part du cas idéal sans bruit, puis on passe au cadre du projet. »
- Rappeler les deux cas (2 sources = une source cherchée ; 5 sources = quatre) et le score (0 parfait, 1 ne rien annoncer).

== Diapo 13 — Sans bruit
#orateur([Florian], [1 min])

- *But* : voir ce que chaque méthode sait faire dans le meilleur des cas. Une méthode qui échoue ici échouera aussi avec du bruit.
- *ML + BIC et Prony retrouvent les sources*, à 2 comme à 5 sources. Prony est à 0,002 : quasi exact.
- *La descente échoue dès 5 sources, même sur le cercle (1,04).*
  - Cause : le conditionnement. Une source faible rend le critère presque plat dans sa direction ; la descente atteint son plafond de 20 000 itérations.
  - Preuve : Gauss–Newton, qui corrige ce défaut, descend à 0,10.
- *Le BLASSO annonce trop de sources à 5 sources (0,52).* Sans bruit, sa pénalité $lambda$ est presque nulle : rien ne l'empêche d'ajouter de petites sources parasites.
- *Avec la grille, la descente et Gauss–Newton échouent (environ 1).* Partis au hasard, ils restent bloqués dans un minimum local près de leur point de départ.
- *Prony n'a qu'une barre* : il n'utilise que le cercle.

== Diapo 14 — Dans le cadre du projet
#orateur([Florian], [1 min 15])

- *Cadre du projet* : bruit de comptage réaliste, source centrale 100 fois plus forte. Chaque barre = moyenne sur 100 tirages.
- *2 sources : le cercle suffit.* Toutes les méthodes sont autour de 0,13–0,14, sauf la descente (0,19). Presque tout ce score est du déplacement : la source est trouvée à environ 10 cm près, la précision que permettent les mesures du cercle.
- *5 sources sur le cercle : aucune méthode ne fait mieux que ne rien annoncer.* Toutes sont autour de 1 ou au-dessus (0,87 au mieux, pour ML + BIC). Elles retrouvent à peu près la quantité totale de plutonium, mais la placent au mauvais endroit.
- *Le nombre de sources n'est pas le problème* : Gauss–Newton, à qui on donne le bon $N$, ne fait pas mieux (0,89).
- *Avec la grille, ML + BIC (0,001) et le BLASSO (0,007) sont quasi parfaits.*

== Diapo 15 — Un exemple à 5 sources
#orateur([Florian], [1 min])

- *Un seul tirage, pour voir ce que cachent les moyennes.* Même configuration que sur la diapo du cadre expérimental.
- *ML + BIC sur le cercle* : les deux sources proches du haut sont fusionnées en une seule ; 3 sources annoncées au lieu de 4.
- *Descente sur le cercle (avec $N = 4$ donné)* : elle fusionne aussi les deux sources du haut et place sa 4#super[e] source, une fausse, près de la source centrale.
- *Attention : sur ce tirage, la descente (0,61) fait aussi bien que ML + BIC (0,62).* C'est un hasard du tirage : en moyenne, la descente est à 1,18 et ML + BIC à 0,87 (diapo précédente).
- *Avec la grille, ML + BIC retrouve les 4 sources* (score 0,00).

== Diapo 16 — Synthèse
#orateur([Florian], [1 min])

- *Sur le cercle, à 2 sources, toutes les méthodes se valent*, sauf la descente, moins précise et cent fois plus lente que Gauss–Newton.
- *ML + BIC est la meilleure méthode dans tous les cas* (meilleur score, ou égal au meilleur aux fluctuations de tirage près). Trois raisons :
  - il pondère chaque capteur par son bruit ;
  - il choisit le nombre de sources sans paramètre à régler ;
  - il part d'un bon point : chaque source est ajoutée là où le résidu ressemble le plus à une source.
- *Temps de calcul* : de l'ordre de la seconde, négligeable devant une campagne de mesures. Prony est instantané, la descente la plus lente.
- *Message principal : le facteur limitant est la disposition des capteurs, pas la méthode.* Avec le cercle seul, on localise une source à côté de la source centrale, mais pas quatre. Des capteurs dans le hangar changent complètement le résultat.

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
  [Les deux annoncent une seule source, au même endroit (à 1 cm près) et de même intensité (98), qui absorbe la source faible.],
  [Florian],
  [Score au-dessus de 1 alors que la source forte est trouvée ?],
  [Elle est placée à 53 cm. Au-delà de 50 cm, le déplacement coûte plus cher que l'absence d'annonce : nettoyer au mauvais endroit est un échec.],
  [Florian],
  [Pourquoi pas de grille pour Prony ?],
  [La méthode repose sur la série de Fourier le long du cercle : des capteurs ailleurs ne rentrent pas dans ce calcul.],
  [Florian],
  [Le BLASSO échoue-t-il à cause de l'algorithme ou du modèle ?],
  [Du modèle, surtout : à 5 sources sur le cercle, la condition de Duval–Peyré n'est vérifiée que dans 6 % des tirages, contre 72 % avec la grille (diapo de secours).],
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
- *Durées* : la somme du tableau de répartition tient en 20 minutes.
