// Diaporama v3 (soutenance du 15/12/2026, 20 minutes, 16 diapositives) : problème, cadre, méthodes, résultats.
// Figures : python figures_soutenance.py (fig_s_*), python figures_diapo.py (fig_precision),
// python figures_methodes.py (fig_m_*, cas test à deux sources).
// Compiler : typst compile diapo_v3.typ
#import "@preview/touying:0.6.1": *
#import themes.university: *

#set text(lang: "fr")

#show: university-theme.with(
  aspect-ratio: "16-9",
  config-info(
    title: [Localiser des sources faibles près d'une source forte],
    subtitle: [Cadre, méthodes et résultats],
    author: [Cyril, Florian, Solal],
    institution: [École polytechnique · EA recherche],
    date: [15/12/2026],
  ),
)

#set text(size: 20pt)
#set par(spacing: 0.7em)
#set list(spacing: 0.6em)

#let cle(body) = block(fill: rgb("#eef3f8"), inset: 10pt, radius: 4pt, width: 100%, body)
#let petit(body) = text(size: 15pt, fill: luma(80), body)
#let plus(body) = text(fill: rgb("#1b7a4a"), body)
#let moins(body) = text(fill: rgb("#b03a2e"), body)
#let message(body) = align(center, block(fill: rgb("#eef3f8"), inset: 10pt, radius: 4pt, text(size: 21pt, body)))

#title-slide()


== Le problème

#grid(columns: (1fr, 1.3fr), gutter: 1.5em,
  align(center + horizon, image("images/fig_s_probleme.png", width: 100%)),
  [
    #v(0.5em)
    - Retrouver la *position* et l'*intensité* de sources de plutonium *faibles* dans un hangar.
    - Une source *centrale connue*, 100 fois plus forte qu'une source cherchée.
    - Des capteurs autour du hangar mesurent le flux reçu.

    #cle[
      Modèle choisi : $ y_k = sum_i I_i / norm(s_k - z_i)^2 + "bruit" $
    ]

    - On retire le signal de la source centrale, *pas son bruit* : c'est lui qui masque les sources faibles.
  ],
)

== Pourquoi c'est difficile

#align(center, image("images/fig_s_difficile.png", height: 60%))
#grid(columns: (1fr, 1fr, 1fr), gutter: 1em,
  cle[*Une ou deux sources ?* Vu des capteurs, les mesures sont presque identiques, l'écart est sous le bruit.],
  cle[*Combien de sources ?* Le nombre $N$ est inconnu ; ajouter une source améliore toujours l'ajustement.],
  cle[*Minima locaux.* Le critère n'est pas convexe en les positions.],
)

== Où est l'information ?

#align(center, image("images/fig_precision.png", height: 74%))
#message[Vu du cercle, la source centrale *noie le centre du hangar*. Des capteurs à l'intérieur lèvent ce verrou.]
#petit[Précision atteignable sur la position d'une source d'intensité 25 (borne de Cramér–Rao), cas à 5 sources.]

== Cadre expérimental

#align(center, image("images/fig_s_cadre.png", height: 58%))
#grid(columns: (1fr, 1fr), gutter: 1.5em,
  [
    - *Deux cas* : 2 sources et 5 sources (centrale comprise).
    - Source centrale *100 fois* une source cherchée moyenne.
  ],
  [
    - *100 tirages* : positions et intensités au hasard.
    - Bruit de comptage, environ $4 dot 10^5$ coups par capteur.
    - Deux dispositions : *cercle seul* ou *cercle + grille*.
  ],
)

== Noter une reconstruction

#align(center, image("images/fig_s_score.png", height: 66%))
#message[*Score de transport* : la quantité de plutonium mal placée, rapportée au total. \ 0 = parfait #h(1em) · #h(1em) 1 = ne rien annoncer #h(1em) · #h(1em) au-dessus de 1 = pire que rien]


// Même cas test sur les quatre diapositives : 2 sources (intensités 10 et 90, à 2,7 l'une de l'autre),
// source centrale 100 fois plus forte, bruit de comptage, cercle seul.

== Descente de gradient (méthode de l'industriel)

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #v(0.5em)
    *Idée* : le nombre de sources $N$ est donné ; on part d'un point au hasard et on descend la pente de l'écart aux mesures.
    #cle[$ L(theta) = 1/2 sum_k (Phi_theta (s_k) - y_k)^2 $]
    #v(0.5em)
    #plus[*+*] simple, converge vers un minimum local.

    #moins[*−*] $N$ doit être connu ; une source faible rend la pente très plate : convergence lente.
    #v(1em)
    #petit[Cas test (sources de 10 et 90) : la forte est coupée en deux, la faible perdue. Score 1,99.]
  ],
  align(center, image("images/fig_m_descente.png", height: 88%)),
)

== Méthode de Prony

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #v(0.5em)
    *Idée* : sur un cercle, chaque source laisse une suite géométrique dans les coefficients de Fourier des mesures. Le nombre de suites donne $N$, leurs raisons les positions.
    #cle[$ c_n = sum_(i=1)^N w_i thin u_i^n $]
    #v(0.5em)
    #plus[*+*] exacte sans bruit, instantanée, donne $N$.

    #moins[*−*] capteurs sur un cercle seulement ; une source faible passe sous le seuil du bruit.
    #v(1em)
    #petit[Cas test : la 2#super[e] valeur singulière passe sous le seuil, 1 source annoncée. Score 1,14.]
  ],
  align(center, image("images/fig_m_prony.png", height: 88%)),
)

== BLASSO

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #v(0.5em)
    *Idée* : chercher une distribution de plutonium plutôt qu'une liste de sources. Le problème devient *convexe*, $N$ en découle ; une pénalité $lambda$ évite les sources parasites.
    #cle[$ min_(mu >= 0) thin 1/2 chi^2 (mu) + lambda thin mu(D) $]
    #v(0.5em)
    #plus[*+*] un certificat dit quand le minimum global est atteint.

    #moins[*−*] dépend du réglage de $lambda$ ; intensités biaisées.
    #v(1em)
    #petit[Cas test : une seule source annoncée, qui absorbe la faible. Score 1,14.]
  ],
  align(center, image("images/fig_m_blasso.png", height: 80%)),
)

== ML + BIC

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #v(0.5em)
    *Idée* : séparer *où* (meilleur ajustement aux mesures, pondéré par le bruit) et *combien* (on ajoute des sources tant que le gain dépasse une pénalité).
    #cle[$ C(N) = chi^2 (hat(theta)_N) + 3 N log K $]
    #v(0.5em)
    #plus[*+*] proche de la meilleure précision possible quand le bruit est faible.

    #moins[*−*] non convexe, la plus lente.
    #v(1em)
    #petit[Cas test : les deux sources sont trouvées, $C(N)$ minimal en $N = 2$. Score 0,24.]
  ],
  align(center, image("images/fig_m_mlbic.png", height: 88%)),
)

== Sur le cas test

#v(1em)
#grid(columns: (1fr, 1fr, 1fr, 1fr), gutter: 0.8em,
  ..((("1,99", "Descente", [la forte coupée en deux, la faible perdue]),
      ("1,14", "Prony", [la faible sous le seuil du bruit]),
      ("1,14", "BLASSO", [une source, décalée vers la faible]),
      ("0,24", "ML + BIC", [les 2 sources retrouvées]))
    .map(((s, m, d)) => cle[
      #align(center)[#text(size: 40pt, weight: "bold", s) \ #text(size: 22pt)[*#m*] \ #text(size: 17pt, d)]
    ]))
)
#v(1em)
#message[Un seul tirage : la suite porte sur 100 tirages par cas.]


== Sans bruit : ce que chaque méthode sait faire

#align(center, image("images/fig_s_sans_bruit.png", height: 70%))
#message[*ML + BIC et Prony sont exacts.* Avec la grille, les méthodes parties au hasard échouent.]

== Dans le cadre du projet

#align(center, image("images/fig_s_cadre_res.png", height: 70%))
#message[2 sources : le cercle suffit. #h(0.6em) 5 sources : *il faut la grille*, et ML + BIC devient quasi parfait.]

== Un exemple à 5 sources

#align(center, image("images/fig_s_exemple5.png", height: 72%))
#message[Sur le cercle, les sources proches se confondent. Avec la grille, les 4 sont retrouvées.]

== Robustesse : la durée de mesure

#align(center, image("images/fig_s_robustesse.png", height: 70%))
#message[Avec la grille, une mesure *100 fois plus courte* suffit. Sur le cercle, même 100 fois plus longue ne suffit pas.]

== Synthèse

#grid(columns: (1.2fr, 1fr), gutter: 1.5em,
  [
    #set text(size: 18pt)
    #table(
      columns: (auto, 1fr, 1fr, 1fr, 1fr),
      align: (left, center, center, center, center),
      stroke: none, inset: 6pt,
      table.hline(),
      [], table.cell(colspan: 2)[*2 sources*], table.cell(colspan: 2)[*5 sources*],
      [], [Cercle], [\+ grille], [Cercle], [\+ grille],
      table.hline(stroke: 0.5pt),
      [Descente], [0,19], [1,00], [1,18], [1,08],
      [Gauss–Newton], [*0,13*], [1,03], [0,89], [1,12],
      [*ML + BIC*], [0,14], [*0,001*], [*0,87*], [*0,001*],
      [BLASSO], [*0,13*], [*0,001*], [1,26], [0,007],
      [Prony], [0,14], [--], [1,16], [--],
      table.hline(),
    )
    #petit[Score de transport moyen, cadre du projet, 100 tirages par case. Prony n'utilise que le cercle.]
  ],
  [
    #v(0.5em)
    - *2 sources* : toutes les méthodes se valent, sauf la descente.
    - *5 sources* : avec la grille, *ML + BIC est quasi parfait*.
    - Le point de départ compte : partir au hasard ne suffit pas.
    #v(0.5em)
    #cle[Le facteur limitant est la *disposition des capteurs*, pas la méthode.]
  ],
)
