// Diaporama v3 (soutenance du 15/12/2026) : cadre, méthodes, résultats sur les cas à 2 et 5 sources.
// Figures : python figures_diapo.py (fig_precision, fig_dur) et python figures_methodes.py
// (fig_m_*, cas test à deux sources) ; images/fig_r_cadre.png = images/fig_cadre.png du rapport.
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

#set text(size: 18pt)
#set par(spacing: 0.7em)
#set list(spacing: 0.5em)

// encadré pour les formules clés
#let cle(body) = block(fill: rgb("#eef3f8"), inset: 9pt, radius: 4pt, width: 100%, body)
#let petit(body) = text(size: 13pt, fill: luma(90), body)
#let plus(body) = text(fill: rgb("#1b7a4a"), body)
#let moins(body) = text(fill: rgb("#b03a2e"), body)

#title-slide()

= Le cadre

== Modèle et problème inverse

#grid(columns: (1.2fr, 1fr), gutter: 1em,
  [
    - Hangar $D = [0, 10] times [0, 20]$, $N$ sources *inconnues* $(z_i, I_i)$, $theta = (z_1, I_1, dots, z_N, I_N)$
    - Source centrale *connue* $I_c$ en $c = (5, 10)$ (étoile)
    - $K = 64$ capteurs $s_k$ sur le cercle (+ grille : 576 capteurs)

    #cle[
      $ phi(s, z) = 1 / norm(s - z)^2 , quad Phi_theta (s_k) = sum_(i=1)^N I_i thin phi(s_k, z_i) $
      $ hat(theta) = op("arg min")_(z_i in D, thin I_i >= 0) thin sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 $
    ]
    *Bruit de comptage* : $n_k tilde "Poisson"(a thin Phi_k^"tot")$, d'où
    $y_k^"brut" approx Phi_k^"tot" + sqrt(Phi_k^"tot" \/ a) thin epsilon_k$.
    On retire le signal de la source centrale, *pas son bruit*.
  ],
  [
    #image("images/fig_precision.png", width: 100%)
    #petit[Précision atteignable sur la position d'une source d'intensité 25 (Cramér–Rao), cas à 5 sources ($I_c = 25 S$) : la source centrale (étoile) noie le centre du hangar vu du cercle.]
  ],
)

== Pourquoi c'est difficile

#grid(columns: (1fr, 1fr), gutter: 1.5em,
  [
    *Non convexe.* $Phi_theta$ est non linéaire en les positions $arrow.r$ minima locaux.

    *Mal posé au sens d'Hadamard.* Une source faible change très peu les mesures : pas de stabilité.

    *Bien posé au sens de Tikhonov.* En restreignant les solutions ($N$ borné, sources séparées, $I_i >= I_min$), on retrouve la stabilité.
  ],
  [
    *$N$ inconnu.* Le critère baisse toujours quand on ajoute une source : il faut une règle pour choisir $N$.

    *$1 \/ r^2$ varie lentement vu du cercle.* Deux sources proches donnent presque les mêmes mesures, noyées dans le bruit de la source centrale.
  ],
)

== Un problème dur : 8 sources, $I_c = 100 S$

#align(center, image("images/fig_dur.png", height: 72%))
#petit[8 sources de somme $S$, source centrale $I_c = 100 S$, bruit de comptage, cercle seul. Score de transport : 0 = parfait, 1 = ne rien annoncer.]

= Les méthodes

// Même situation sur les trois diapositives : 2 sources (intensités 10 et 90, à 2,7 l'une de l'autre),
// I_c = 100 S, bruit de comptage, cercle seul.

== Descente de gradient (méthode de l'industriel)

#grid(columns: (1.35fr, 1fr), gutter: 1em,
  [
    *Idée* : $N$ donné, partir d'un point au hasard et descendre la pente de l'écart aux mesures.
    #cle[
      $ L(theta) = 1/2 sum_k (Phi_theta (s_k) - y_k)^2 $
      $ theta_(n+1) = P_C (theta_n - eta_n nabla L(theta_n)) $
    ]
    #petit[$P_C$ : projection sur $D$ et $I >= 0$ ; pas $eta_n$ par la règle d'Armijo.]

    #plus[*Garantie*] : converge vers un minimum *local*.

    #moins[*Limitations*]
    - $N$ doit être connu ; le résultat dépend du départ
    - *Conditionnement* : une source faible rend la perte très plate, il faut $tilde kappa$ itérations
    - Écart non pondéré : les capteurs bruités comptent autant que les autres
  ],
  [
    #image("images/fig_m_descente.png", height: 82%)
    #petit[20 000 itérations : la source forte est coupée en deux (41 et 58, à 1,3 de part et d'autre) et la faible est perdue. Score 1,99 : pire que ne rien annoncer.]
  ],
)

== BLASSO (Frank–Wolfe glissant)

#grid(columns: (1.35fr, 1fr), gutter: 1em,
  [
    *Idée* : chercher une *mesure* $mu = sum_i I_i delta_(z_i)$ : le problème devient *convexe* et $N$ en découle.
    #cle[
      $ min_(mu >= 0) thin 1/2 sum_k ((y_k - integral phi(s_k, z) dif mu(z)) / sigma_k)^2 + lambda thin mu(D) $
      $ eta(z) = 1/lambda sum_k tilde(phi)_k (z) thin r_k / sigma_k , quad r = y - Phi_mu $
    ]
    #petit[$tilde(phi)_k (z)$ : signature $phi(s_k, z) \/ sigma_k$, normalisée.]

    *Ajouter une source* : mettre $epsilon$ en $z$ change le critère de $epsilon lambda (1 - eta(z))$. On ajoute en $op("arg max") eta$ tant que $max eta > 1$, puis on fait glisser positions et intensités.

    #plus[*Garantie*] : $max eta <= 1$ certifie le minimum global ; reconstruction exacte sous conditions (Duval–Peyré).

    #moins[*Limitations*] : dépend de $lambda$ (sources parasites ou perdues), intensités biaisées.
  ],
  [
    #image("images/fig_m_blasso.png", height: 76%)
    #petit[Fond : $eta(z)$ sans aucune source. Une seule source annoncée (98), décalée de 0,5 vers la faible, qu'elle absorbe. Score 1,14.]
  ],
)

== ML + BIC

#grid(columns: (1.35fr, 1fr), gutter: 1em,
  [
    *Idée* : séparer *où* (maximum de vraisemblance) et *combien* (critère BIC).
    #cle[
      $ hat(theta)_N = op("arg min")_theta chi^2 (theta), quad chi^2 (theta) = sum_k ((y_k - Phi_theta (s_k)) / sigma_k)^2 $
      $ C(N) = chi^2 (hat(theta)_N) + 3 N log K $
    ]
    *Algorithme glouton* : ajouter une source là où le résidu ressemble le plus à $phi$, réajuster tout $theta$, s'arrêter quand $C(N)$ remonte.

    #plus[*Garanties*] : approche la borne de Cramér–Rao quand le bruit est faible ; une source n'est gardée que si elle baisse $chi^2$ d'au moins $3 log K approx 12","5$.

    #moins[*Limitations*] : non convexe (initialisation), $sigma_k$ supposés connus, la plus lente.
  ],
  [
    #image("images/fig_m_mlbic.png", height: 82%)
    #petit[Les deux sources sont trouvées ; minimum de $C(N)$ en $N = 2$.]
  ],
)

= Résultats

== Nos cas de référence : 2 et 5 sources

#align(center, image("images/fig_r_cadre.png", height: 74%))
#petit[Source centrale 100 fois plus forte qu'une source cherchée moyenne ($I_c = 100 S$ à 2 sources, $25 S$ à 5 sources), bruit de comptage $sigma = 1","6 dot 10^(-3)$, 100 tirages par barre. Score = plutonium manqué + intensité en trop + déplacement.]

== Synthèse

#grid(columns: (1.25fr, 1fr), gutter: 1.2em,
  [
    #set text(size: 15pt)
    #table(
      columns: (auto, 1fr, 1fr, 1fr, 1fr),
      align: (left, center, center, center, center),
      stroke: none, inset: 5pt,
      table.hline(),
      [], table.cell(colspan: 2)[*2 sources*], table.cell(colspan: 2)[*5 sources*],
      [], [Cercle], [\+ grille], [Cercle], [\+ grille],
      table.hline(stroke: 0.5pt),
      [Descente], [0,19], [1,00], [1,18], [1,08],
      [Gauss–Newton], [*0,13*], [1,03], [0,89], [1,12],
      [*ML + BIC*], [0,14], [*0,001*], [*0,87*], [*0,001*],
      [BLASSO], [*0,13*], [*0,001*], [1,26], [0,007],
      [Prony], [0,14], [0,14], [1,16], [1,16],
      table.hline(),
    )
    #petit[Score de transport moyen (0 = parfait, 1 = ne rien annoncer), cadre du projet, 100 tirages par case.]
  ],
  [
    - *2 sources* : le cercle suffit, toutes les méthodes se valent sauf la descente.
    - *5 sources* : le cercle ne suffit plus ; avec la grille, *ML + BIC est quasi parfait*.
    - *Pondérer par le bruit* est indispensable : sans elle, la descente échoue avec la grille.
    #cle[Le facteur limitant est la *disposition des capteurs*, pas la méthode.]
  ],
)
