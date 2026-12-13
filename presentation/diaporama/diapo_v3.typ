// Diaporama v3 (soutenance du 15/12/2026, 20 minutes) : problème, cadre, méthodes, résultats.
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
#let plus(body) = text(fill: rgb("#1b7a4a"), weight: "bold", size: 26pt, body)
#let moins(body) = text(fill: rgb("#b03a2e"), weight: "bold", size: 26pt, body)
#let message(body) = align(center, block(fill: rgb("#eef3f8"), inset: 10pt, radius: 4pt, text(size: 21pt, body)))

#title-slide()

= Le problème

== Le problème

#grid(columns: (1fr, 1.3fr), gutter: 1.5em,
  align(center + horizon, image("images/fig_s_probleme.png", width: 100%)),
  [
    #v(0.5em)
    - Retrouver la *position* $z_i$ et l'*intensité* $I_i$ de $N$ sources de plutonium *faibles* dans un hangar de 10 m × 20 m.
    - Une source *centrale connue*, 100 fois plus forte qu'une source cherchée.
  
    - $K$ capteurs, placés en $s_k$ autour du hangar, mesurent le flux reçu.

    #cle[
      Modèle choisi (signal en unité arbitraire) : $ y_k = underbrace(sum_(i=1)^N I_i / norm(s_k - z_i)^2, Phi_theta (s_k)) + "bruit" $
    ]

    - On retire le signal de la source centrale, *pas son bruit* : c'est lui qui masque les sources faibles.
  ],
)

== Ce que l'on veut minimiser

#v(0.5em)
On cherche les sources $theta = (z_1, I_1, dots, z_N, I_N)$ qui expliquent le mieux les mesures :
#cle[#text(size: 24pt)[$ hat(theta) = op("arg min", limits: #true)_(z_i in "hangar", thin I_i >= 0) thin chi^2 (theta) , quad quad
  chi^2 (theta) = sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 $]]
#v(0.3em)
avec le signal prédit au capteur $s_k$ :
#cle[#text(size: 24pt)[$ Phi_theta (s_k) = sum_(i=1)^N I_i / norm(s_k - z_i)^2 $]]
#v(0.3em)
- $y_k$ : mesure du capteur $k$, signal de la source centrale retiré.
- $sigma_k$ : écart type du bruit. Un capteur *bruité* compte moins qu'un capteur *précis*.

== Pourquoi c'est difficile

#align(center, image("images/fig_s_difficile.png", height: 60%))
#grid(columns: (1fr, 1fr, 1fr), gutter: 1em,
  // σ_k / signal d'une source moyenne à la distance R : 0,047 / 0,2 (5 sources, I_c = 25 S).
  cle[*Bruit fort.* $sigma_k prop sqrt(y_k^"brut")$, source centrale comprise : environ $1\/4$ du signal d'une source moyenne (cas à 5 sources).],
  cle[*Combien de sources ?* Le nombre $N$ est inconnu ; ajouter une source améliore toujours l'ajustement.],
  cle[*Minima locaux.* Le critère n'est pas convexe en les positions.],
)

== Cadre expérimental

#align(center, image("images/fig_s_cadre.png", height: 58%))
#grid(columns: (1fr, 1fr), gutter: 1.5em,
  [
    - *Deux cas* : 2 sources ($N = 1$) et 5 sources ($N = 4$), centrale comprise.
    - Source centrale *100 fois* une source cherchée moyenne.
  ],
  [
    - *100 tirages* : positions et intensités au hasard.
    - Bruit de comptage, environ $4 dot 10^5$ coups par capteur.
    - Deux dispositions : *cercle seul* ou *cercle + grille*.
  ],
)

== Noter une reconstruction a mieux faire 

#align(center, image("images/fig_s_score.png", height: 66%))
#message[*Score de transport* (sans unité) : la quantité de plutonium mal placée, rapportée au total. \ 0 = parfait #h(1em) · #h(1em) 1 = ne rien annoncer #h(1em) · #h(1em) au-dessus de 1 = pire que rien]

= Les méthodes

// Même cas test sur les quatre diapositives : 2 sources (intensités 10 et 90, à 2,7 l'une de l'autre),
// source centrale 100 fois plus forte, bruit de comptage, cercle seul.

== Descente de gradient (méthode de l'industriel)

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #v(0.5em)
    *Idée* : le nombre de sources $N$ est donné ; on part d'un point au hasard et on descend la pente de l'écart aux mesures.
    #cle[$ L(theta) = 1/2 sum_(k=1)^K (Phi_theta (s_k) - y_k)^2 $]
    #v(0.5em)
    #plus[+] simple, converge vers un minimum local.

    #moins[−] $N$ doit être connu ; une source faible rend la pente très plate : convergence lente.
    #v(1em)
    #petit[Cas test ($N = 2$ sources cherchées, d'intensités 10 et 90 unités de plutonium, à 2,7 m) : la forte est coupée en deux, la faible perdue. Score 1,99.]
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
    #plus[+] exacte sans bruit, instantanée, donne $N$.

    #moins[−] capteurs sur un cercle seulement ; une source faible passe sous le seuil du bruit.
    #v(1em)
    #petit[Cas test : la 2#super[e] valeur singulière passe sous le seuil, 1 source annoncée. Score 1,14.]
  ],
  align(center, image("images/fig_m_prony.png", height: 88%)),
)

== BLASSO (résolu par Frank–Wolfe)

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #set text(size: 18pt)
    *Idée* : chercher une distribution de plutonium $mu$. Le problème devient *convexe*, $N$ en découle.
    #cle[$ min_(mu >= 0) thin 1/2 chi^2 (mu) + lambda sum_i I_i $]
    *Où ajouter une source ?* Là où elle ressemble le plus au résidu :
    // Dans le code, le signal d'une source est en plus normalisé (rapport, section BLASSO).
    #cle[$ eta(z) = 1/lambda sum_(k=1)^K r_k / sigma_k 1 / norm(s_k - z)^2 , quad r_k = (y_k - Phi_mu (s_k)) / sigma_k $]
    Une petite source $I$ en $z$ change le critère de #box[$lambda (1 - eta(z)) thin I$] : *on ajoute si $eta > 1$, on s'arrête si $eta <= 1$ partout*.

    #plus[+] $eta <= 1$ partout garantit le minimum global.

    #moins[−] dépend du réglage de $lambda$ ; intensités biaisées.
  ],
  [
    #image("images/fig_m_blasso.png", width: 100%)
    #petit[Cas test : une seule source suffit à ramener $eta <= 1$, la faible est absorbée. Score 1,14.]
  ],
)

== ML + BIC

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #v(0.5em)
    *Idée* : séparer *où* (à $N$ fixé, $hat(theta)_N$ minimise $chi^2$) et *combien* (on choisit le $N$ qui minimise $C$).
    #cle[$ hat(N) = op("arg min", limits: #true)_N thin C(N) \ C(N) = underbrace(chi^2 (hat(theta)_N), "ajustement") + underbrace(3 N log K, "pénalité") $]
    Trop peu de sources : $chi^2$ est grand. Trop de sources : la pénalité l'emporte.

    #plus[+] proche de la meilleure précision possible quand le bruit est faible.

    #moins[−] non convexe, la plus lente.

    #petit[Cas test : les deux sources sont trouvées, $C(N)$ minimal en $N = 2$. Score 0,24.]
  ],
  align(center, image("images/fig_m_mlbic.png", height: 88%)),
)

= Résultats

== Sans bruit : ce que chaque méthode sait faire

#align(center, image("images/fig_s_sans_bruit.png", height: 70%))
#message[*ML + BIC et Prony sont exacts.* Avec la grille, les méthodes parties au hasard échouent.]

== Dans le cadre du projet

#align(center, image("images/fig_s_cadre_res.png", height: 70%))
#message[2 sources : le cercle suffit. #h(0.6em) 5 sources : *il faut la grille*, et ML + BIC devient quasi parfait.]

== Un exemple à 5 sources

#align(center, image("images/fig_s_exemple5.png", height: 72%))
#message[Sur le cercle, les sources proches se confondent. Avec la grille, les 4 sont retrouvées.]

== Synthèse

// Tableau en pleine largeur, avec le temps de calcul (rapport, tableau 1) ; message dessous.
#align(center, block(width: 92%, {
  set text(size: 20pt)
  table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr, auto),
    align: (left, center, center, center, center, center),
    stroke: none, inset: 6pt,
    table.hline(),
    [], table.cell(colspan: 2)[*2 sources*], table.cell(colspan: 2)[*5 sources*], [],
    [], [Cercle], [\+ grille], [Cercle], [\+ grille], [*Temps*],
    table.hline(stroke: 0.5pt),
    [Descente], [0,19], [1,00], [1,18], [1,08], [3 à 14 s],
    [Gauss–Newton], [*0,13*], [1,03], [0,89], [1,12], [0,1 s],
    [*ML + BIC*], [0,14], [*0,001*], [*0,87*], [*0,001*], [1,5 s],
    [BLASSO], [*0,13*], [*0,001*], [1,26], [0,007], [0,9 s],
    [Prony], [0,14], [--], [1,16], [--], [0,02 s],
    table.hline(),
  )
}))
#align(center, petit[Score de transport moyen, cadre du projet, 100 tirages par case ; temps médian d'une reconstruction à 5 sources. Prony n'utilise que le cercle.])
#grid(columns: (1.5fr, 1fr), gutter: 1.2em, align: horizon,
  [
    #set text(size: 18pt)
    - *2 sources* : sur le cercle, toutes les méthodes se valent, sauf la descente.
    - *5 sources* : avec la grille, *ML + BIC est quasi parfait*.
    - Partis au hasard, descente et Gauss–Newton se bloquent dans des minima locaux avec la grille.
  ],
  cle[Le facteur limitant est la *disposition des capteurs*, pas la méthode.],
)

  = conclusion

// ---- Diapositives de secours, après la conclusion ----
#show: appendix

= Annexes

== Garanties du BLASSO (Frank–Wolfe)

// Garantie 2 : reprise de main_ouverture_courte.typ (Duval et Peyré 2015).
// Pourcentages : python verif_garantie_blasso.py.
#set text(size: 18pt)
*1. L'algorithme trouve le minimum global.* Le critère est convexe : si $eta(z) <= 1$ partout, aucun ajout ne peut le faire baisser.

*2. Ce minimum redonne les vraies sources* (Duval et Peyré, 2015), si le bruit et $lambda$ sont assez petits et si :
#cle[
  - *les capteurs voient tout* : les signaux $phi(z_i)$ des sources et leurs dérivées $partial_x phi(z_i), partial_y phi(z_i)$ sont $3N$ vecteurs indépendants (il faut #box[$K >= 3N$]) ;
  - *aucune fausse source n'est tentante* : $eta_V (z) < 1$ hors des sources. $eta_V$ est la limite idéale de $eta$, sans bruit et avec $lambda -> 0$ : elle vaut 1 en chaque source, avec un gradient nul.
]
Alors $hat(N) = N$, et l'erreur sur les positions et les intensités est de l'ordre du bruit.

#grid(columns: (1fr, 1.1fr), gutter: 1.5em, align: horizon,
  align(center, table(
    columns: 3, align: (left, center, center), stroke: none, inset: 6pt,
    table.hline(),
    [*$eta_V < 1$ vérifiée*], [Cercle], [\+ grille],
    table.hline(stroke: 0.5pt),
    [2 sources ($N = 1$)], [100 %], [100 %],
    [5 sources ($N = 4$)], [*6 %*], [*72 %*],
    table.hline(),
  )),
  [À 5 sources, la garantie tombe presque toujours sur le cercle : le BLASSO y échoue (score 1,26), et réussit avec la grille (0,007).],
)

== D'où vient le $log K$ de ML + BIC ?

#set text(size: 18pt)
*Choisir $N$* : prendre le $N$ qui rend les mesures les plus probables, toutes configurations confondues.
#cle[$ p(y | N) = integral p(y | theta) thin pi(theta) thin dif theta , quad quad p(y | theta) prop e^(-chi^2 (theta) \/ 2) $]
*Laplace* : près du minimum $hat(theta)_N$, $chi^2$ est une parabole de courbure $H$ ; l'intégrale est gaussienne.
#cle[$ p(y | N) prop e^(-chi^2 (hat(theta)_N) \/ 2) thin abs(H)^(-1\/2) , quad quad H = sum_(k=1)^K g_k g_k^top , quad g_k = (nabla_theta Phi_theta (s_k)) / sigma_k $]
*Le $K$ apparaît ici* : $H$ a *un terme par capteur*, donc $H approx K thin overline(H)$, de taille $3N times 3N$ : #box[$abs(H) approx K^(3N) abs(overline(H))$].
#cle[$ -2 log p(y | N) approx chi^2 (hat(theta)_N) + 3N log K + "termes indépendants de" K $]
*Lecture* : une source a 3 paramètres $(x, y, I)$, chacun coûte $log K$. Elle n'est gardée que si elle fait baisser $chi^2$ d'au moins $3 log K$ : *12,5* avec le cercle ($K = 64$), *19* avec la grille ($K = 576$).
