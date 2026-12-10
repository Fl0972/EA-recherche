// Diaporama v2 : cadre du problème, descente de gradient, BLASSO, ML + BIC.
// Figures : python figures_diapo.py (fig_precision, fig_dur) et python figures_methodes.py
// (fig_m_*, cas à deux sources). Compiler : typst compile diapo_v2.typ
#import "@preview/touying:0.6.1": *
#import themes.university: *

#set text(lang: "fr")

#show: university-theme.with(
  aspect-ratio: "16-9",
  config-info(
    title: [Localiser des sources faibles près d'une source forte],
    subtitle: [Cadre du problème et méthodes],
    author: [Cyril, Florian, Solal],
    institution: [École polytechnique — projet Orano],
    date: datetime.today().display("[day]/[month]/[year]"),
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
    #petit[Précision atteignable sur la position d'une source (Cramér–Rao) : la source centrale (étoile) noie le centre du hangar vu du cercle.]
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

== Descente de gradient (méthode d'Orano)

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
    #petit[20 000 itérations : la source faible n'est jamais trouvée.]
  ],
)

== BLASSO (Frank–Wolfe glissant)

#grid(columns: (1.35fr, 1fr), gutter: 1em,
  [
    *Idée* : chercher une *mesure* $mu = sum_i I_i delta_(z_i)$ : le problème devient *convexe* et $N$ en découle.
    #cle[
      $ min_(mu >= 0) thin 1/2 sum_k ((y_k - integral phi(s_k, z) dif mu(z)) / sigma_k)^2 + lambda thin mu(D) $
      $ eta(z) = 1/lambda sum_k (phi(s_k, z) thin r_k) / sigma_k^2 , quad r = y - Phi_mu $
    ]
    *Ajouter une source* : mettre $epsilon$ en $z$ change le critère de $epsilon lambda (1 - eta(z))$. On ajoute en $op("arg max") eta$ tant que $max eta > 1$, puis on fait glisser positions et intensités.

    #plus[*Garantie*] : $max eta <= 1$ certifie le minimum global ; reconstruction exacte sous conditions (Duval–Peyré).

    #moins[*Limitations*] : dépend de $lambda$ (sources parasites ou perdues), intensités biaisées.
  ],
  [
    #image("images/fig_m_blasso.png", height: 76%)
    #petit[Fond : $eta(z)$ sans aucune source. La source faible ne paie pas son prix $lambda$ : 1 source annoncée.]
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

    #plus[*Garanties*] : atteint la borne de Cramér–Rao ; une source n'est gardée que si elle baisse $chi^2$ d'au moins $3 log K approx 12","5$.

    #moins[*Limitations*] : non convexe (initialisation), $sigma_k$ supposés connus, la plus lente.
  ],
  [
    #image("images/fig_m_mlbic.png", height: 82%)
    #petit[Les deux sources sont trouvées ; minimum de $C(N)$ en $N = 2$.]
  ],
)
