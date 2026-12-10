// Diaporama : cadre du problème, descente de gradient, BLASSO, ML + BIC.
// Figures : python figures_diapo.py (images/). Compiler : typst compile diapo.typ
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

#set text(size: 19pt)
#set par(spacing: 0.75em)
#set list(spacing: 0.55em)

// encadré pour les formules clés
#let cle(body) = block(fill: rgb("#eef3f8"), inset: 10pt, radius: 4pt, width: 100%, body)
#let petit(body) = text(size: 14pt, fill: luma(90), body)

#title-slide()

= Le cadre

== Modèle et problème inverse

#grid(columns: (1.15fr, 1fr), gutter: 1.2em,
  [
    - Hangar $D = [0, 10] times [0, 20]$, $N$ sources *inconnues* $(z_i, I_i)$
    - Source centrale *connue* en $c = (5, 10)$, 100 fois plus forte qu'une source cherchée
    - $K = 64$ capteurs $s_k$ sur le cercle passant par les coins (+ grille : 576 capteurs)

    *Signal reçu* (source centrale retirée) :
    #cle[$ Phi_theta (s_k) = sum_(i=1)^N I_i / norm(s_k - z_i)^2 , quad theta = (z_1, I_1, dots, z_N, I_N) $]
  ],
  [
    *Problème inverse* : retrouver $N$ et $theta$ à partir des mesures $y_k$
    #cle[$ hat(theta) = op("arg min")_(z_i in D, thin I_i >= 0) thin sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 $]
    Chaque écart est compté en écarts types $sigma_k$ : un capteur pèse selon sa fiabilité.
  ],
)

== Le bruit : comptage de Poisson

#grid(columns: (1fr, 1.25fr), gutter: 1em,
  [
    Un capteur compte des désintégrations :
    #cle[$ n_k tilde "Poisson"(a thin Phi_k^"tot") , quad y_k^"brut" = n_k / a $
    $ y_k^"brut" approx Phi_k^"tot" + sqrt(Phi_k^"tot" \/ a) thin epsilon_k $]
    - $Phi_k^"tot"$ *inclut la source centrale* : on retire son signal, *pas son bruit*
    - $a$ = exposition (temps de mesure) ; ici $approx 4 dot 10^5$ coups par capteur
    - $sigma_k = sqrt(y_k^"brut" \/ a)$, connu à partir de la mesure
  ],
  [
    #image("images/fig_precision.png", width: 100%)
    #petit[Précision atteignable sur la position d'une source (borne de Cramér–Rao), $I_c = 50 S$, $I = 25$ : aucune méthode n'intervient.]
  ],
)

== Pourquoi c'est difficile

#grid(columns: (1fr, 1fr), gutter: 1.5em,
  [
    *Problème non convexe* : $Phi_theta$ est non linéaire en les positions $arrow.r$ minima locaux.

    *Mal posé au sens d'Hadamard* : une source faible change très peu les mesures $arrow.r$ pas de stabilité, et une mesure bruitée n'a pas de solution exacte.

    *Bien posé au sens de Tikhonov* : en *restreignant* les solutions ($N$ borné, sources séparées, $I_i >= I_min$, loin des capteurs), on retrouve la stabilité.
  ],
  [
    *$N$ inconnu* : le critère baisse toujours quand on ajoute une source $arrow.r$ il faut un critère pour choisir $N$.

    *$1 \/ r^2$ varie lentement vu du cercle* : deux sources proches donnent presque les mêmes mesures, noyées dans le bruit de la source centrale.
  ],
)

== Un problème dur : 8 sources, source centrale $100 S$

#align(center, image("images/fig_dur.png", height: 74%))
#petit[8 sources de somme $S$, $I_c = 100 S$, bruit de comptage $sigma = 1","6 dot 10^(-3)$, cercle seul. Score de transport : 0 = parfait, 1 = rien annoncé.]

= Les méthodes

== Descente de gradient (méthode d'Orano)

#grid(columns: (1.35fr, 1fr), gutter: 1em,
  [
    *Idée* : partir d'un point au hasard et descendre la pente de l'écart aux mesures ($N$ donné).
    #cle[$ L(theta) = 1/2 sum_k (Phi_theta (s_k) - y_k)^2 $
    $ theta_(n+1) = P_C (theta_n - eta_n nabla L(theta_n)) $]
    #petit[$P_C$ : projection sur $D$ et $I >= 0$ ; pas $eta_n$ par la règle d'Armijo.]

    *Garantie* : converge vers un minimum *local*.

    *Limitations*
    - $N$ doit être connu, résultat dépendant du départ
    - *Conditionnement* $kappa = lambda_max \/ lambda_min (J^top J)$ : zigzag, $tilde kappa$ itérations ($kappa approx 70$ pour 1 source, $8 dot 10^6$ pour 4)
  ],
  [
    #image("images/fig_descente.png", height: 80%)
    #petit[1 source cherchée ($I = S$), $I_c = 100 S$, $sigma = 1","6 dot 10^(-3)$, cercle.]
  ],
)

== BLASSO (Frank–Wolfe glissant)

#grid(columns: (1.35fr, 1fr), gutter: 1em,
  [
    *Idée* : chercher une *mesure* $mu = sum_i I_i delta_(z_i)$ ; le problème devient *convexe* et $N$ en découle.
    #cle[$ min_(mu >= 0) thin 1/2 sum_k ((y_k - integral phi(s_k, z) dif mu(z)) / sigma_k)^2 + lambda thin mu(D) $
    $ eta(z) = 1/lambda sum_k (phi(s_k, z) thin r_k) / sigma_k^2 , quad r = y - Phi_mu $]
    *Ajout d'une source* : ajouter $epsilon$ en $z$ change le critère de $epsilon lambda (1 - eta(z))$.
    On ajoute en $op("arg max") eta$ tant que $max eta > 1$, puis on fait glisser positions et intensités.

    *Garantie* : $max eta <= 1$ certifie le minimum global ; reconstruction exacte sous conditions (Duval–Peyré).
    *Limitations* : dépend de $lambda$ (parasites ou sources perdues), intensités biaisées.
  ],
  [
    #image("images/fig_blasso.png", height: 72%)
    #petit[Fond : $eta(z)$ à la 1#super[re] itération (aucune source placée). Même situation.]
  ],
)

== ML + BIC

#grid(columns: (1.35fr, 1fr), gutter: 1em,
  [
    *Idée* : séparer *où* (maximum de vraisemblance) et *combien* (critère BIC).
    #cle[$ y_k tilde cal(N)(Phi_theta (s_k), sigma_k^2) quad ==> quad hat(theta)_N = op("arg min")_theta chi^2 (theta) $
    $ chi^2 (theta) = sum_k ((y_k - Phi_theta (s_k)) / sigma_k)^2 $
    $ C(N) = chi^2 (hat(theta)_N) + 3 N log K $]
    *Algorithme glouton* : ajouter une source là où le résidu ressemble le plus à $phi$, réajuster tout $theta$, s'arrêter quand $C(N)$ remonte.

    *Garanties* : le maximum de vraisemblance atteint la borne de Cramér–Rao ; une source n'est gardée que si elle baisse $chi^2$ de $3 log K approx 12","5$.
    *Limitations* : non convexe (initialisation), $sigma_k$ supposés connus, le plus lent.
  ],
  [
    #image("images/fig_mlbic.png", height: 80%)
    #petit[Même situation. En bas : critère $C(N)$, minimum en $N = 1$.]
  ],
)
