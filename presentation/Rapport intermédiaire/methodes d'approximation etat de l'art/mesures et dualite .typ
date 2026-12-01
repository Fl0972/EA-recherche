// Résumé : localisation de sources bruitée, approche par optimisation
#set document(title: "Localisation de sources bruitée — résumé")
#set page(paper: "a4", margin: (x: 2.2cm, y: 2.2cm), numbering: "1")
#set text(lang: "fr", size: 10.5pt)
#set par(justify: true)
#set heading(numbering: "1.1")
#let dd = math.upright("d")
#show heading.where(level: 1): set block(above: 1.4em, below: 0.8em)

// Boîtes
#let surligne(body) = block(
  fill: rgb("#fff3b0"), inset: 10pt, radius: 4pt, width: 100%, body,
)
#let thm(titre, body) = block(
  fill: rgb("#eef3fb"), stroke: (left: 3pt + rgb("#2b5fad")),
  inset: 10pt, width: 100%,
)[*Théorème (#titre).* #body]
#let defi(titre, body) = block(
  fill: rgb("#f2f2f2"), stroke: (left: 3pt + rgb("#777777")),
  inset: 10pt, width: 100%,
)[*Définition (#titre).* #body]
#let idee(body) = block(
  fill: rgb("#eaf6ee"), stroke: (left: 3pt + rgb("#2e8b57")),
  inset: 10pt, width: 100%,
)[*Intuition.* #body]

#align(center)[
  #text(size: 17pt, weight: "bold")[Localisation de sources bruitée]\
  #text(size: 12pt)[Résumé de l'approche par optimisation — focus sur les mesures et le BLASSO]\
  #v(0.3em)
  #text(size: 9.5pt, fill: luma(90))[22 octobre 2026]
]

#v(0.5em)

*En une phrase.* La résolution directe échoue avec du bruit car elle interpole le bruit ; le problème en $(z, I)$ n'est pas convexe ; en représentant les sources par une mesure positive, on obtient un problème convexe (le BLASSO) dont la solution est faite de Dirac et qui est stable au bruit sous une condition vérifiable (Duval–Peyré).

= Cadre et notations

On travaille dans $D subset RR^2$ (cas 2D). Une configuration de $K <= N$ sources est $s = (z_k, I_k)_(k = 1, ..., K)$ avec $z_k in D$ et $I_k >= 0$ ($I_k = 0$ : source absente). Le champ reçu est linéaire en les intensités, avec un noyau connu $G$ :
$ phi_s (x) = sum_(k=1)^K I_k G(x, z_k). $
On dispose de $M$ capteurs en $x_1, ..., x_M$ et de mesures $m_i = phi_"vraie" (x_i) + epsilon_i$. On note $A(s) = (phi_s (x_1), ..., phi_s (x_M)) in RR^M$.

*Fonctionnelle.* La version $abs(sum_i (m_i - phi_s (x_i)))$ laisse les erreurs se compenser et ne localise rien. On utilise les moindres carrés (maximum de vraisemblance pour un bruit gaussien) :
$ J(s) = 1/2 sum_(i=1)^M (m_i - phi_s (x_i))^2 = 1/2 norm(m - A(s))_2^2. $

= Convexité (rapide)

- *En $I$ à $z$ fixé :* convexe (moindres carrés positifs).
- *En $z$ :* non convexe (symétrie par permutation des sources, plateaux quand une source s'éloigne, noyau en forme de bosse). Il existe seulement un bassin de convexité locale autour de la solution si la jacobienne $D A(s^*)$ est de rang plein.

#surligne[
  *Le domaine.* $S$ est convexe seulement si $D$ l'est. Si $K$ varie, $S$ est une union d'espaces de dimensions différentes, donc non convexe par nature.

  *La reformulation convexe.* On représente les sources par une mesure positive sur $D$ :
  $ mu = sum_k I_k delta_(z_k), quad quad phi_mu (x_i) = integral_D G(x_i, z) dd mu(z). $
  L'opérateur $mu |-> (phi_mu (x_i))_i$ est linéaire, donc $J(mu) = 1/2 norm(m - Phi mu)^2$ est convexe sur le cône des mesures positives. On ajoute la masse totale $norm(mu) = sum_k I_k$ comme pénalité, qui favorise les solutions parcimonieuses (peu de Dirac) :
  $ min_(mu >= 0) 1/2 norm(m - Phi mu)_2^2 + lambda norm(mu)_"TV". $
  C'est le BLASSO (Beurling-LASSO). Le prix à payer : on travaille en dimension infinie, et la parcimonie de la solution n'est garantie que sous des conditions (sources assez séparées, noyau assez régulier). Littérature clé : de Castro et Gamboa, Candès et Fernandez-Granda, Duval et Peyré, Denoyelle et al.
]

La section suivante explique ces objets en détail.

= La piste des mesures : le BLASSO expliqué (marche bien pour les particules en 2D et capteurs en 3D ! )

marche mieux que recontrcut si on peut positionner les capteurs en l'aire en dehors du plan 

== Les objets de base

#defi("mesure positive")[
  Une mesure positive $mu$ sur $D$ attribue une « masse » $mu(B) >= 0$ à chaque région $B subset D$. Elle agit sur une fonction continue $f$ par l'intégrale $integral_D f dd mu$. On note $cal(M)(D)$ l'espace des mesures (signées) sur $D$ et $cal(M)^(+)(D)$ le cône des mesures positives.
]

#defi("Dirac")[
  $delta_z$ est la masse 1 concentrée au point $z$ : $delta_z (B) = 1$ si $z in B$, $0$ sinon, et
  $ integral_D f dd delta_z = f(z). $
  Une configuration de sources est donc la mesure $mu = sum_k I_k delta_(z_k)$ : une masse $I_k$ posée en chaque position $z_k$. Une densité $rho(z) dd z$ est aussi une mesure (une source « étalée »). L'espace des mesures contient donc les deux, et c'est la pénalité qui choisira les Dirac.
]

#defi("l'opérateur Φ")[
  $Phi$ est le modèle direct écrit pour une mesure. Il renvoie les $M$ valeurs lues aux capteurs :
  $ Phi : cal(M)(D) -> RR^M, quad quad Phi mu = ( integral_D G(x_1, z) dd mu(z), ..., integral_D G(x_M, z) dd mu(z) ). $
  Pour $mu = sum_k I_k delta_(z_k)$, on retrouve exactement l'ancien modèle : $Phi mu = A(s)$. Rien n'a changé dans la physique, seulement la manière de coder les sources.
]

*Pourquoi c'est linéaire.* $Phi(mu + nu) = Phi mu + Phi nu$ et $Phi(a mu) = a Phi mu$. Déplacer une source revient à retirer un Dirac et à en ajouter un autre : une opération linéaire sur $mu$. La non-linéarité en $z$ n'a pas disparu, elle est absorbée dans le choix de l'espace : la position n'est plus une variable, c'est « l'endroit où se trouve la masse ».

#defi("adjoint Φ*")[
  $Phi^*$ va dans l'autre sens : il transforme un vecteur $p in RR^M$ (un poids par capteur) en une fonction sur $D$ :
  $ (Phi^* p)(z) = sum_(i=1)^M p_i G(x_i, z). $
  C'est la réponse combinée des capteurs, pondérés par $p$, à une source placée en $z$. On a $⟨Phi mu, p⟩ = integral_D Phi^* p dd mu$.
]

#defi("norme TV")[
  $ norm(mu)_"TV" = sup { integral_D f dd mu : f "continue", norm(f)_infinity <= 1 }. $
  Pour $mu = sum_k a_k delta_(z_k)$ : $norm(mu)_"TV" = sum_k abs(a_k)$. Pour une mesure positive : $norm(mu)_"TV" = mu(D)$, la masse totale, soit $sum_k I_k$. C'est la généralisation continue de la norme $ell^1$.
]

*La bonne topologie : convergence faible-étoile.* $mu_n -> mu$ si $integral f dd mu_n -> integral f dd mu$ pour toute $f$ continue. Elle apporte deux choses :
- déplacer une source est continu : si $z_n -> z$, alors $delta_(z_n) -> delta_z$ (en norme TV, deux Dirac distincts sont toujours à distance 2) ;
- les boules de $cal(M)(D)$ sont compactes (Banach–Alaoglu, $D$ compact), et $Phi$ est continu si $G(x_i, dot)$ est continue.

== Le lien avec le LASSO sur grille

#idee[
  Si l'on fixe une grille $y_1, ..., y_P$ dans $D$ et qu'on n'autorise des masses $c_j >= 0$ qu'en ces points, alors $mu = sum_j c_j delta_(y_j)$, $Phi mu = bold(G) c$ avec $bold(G)_(i j) = G(x_i, y_j)$, et $norm(mu)_"TV" = norm(c)_1$. Le BLASSO restreint à la grille est exactement le LASSO positif :
  $ min_(c >= 0) 1/2 norm(m - bold(G) c)^2 + lambda norm(c)_1. $
  Le BLASSO est la limite d'une grille infiniment fine : les sources peuvent être n'importe où, sans artefact de grille (sur grille fine, une source entre deux nœuds devient souvent une paire de pics voisins).
]

== Le prob  lème et ses propriétés

$ (cal(P)_lambda) quad quad min_(mu in cal(M)^(+)(D)) 1/2 norm(m - Phi mu)_2^2 + lambda norm(mu)_"TV". $

- *Convexité :* fonction convexe composée avec $Phi$ linéaire, plus une norme, sur un cône convexe.
- *Existence :* la fonctionnelle est coercive (grâce à $lambda norm(mu)$) et semi-continue inférieurement pour la topologie faible-étoile ; la compacité donne un minimiseur.
- *Unicité :* pas automatique, mais le vecteur $Phi mu$ optimal est unique.

#thm("de représentation, Fisher–Jerome ; Boyer et al. 2019")[
  Comme il n'y a que $M$ mesures, il existe toujours une solution de $(cal(P)_lambda)$ qui est une somme d'au plus $M$ Dirac.
]

On n'a donc rien à imposer pour obtenir des Dirac : les points extrêmes de la boule TV sont les Dirac, et l'optimum est atteint sur une combinaison d'au plus $M$ d'entre eux (même mécanisme que la parcimonie du LASSO). À comparer : une pénalité $L^2$ sur une densité donnerait une tache floue.

== Le certificat dual : où sont les sources

À l'optimum $mu_lambda$, on définit le résidu normalisé et la fonction $eta_lambda$ sur $D$ :
$ p_lambda = (m - Phi mu_lambda) / lambda, quad quad eta_lambda (z) = (Phi^* p_lambda)(z) = sum_(i=1)^M p_(lambda, i) G(x_i, z). $

#thm("conditions d'optimalité, cas positif")[
  $mu_lambda >= 0$ est solution de $(cal(P)_lambda)$ si et seulement si
  $ eta_lambda (z) <= 1 quad forall z in D, quad quad eta_lambda (z) = 1 "sur le support de" mu_lambda. $
]

#idee[
  $eta_lambda (z)$ mesure la corrélation entre ce qui reste à expliquer (le résidu) et la signature d'une source placée en $z$. On ne place une source que là où cette corrélation atteint le seuil maximal 1. En 2D, $eta_lambda$ est une surface au-dessus de $D$ qui touche le plafond 1 exactement aux sources. C'est la version continue de la condition $abs(bold(G)^T r) <= lambda$ du LASSO.
]

== Dualité forte

#thm("Fenchel–Rockafellar pour le BLASSO")[
  Le problème dual est en dimension finie :
  $ max_(p in RR^M) ⟨m, p⟩ - lambda/2 norm(p)^2 quad "s.c." quad (Phi^* p)(z) <= 1 quad forall z in D. $
  Il n'y a pas de saut de dualité, la solution duale est unique (fonction strictement concave) et vaut $p_lambda$ ci-dessus.
]

Le primal est en dimension infinie, mais le dual n'a que $M$ inconnues (une infinité de contraintes, une par point de $D$). Le certificat $eta_lambda = Phi^* p_lambda$ fait le lien entre les deux.

== Sans bruit : reconstruction exacte

Quand $lambda -> 0$ (données exactes $m_0 = Phi mu_0$), le BLASSO tend vers
$ min norm(mu)_"TV" quad "s.c." quad Phi mu = m_0, quad mu >= 0. $

#thm("certificat de reconstruction exacte")[
  $mu_0 = sum_k I_k delta_(z_k)$ est l'unique solution s'il existe $p in RR^M$ tel que $eta = Phi^* p$ vérifie $eta(z_k) = 1$ pour tout $k$ et $eta(z) < 1$ ailleurs dans $D$.
]

Existence de tels certificats : Candès et Fernandez-Granda (mesures de Fourier, séparation minimale entre sources) ; de Castro et Gamboa (mesures positives) ; Schiebinger, Robeva et Recht (pour certains noyaux, la positivité seule suffit, sans séparation).

*Attention :* ton unicité sans bruit compare des configurations d'au plus $N$ Dirac. Le BLASSO compare $mu_0$ à toutes les mesures positives. Le certificat est donc une condition plus forte que ton identifiabilité. Si l'on montre qu'aucune mesure positive autre que $mu_0$ ne reproduit $m_0$, la positivité suffit.

== Avec bruit : le théorème de Duval–Peyré en 2D (2021)

On regroupe les capteurs en une fonction vectorielle $phi(z) = (G(x_1, z), ..., G(x_M, z)) in RR^M$. En 2D, chaque source a 3 inconnues (2 coordonnées, 1 intensité).

*Étape 1 : la matrice Γ.* On empile la colonne de chaque source et ses deux dérivées partielles :
$ Gamma = [ phi(z_1), ..., phi(z_K), partial_1 phi(z_1), ..., partial_1 phi(z_K), partial_2 phi(z_1), ..., partial_2 phi(z_K) ] in RR^(M times 3K). $

*Étape 2 : le pré-certificat $eta_V$.* On cherche le $p$ de norme minimale qui fait valoir 1 au certificat en chaque source, avec un gradient nul :
$ p_V = op("arg min", limits: #true)_p norm(p) quad "s.c." quad eta_p (z_k) = 1, quad partial_1 eta_p (z_k) = 0, quad partial_2 eta_p (z_k) = 0, $
avec $eta_p = Phi^* p$. Ce sont $3K$ équations linéaires en $p$ : $Gamma^T p = (1, ..., 1, 0, ..., 0)$, résolues par pseudo-inverse. On pose $eta_V = Phi^* p_V$.

#thm("Duval–Peyré 2015 ; extension en dimension d : Poon, Keriven, Peyré 2021 ; cas positif : Denoyelle, Duval, Peyré")[
  Supposons $G$ de classe $C^2$ (voire $C^3$) sur $D$, les sources à l'intérieur de $D$, et la *condition de source non dégénérée* :
  + *(H1)* $Gamma$ est injective (de rang plein $3K$) ;
  + *(H2)* $eta_V (z) < 1$ pour tout $z in D$ hors des sources ;
  + *(H3)* la hessienne $2 times 2$ de $eta_V$ est définie négative en chaque $z_k$ (trace $< 0$ et déterminant $> 0$).
  Alors il existe $alpha > 0$ et $lambda_0 > 0$ tels que, si $lambda <= lambda_0$ et $norm(epsilon) <= alpha lambda$ :
  - le BLASSO a une solution unique ;
  - elle comporte *exactement $K$ Dirac* (aucune source fantôme) ;
  - $abs(hat(z)_k - z_k) + abs(hat(I)_k - I_k) = O(lambda + norm(epsilon))$, et l'estimation dépend de façon lisse de $(lambda, epsilon)$.
]

*Lecture des hypothèses.*
- *(H1)* est l'identifiabilité locale de ton modèle en $(z, I)$ : $Gamma$ est la jacobienne $D A(s^*)$ à un facteur $I_k$ près sur les colonnes de dérivées. Il faut $M >= 3K$ capteurs en position générale (par exemple au moins 6 capteurs pour 2 sources).
- *(H2)* est la condition globale, la plus difficile : aucun point de $D$ ne « ressemble » autant aux vraies sources. Elle casse typiquement si deux sources sont trop proches, ou s'il existe un point fantôme.
- *(H3)* demande des maxima stricts : la position est bien déterminée au second ordre.
- *Le régime de bruit* $norm(epsilon) <= alpha lambda$, $lambda <= lambda_0$ est un régime de petit bruit ; $alpha$ et $lambda_0$ ne sont pas explicites et se dégradent quand $Gamma$ est mal conditionnée.

*Applicabilité à ton problème.*
#table(
  columns: (auto, auto, 1fr),
  inset: 6pt,
  stroke: 0.5pt + luma(180),
  [*Point*], [*Statut*], [*Commentaire*],
  [$M$ fini], [oui], [Le cadre admet $RR^M$],
  [Intensités positives], [oui], [$eta_V$ vaut 1 aux sources, ce sont des maxima],
  [Régularité de $G$], [sous condition], [$C^2$ sur $D$ si $D$ reste à distance des capteurs],
  [Dimension 2], [oui], [Extension de Poon, Keriven et Peyré],
  [Sources intérieures à $D$], [à vérifier], [Une source au bord casse $nabla eta_V = 0$],
  [(H1)], [à vérifier], [$M >= 3K$ capteurs bien placés],
  [(H2) et (H3)], [à vérifier], [Dépend de $G$ et des configurations],
)

*Limite pratique :* avec un noyau décroissant ($1 / abs(x - z)^alpha$), une source profonde a une colonne $phi(z)$ petite et presque parallèle à celles de ses voisines ; $Gamma$ devient mal conditionnée et le bruit toléré devient très faible.

*Vérification sans implémenter l'algorithme.* Pour une configuration test : former $Gamma$ (rang, conditionnement), calculer $p_V$ par pseudo-inverse, tracer la surface $eta_V$ sur $D$, lire la marge $1 - max eta_V$ hors des sources et le signe des hessiennes. En faisant varier séparation, profondeur et nombre de capteurs, on obtient une carte des configurations reconstructibles de façon stable.

== Ce que tout cela donne pour le bruit

#table(
  columns: (auto, 1fr),
  inset: 6pt,
  stroke: 0.5pt + luma(180),
  [*Constat*], [*Conséquence*],
  [Résolution directe], [Interpole le bruit : sources fantômes, positions instables],
  [Moindres carrés en $(z, I)$], [Maximum de vraisemblance, mais non convexe : minima locaux, initialisation critique],
  [BLASSO], [Convexe, existence garantie, solution en au plus $M$ Dirac, pas de minimum local],
  [Duval–Peyré], [Sous (H1)–(H3) et bruit faible : exactement $K$ sources, erreur linéaire $O(lambda + norm(epsilon))$],
  [Choix de $lambda$], [Proportionnel au niveau de bruit (principe de Morozov)],
  [Biais], [La pénalité sous-estime les $I_k$ : réajuster les intensités sans pénalité une fois les positions trouvées],
)

*Comment on le résout (principe seulement).* Frank–Wolfe glissant (Denoyelle, Duval, Peyré, Soubies 2019) : ajouter un Dirac là où $eta$ est maximal, réajuster intensités et positions, recommencer. Une étape convexe pour trouver $K$ et une bonne initialisation, puis un raffinement local en $(z, I)$.

*Remarque.* Relaxer les Dirac en gaussiennes de petite variance revient à lisser le noyau ($G_sigma$) ; cela ne rend pas le problème convexe, mais peut servir de continuation (grand $sigma$ puis on diminue) ou régulariser un noyau singulier.

= Optimisation sous contraintes et dualité

- *Contraintes :* $S$ est défini par des inégalités ($I_k >= 0$, $z_k in D$). On peut introduire des égalités via des variables auxiliaires $u_i = phi_s (x_i)$ et minimiser $1/2 norm(m - u)^2$ sous $u = A(s)$.
- *Dualité faible :* toujours vraie ; la fonction duale est concave et minore $J^*$, ce qui donne un certificat de quasi-optimalité.
- *Dualité forte en $(z, I)$ :* non garantie (contraintes non linéaires en $z$, pas de Slater) ; les conditions KKT sont nécessaires mais pas suffisantes.
- *Dualité forte pour les mesures :* vraie (Fenchel–Rockafellar, section 3.5), avec un dual en dimension $M$.
- *Existence :* l'unicité sans bruit (identifiabilité) n'est pas l'existence d'un minimiseur bruité ; celle-ci vient de Weierstrass ($D$ compact, $I >= 0$, $G$ borné sur $D$). L'unicité du minimiseur bruité n'est pas garantie en $(z, I)$.
- *Familles de méthodes :* Gauss–Newton / Levenberg–Marquardt, projection de variables (éliminer $I$), points intérieurs, Lagrangien augmenté, LASSO sur grille, Frank–Wolfe glissant, recherche globale par multi-départs.

= Chercher un zéro de J : inutile

Avec du bruit, chercher $J = 0$ n'a pas de sens :
- si $M > 3K$, le système $m = A(s)$ est surdéterminé et n'a génériquement aucune solution : $J$ ne s'annule pas, le minimum attendu est $J(hat(s)) approx 1/2 (M - 3K) sigma^2$ ;
- si $M <= 3K$, les zéros existent mais ajustent le bruit (sources fantômes).

Ce n'est pas une piste plus difficile que l'optimisation, c'est une piste qui vise la mauvaise cible. Ce qui reste utile est déjà inclus dans l'optimisation : le zéro du gradient ou du système KKT (ce que font les méthodes de type Newton), et le niveau de bruit comme *critère* (Morozov) pour choisir $lambda$ ou $K$. Les méthodes algébriques (Prony, homotopie) ne servent au mieux qu'à initialiser quand le bruit est faible.

= Régularisation

Utile dès que $K$ est inconnu ou que le problème est mal conditionné (sources proches, sources profondes) ; inutile, voire source de biais, si $K$ est connu, petit, et les sources bien séparées et bien vues par les capteurs.

#table(
  columns: (auto, 1fr, 1fr),
  inset: 6pt,
  stroke: 0.5pt + luma(180),
  [*Pénalité ajoutée à J*], [*Effet*], [*Utile quand*],
  [$lambda sum_k I_k$ (masse totale, norme TV)], [Parcimonie : peu de sources], [$K$ inconnu $<= N$ : la plus importante],
  [$lambda sum_k I_k^2$ (Tikhonov sur $I$)], [Stabilise les intensités], [Sources proches, intensités qui explosent],
  [$lambda sum_k norm(z_k - z_k^0)^2$], [Ancre les positions sur un a priori], [Information préalable sur la zone],
  [Pénalité de séparation], [Empêche deux sources de fusionner], [$K$ connu, sources supposées distinctes],
)

Choix de $lambda$ : principe de Morozov, courbe en L, validation croisée généralisée. La pénalité de masse est exactement celle du BLASSO vue en mesures.

= Suite du travail théorique

+ Fixer la forme exacte de $G$ et vérifier sa régularité sur $D$.
+ Étudier (H1)–(H3) pour une source, puis deux sources séparées ; quantifier la limite de résolution.
+ Relier ton résultat d'unicité à l'existence d'un certificat (cas positif).
+ Préciser le choix de $lambda$ en fonction de $sigma$ et l'étape de débiaisage.
