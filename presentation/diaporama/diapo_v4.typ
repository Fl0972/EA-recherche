// Diaporama v4 (soutenance du 15/12/2026, 20 minutes hors questions).
// Déroulé : problème (contexte, état de l'art, modélisation), méthodes, résultats, ouverture (taches).
// Figures : python figures_soutenance.py (fig_s_*), python figures_diapo.py (fig_precision),
// python figures_methodes.py (fig_m_*), python figures_v4.py (fig_v4_* : score, sources surfaciques).
// Compiler : typst compile diapo_v4.typ
#import "@preview/touying:0.6.1": *
#import themes.university: *

#set text(lang: "fr")

#show: university-theme.with(
  aspect-ratio: "16-9",
  config-info(
    title: [Localiser des sources faibles près d'une source forte],
    subtitle: [Un problème inverse de localisation de sources radioactives],
    author: [Cyril Flury-Hérard, Florian Guillaumey, Solal Benhaim],
    institution: [École polytechnique · EA recherche],
    date: [15/12/2026],
  ),
)

#set text(size: 20pt)
#set par(spacing: 0.7em)
#set list(spacing: 0.6em)

// ---- palette et composants ------------------------------------------------------------------
#let bleu = rgb("#04364A")
#let bleu2 = rgb("#176B87")
#let bleu3 = rgb("#448C95")
#let vert = rgb("#1b7a4a")
#let rouge = rgb("#b03a2e")
#let orange = rgb("#c55a11")
#let fond = rgb("#eef3f8")

#let cle(body) = block(fill: fond, inset: 10pt, radius: 4pt, width: 100%, body)
#let petit(body) = text(size: 15pt, fill: luma(80), body)
#let plus(body) = text(fill: vert, weight: "bold", size: 26pt, body)
#let moins(body) = text(fill: rouge, weight: "bold", size: 26pt, body)
#let message(body) = align(center, block(fill: fond, inset: 10pt, radius: 4pt, text(size: 21pt, body)))

// Carte à bandeau coloré : titre en blanc sur la couleur, corps encadré.
#let carte(titre, couleur: bleu2, hauteur: auto, taille: 17pt, body) = block(
  width: 100%, height: hauteur, radius: 6pt, clip: true, stroke: 1pt + couleur, breakable: false,
  {
    block(fill: couleur, width: 100%, inset: (x: 10pt, y: 7pt), below: 0pt,
      text(fill: white, weight: "bold", size: 18pt, titre))
    block(width: 100%, inset: 10pt, above: 0pt, text(size: taille, body))
  },
)
// Grand repère visuel en tête de carte (×100, N ? z ? I ?…).
#let repere(body, couleur: bleu2) = align(center, text(size: 32pt, weight: "bold", fill: couleur, body))
// Encadré de conclusion coloré à filet gauche.
#let verdict(couleur, body) = block(
  width: 100%, inset: (left: 12pt, rest: 9pt), radius: (right: 4pt),
  fill: couleur.lighten(88%), stroke: (left: 4pt + couleur), text(size: 16.5pt, body),
)
// Pastille de couleur (rappel de la légende d'une figure).
#let pastille(c) = box(baseline: 15%, rect(width: 0.8em, height: 0.8em, fill: c, radius: 2pt))

#title-slide()

// ==================================================================================================
== Plan

#let etape(n, titre, detail) = grid(
  columns: (auto, 1fr), gutter: 14pt, align: horizon,
  circle(radius: 20pt, fill: bleu2, stroke: none, align(center + horizon, text(fill: white, weight: "bold", size: 22pt, str(n)))),
  [#text(size: 23pt, weight: "bold", fill: bleu, titre) \ #text(size: 16pt, fill: luma(90), detail)],
)

#v(1fr)
#grid(columns: (1fr, 1fr), column-gutter: 2.5em, row-gutter: 2.5em,
  etape(1, [Le problème], [Contexte, état de l'art, modélisation, difficultés]),
  etape(2, [Les méthodes], [Descente de gradient, Prony, BLASSO, ML + BIC]),
  etape(3, [Résultats], [Cadre expérimental, évaluer une reconstruction, comparaison des méthodes, synthèse]),
  etape(4, [Ouverture], [Pistes pour la suite, sources en forme de taches]),
)
#v(1.4fr)

// ==================================================================================================
= Le problème

== Contexte

// Trois cartes : la demande, la difficulté, ce qu'on cherche. Une idée par carte, peu de texte.
#v(1fr)
#grid(columns: (1fr, 1fr, 1fr), gutter: 1.2em,
  carte([La demande], hauteur: 58%, taille: 20pt)[
    #repere[Pu]
    #v(0.3em)
    Un industriel du nucléaire veut localiser des *sources de plutonium* dans un hangar, avec des *capteurs fixes*.
  ],
  carte([La difficulté], couleur: orange, hauteur: 58%, taille: 20pt)[
    #repere(couleur: orange)[× 100]
    #v(0.3em)
    Une *source centrale* 100 fois plus intense. On retire son signal, *pas son bruit* : il touche *tous* les capteurs.
  ],
  carte([Ce qu'on cherche], couleur: bleu, hauteur: 58%, taille: 20pt)[
    #repere(couleur: bleu)[$N$ ? #h(0.3em) $z$ ? #h(0.3em) $I$ ?]
    #v(0.3em)
    *Combien* de sources, *où*, et avec *quelle intensité*.
  ],
)
#v(1.4fr)

== État de l'art

// Trois exemples concrets, chacun avec ce qui diffère de notre cas ; puis ce qui manque, et l'astronomie.
#let exemple(titre, ref, img, ici) = carte(titre, hauteur: 58%, taille: 17pt)[
  #align(center, image(img, height: 50%))
  #block(above: 0.4em, below: 0.5em, text(size: 13pt, fill: luma(90), ref))
  #ici
]

#grid(columns: (1fr, 1fr, 1fr), gutter: 0.8em,
  exemple([Imagerie médicale], [Tomographie par émission, Shepp 1982], "images/fig_v4_eda_tep.png")[
    Des centaines de détecteurs, et pas de sources dominantes.
  ],
  exemple([Fukushima], [Débris de combustible, Sugaya 2017, Dumazert 2020], "images/fig_v4_eda_fuku.png")[
    Les positions des sources sont fixées. Problème linéaire.
  ],
  exemple([Détecteur mobile], [Sources radioactives, Hellfeld 2019], "images/fig_v4_eda_mobile.png")[
    Le détecteur s'approche des sources, au lieu de capteurs fixes.
  ],
)
#v(0.3em)
#verdict(orange)[#text(size: 18pt)[Le cas de sources faibles à côté d'une source très intense, vues par des capteurs fixes n'est pas traité nulle part.]]
#verdict(bleu2)[#text(size: 17pt)[On a le même problème en astronomie : une planète près de son étoile. Cela nous donne le *modèle de bruit* (comptage : $sigma prop sqrt("intensité")$) ainsi que l'idée de réestimer la source centrale.]]

== Modélisation

#grid(columns: (1fr, 1.3fr), gutter: 1.5em,
  align(center + horizon, image("images/fig_s_probleme.png", width: 100%)),
  [
    #v(0.5em)
    -Modelisation en 2D dans un hangar de 10 × 20 m, avec des sources ponctuelles.
    - But retrouver la *position* $z_i$ et l'*intensité* $I_i$ de $N$ sources de plutonium *faibles*.
    - Une source *centrale connue*, 100 fois plus que la somme des sources cherchées.
    - $K$ capteurs, placés en $s_k$ autour du hangar, mesurent le signal reçu.

    #cle[
      Modèle choisi (signal en unité arbitraire) : $ y_k = underbrace(sum_(i=1)^N I_i / norm(s_k - z_i)^2, Phi_theta (s_k)) + "bruit" $
    ]
  ],
)


== Pour resumer ce que l'on veut minimiser

#v(0.5em)
On cherche les sources $theta = (z_1, I_1, dots, z_N, I_N)$ qui expliquent le mieux les mesures :
#cle[#text(size: 24pt)[$ hat(theta) = op("arg min", limits: #true)_(z_i in "hangar", thin I_i >= 0) thin chi^2 (theta) , quad quad
  chi^2 (theta) = sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 $]]
#v(0.3em)
avec le signal prédit au capteur $s_k$ :
#cle[#text(size: 24pt)[$ Phi_theta (s_k) = sum_(i=1)^N I_i / norm(s_k - z_i)^2 $]]
#v(0.3em)



== Les difficultés

#align(center, image("images/fig_s_difficile.png", height: 60%))
#grid(columns: (1fr, 1fr, 1fr), gutter: 1em,
    cle[*Bruit fort.* $sigma_k prop sqrt(y_k^"brut")$, source centrale comprise, formule obtenue en utilisant la loi de Poisson.],
  cle[*Combien de sources ?* Le nombre $N$ est inconnu ; ajouter une source améliore toujours l'ajustement.],
  cle[*Minima locaux.* Le critère n'est pas convexe en les positions.],
)



// ==================================================================================================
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
    #plus[+] simple.

    #moins[−] $N$ doit être connu ; une source faible rend la pente très plate : convergence lente, converge vers un minimum local.
    #v(1em)
  
  ],
  // en haut le cas test, en bas le conditionnement
  align(center, stack(spacing: 0.5em,
    image("images/fig_m_descente.png", height: 45%),
    image("images/fig_m_conditionnement.png", height: 45%),
  )),
)

== Méthode de Prony

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #v(0.5em)
    *Idée* : sur un cercle, chaque source laisse une suite géométrique dans les coefficients de Fourier des mesures. 
    #cle[$ c_n = sum_(i=1)^N w_i thin u_i^n $
      #v(-0.2em)
      #align(center, text(size: 17pt)[$u_i = overline(z_i) \/ R$  \ $w_i = I_i \/ (R^2 - abs(z_i)^2)$])]
    #v(0.5em)
    #plus[+] exacte sans bruit, instantanée, donne $N$.

    #moins[−] capteurs sur un cercle seulement ; une source faible passe sous le seuil du bruit.
    #v(1em)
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
   
  ],
)

== ML + BIC

#grid(columns: (1.15fr, 1fr), gutter: 1.5em,
  [
    #v(0.5em)
    *Idée* : séparer *où* (meilleur ajustement $chi^2$ aux mesures, pondéré par le bruit $sigma_k$) et *combien* (on ajoute des sources tant que le gain dépasse une pénalité).
    #cle[$ C(N) = chi^2 (hat(theta)_N) + 3 N log K $]
    #v(0.5em)
    #plus[+] proche de la meilleure précision possible quand le bruit est faible.

    #moins[−] non convexe, la plus lente.
    #v(1em)
  ],
  align(center, image("images/fig_m_mlbic.png", height: 88%)),
)

// ==================================================================================================
= Résultats

== Cadre expérimental

#align(center, image("images/fig_s_cadre.png", height: 58%))
#grid(columns: (1fr, 1fr), gutter: 1.5em,
  [
    - *Deux cas* : 2 sources ($N = 1$) et 5 sources ($N = 4$), centrale comprise.
    - *Deux dispositions* : cercle seul ou cercle + grille.
    
  ],
  [
    - Source centrale *100 fois* une source cherchée moyenne.
    - *100 tirages* : positions et intensités au hasard.
    
  ],
)

== Évaluer une reconstruction

// Légende des couleurs en haut, figure avec l'échelle du score à droite, formule en dessous.
#let col-manque = rgb("#1b9e77")
#let col-trop = rgb("#d95f02")
#let col-depl = rgb("#7570b3")

#align(center, text(size: 17pt)[
  #pastille(col-manque) *Manqué* : réel, non annoncé #h(1.4em)
  #pastille(col-trop) *En trop* : annoncé, absent #h(1.4em)
  #pastille(col-depl) *Déplacement* : trouvé, mal placé
])
#v(-0.3em)
#grid(columns: (1fr, 9.5em), gutter: 1.2em, align: horizon,
  image("images/fig_v4_score.png", width: 100%),
  verdict(bleu)[#text(size: 17pt)[
    *0* : parfait \
    #v(0.2em)
    *1* : rien annoncé \
    #v(0.2em)
    *> 1* : pire que rien
  ]],
)
#v(-0.4em)
#text(size: 19pt)[
  $ E_tau = min_(gamma >= 0) [
    #text(fill: col-depl)[$underbrace(scripts(sum)_(i j) gamma_(i j) norm(z_i - hat(z)_j), "déplacement")$]
    + #text(fill: col-manque)[$underbrace(tau (scripts(sum)_i I_i - scripts(sum)_(i j) gamma_(i j)), "plutonium manqué")$]
    + #text(fill: col-trop)[$underbrace(tau (scripts(sum)_j hat(I)_j - scripts(sum)_(i j) gamma_(i j)), "nettoyage inutile")$] ] $
]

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
    [*ML + BIC*], [0,14], [*0,001*], [*0,87*], [*0,001*], [0,7 à 1,5 s],
    [BLASSO], [*0,13*], [*0,001*], [1,26], [0,007], [0,2 à 0,9 s],
    [Prony], [0,14], [--], [1,16], [--], [0,02 s],
    table.hline(),
  )
}))
#align(center, petit[Score de transport moyen, cadre du projet, 100 tirages par case ; temps médian d'une reconstruction à 5 sources (fourchette : selon la disposition des capteurs). Prony n'utilise que le cercle.])
#grid(columns: (1.5fr, 1fr), gutter: 1.2em, align: horizon,
  [
    #set text(size: 18pt)
    - *2 sources* : sur le cercle, toutes les méthodes se valent.
    - *5 sources* : *ML + BIC* est le meilleur, sur le cercle comme avec la grille.
    - Partis au hasard, descente et Gauss–Newton se bloquent dans des minima locaux avec la grille.
  ],
  cle[À 5 sources, *cercle seul* : aucune méthode ne fait nettement mieux que rien. \ *Avec la grille* : ML + BIC et le BLASSO retrouvent tout.],
)

// ==================================================================================================
= Ouverture

// Sources surfaciques : rapport v1, section 5.1 et annexe B. Figures : python figures_v4.py.

== Pistes pour la suite

#v(0.6em)
#grid(columns: (1fr, 1fr, 1fr), gutter: 1em, 

  carte([Les méthodes], couleur: bleu, hauteur: 68%)[
    - *Réestimer la source centrale* avec les sources cherchées.
    - Un *prior* plus réaliste pour ML + BIC.
    - *Combiner* les méthodes pour accélérer la convergence.
  ], 
  carte([Les capteurs], couleur: orange, hauteur: 68%)[
    - Leur *disposition* limite plus que la méthode : quantifier ce que la disposition nous permet de voir.
    - Chercher les positions qui apportent *le plus d'information*.
  ],
  carte([Le modèle physique], hauteur: 68%)[
    - *Autres erreurs de mesure* : étalonnage, bruit de fond.
    - *Murs et protections* qui atténuent le rayonnement, à simuler comme à Fukushima.
    - *Trois dimensions* : sources hors du sol, capteurs à plusieurs hauteurs.
  ],
 
 
)

== Et si les sources sont des taches ?

// Version courte des sources surfaciques ; le détail (3 slides) est en annexe.
#v(1fr)
#grid(columns: (1fr, 1.15fr), gutter: 1.5em, align: horizon,
  move(dx: -1.2em, image("images/fig_v4_segment_seul.png", width: 100%)),
  [
    #set text(size: 19pt)
    #verdict(bleu2)[#text(size: 19pt)[*Une tache circulaire = un segment de points*, alignés sur la demi-droite issue de la source centrale.]]
    #v(0.6em)
    #verdict(vert)[#text(size: 19pt)[*Identifiabilité* : avec des mesures exactes, on retrouve le nombre de taches, leurs centres, leurs intensités et leur profil.]]
    #v(0.6em)
    #verdict(orange)[#text(size: 19pt)[*Au premier ordre*, une tache se voit comme *un point apparent*, à peine décalé ; *son rayon reste invisible*.]]
  ],
)
#v(1fr)

// ==================================================================================================
// Diapositives de secours, après la conclusion.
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

== Pourquoi ML + BIC atteint la borne de Cramér–Rao ?

// Même H que la diapo précédente : c'est la matrice de Fisher.
#set text(size: 18pt)
*La borne.* Pour tout estimateur sans biais : #box[$"Cov"(hat(theta)) >= H^(-1)$], avec la même $H = sum_k g_k g_k^top = G^top G$ que pour le BIC (matrice de Fisher, $G$ : lignes $g_k^top$).

*Maximum de vraisemblance.* Bruit gaussien d'écart type $sigma_k$ : minimiser $chi^2$, c'est maximiser la vraisemblance. Près des vraies sources $theta^*$, le modèle est linéaire ; avec $w_k = epsilon_k \/ sigma_k$ le bruit blanchi :
#cle[$ chi^2 (theta) approx norm(w - G (theta - theta^*))^2 quad => quad hat(theta) - theta^* = H^(-1) G^top w quad => quad "Cov"(hat(theta)) = H^(-1) G^top G thin H^(-1) = H^(-1) $]
L'erreur est *exactement* à la borne : on ne peut pas faire mieux avec ces mesures.

#grid(columns: (1fr, 1fr), gutter: 1em,
  verdict(vert)[
    *Conditions, remplies par ML + BIC :* \
    bon nombre $N$ (BIC) ; minimum *global* en pratique (chaque source ajoutée au meilleur point d'une grille, puis toutes réajustées ensemble) ; bruit faible (linéarisation valable) ; $sigma_k$ connus.
  ],
  verdict(rouge)[
    *Quand ça casse :* une source sous le bruit est oubliée par le BIC, ou deux sources se confondent : l'estimateur est biaisé, la borne ne s'applique plus.
  ],
)
#message[Atteindre la borne : *la limite vient des mesures*, pas de la méthode, d'où l'enjeu de la disposition des capteurs.]

== Comment marche Gauss–Newton ?

// Code : localisation/descente.py (gauss_newton). Figure : python figures_methodes.py.
#set text(size: 17pt)
#grid(columns: (1.35fr, 1fr), gutter: 1.5em,
  [
    *Idée* : même critère $L(theta) = 1/2 norm(r(theta))^2$ et même départ que la descente, mais chaque pas tient compte de la *courbure*.
    #cle[
      $r(theta) = Phi_theta - y$ : écarts aux $K$ mesures. #h(0.6em) $J = (partial Phi_theta) / (partial theta)$ : leurs dérivées, matrice $K times 3N$.
    ]
    *À chaque itération :*
    + *Linéariser* le modèle autour de $theta$ : $ r(theta + delta) approx r(theta) + J delta $
    + *Résoudre* le problème de moindres carrés obtenu : $ min_delta norm(r(theta) + J delta)^2 quad => quad (J^top J) thin delta = - J^top r(theta) $
    + *Limiter le pas* à une région de confiance $norm(delta) <= Delta$, avec $z_i in "hangar"$ et $I_i >= 0$. Si $L$ baisse comme prévu, on avance et $Delta$ peut grandir ; sinon, $Delta$ diminue.

    #plus[+] $J^top J$ allonge le pas là où la pente est plate (source faible) : *34 pas* ici, contre 20 000 pour la descente.

    #moins[−] $N$ doit être connu ; minimum *local* : tout dépend du départ.
  ],
  align(center, image("images/fig_m_gauss_newton.png", height: 88%)),
)


== Comment marche Prony ?

// Code : localisation/prony.py (prony_circle, niveau_bruit). Figure de la diapo Prony : python figures_methodes.py.
#set text(size: 17pt)
#grid(columns: (1fr, 1fr), gutter: 1.5em,
  [
    *Les harmoniques.* Centre du cercle à l'origine, capteurs en $R e^(upright(i) t_k)$, $t_k = 2 pi k \/ K$ :
    #cle[
      $ c_n = 1/K sum_(k=1)^K y_k thin e^(-upright(i) n t_k) = sum_(i=1)^N w_i thin u_i^n $
      - $u_i = overline(z_i) \/ R$ : position ($abs(u_i) < 1$)
      - #box[$w_i = I_i \/ (R^2 - abs(z_i)^2)$] : intensité
    ]
    *Pourquoi on compte les sources.* Matrice de Hankel $H = [c_(m+k)]_(m, k)$ : ligne $m + 1$ = ligne $m$ décalée.
    - 1 source : $c_(n+1) = u thin c_n$ → lignes proportionnelles → *rang 1*.
    - $N$ sources : *rang $N$* → $N$ valeurs singulières non nulles.
    #moins[−] l'information d'une source décroît comme $abs(u_i)^n$, le bruit de la source centrale touche tous les $c_n$ pareil.
  ],
  [
    *Algorithme* (calcul direct, quelques centièmes de seconde) :
    + *Harmoniques* $c_0, dots, c_(K\/2 - 1)$ par transformée de Fourier discrète.
    + *Nombre de sources* : valeurs singulières de $H$ au-dessus du seuil. Seuil = quantile 99 % de la plus grande valeur singulière du *bruit seul*, simulé avec les $sigma_k$ des capteurs. Par l'inégalité de Weyl, le bruit ne crée une fausse source qu'*une fois sur cent*.
    + *Positions* : les $u_i$ sont les valeurs propres du décalage $H_(m) -> H_(m+1)$, restreint aux $N$ premières directions ; $z_i = R thin overline(u_i)$.
    + *Intensités* : moindres carrés sur $c_n = sum_i w_i u_i^n$, puis $I_i = w_i (R^2 - abs(z_i)^2)$.
  ],
)

== Des sources ponctuelles aux taches

#grid(columns: (0.85fr, 1.3fr), gutter: 1.5em,
  align(center + horizon, image("images/fig_v4_tache.png", width: 100%)),
  [
    #set text(size: 18pt)
    - Sur le terrain, le plutonium forme souvent des *taches* : déversement, ruissellement, matériau entreposé.
    - Une tache est une *densité* $f >= 0$ : chaque élément de surface rayonne comme une source ponctuelle.
    #cle[$ Phi(s) = integral f(z) / norm(s - z)^2 dif A(z) $ #align(center, text(size: 16pt)[tache de centre $z_0$, de rayon $rho$, d'intensité totale $M$])]
    #v(0.2em)
    #verdict(orange)[
      *Une tache rayonne-t-elle comme un point placé en son centre ?* \
      *Non* : le noyau $1 \/ r^2$ n'est pas harmonique, la propriété de la moyenne ne s'applique pas. *Mais presque…*
    ]
    #petit[Étude théorique ; nos méthodes n'ont pas encore été simulées sur des taches.]
  ],
)

== Une tache est un segment de points

#grid(columns: (1fr, 1.25fr), gutter: 1.2em,
  [
    #align(center, image("images/fig_v4_anneau.png", height: 50%))
    #verdict(bleu2)[
      *Un anneau = un point, exactement.* Même signal qu'une source d'intensité $alpha M$ placée en $c + alpha (z_0 - c)$, avec $alpha > 1$.
    ]
  ],
  [
    #align(center, image("images/fig_v4_segment.png", height: 50%))
    #verdict(bleu2)[
      *Un disque = des anneaux = un segment de points*, porté par la demi-droite issue de $c$.
    ]
  ],
)
#v(0.1em)
#verdict(vert)[
  *Théorème (identifiabilité).* Avec des mesures exactes, on retrouve le *nombre* de taches, leurs *centres*, leurs *intensités* et même leur *profil*, si aucune tache n'est centrée en $c$ et si deux taches ne sont jamais vues dans la même direction depuis $c$. \
  #text(size: 14.5pt, fill: luma(70))[Sinon : anneaux indiscernables, tache centrée en $c$ = signal constant. Ce résultat ne dit rien de la précision avec du bruit.]
]

== Ce que voient vraiment les capteurs

#cle[
  *Au premier ordre, une tache est un point apparent :*
  #v(-0.3em)
  $ z_"app" = c + (1 + kappa)(z_0 - c), quad M_"app" = (1 + kappa) M, quad kappa = ⟨q⟩ \/ (R^2 - norm(z_0 - c)^2) $
  #v(-0.3em)
  #grid(columns: (1fr, auto), align: (left + horizon, right + horizon),
    text(size: 15pt, fill: luma(70))[$⟨q⟩$ : moyenne de $norm(z - z_0)^2$ sur la tache \ $R$ : rayon du cercle de capteurs],
    text(size: 17pt)[Tache de 1 m à 5 m de $c$ : *décalage de 2,5 cm*],
  )
]
#grid(columns: (1fr, 1fr), gutter: 1.2em,
  [
    #align(center, image("images/fig_v4_rayon.png", height: 41%))
    #verdict(vert)[
      *Le rayon est invisible* : gain de $chi^2$ d'au plus 0,16, loin du seuil du BIC ($approx 4$). Une tache = 3 paramètres, comme un point : *nos méthodes restent valables*.
    ]
  ],
  [
    #align(center, image("images/fig_v4_centrale.png", height: 41%))
    #verdict(rouge)[
      *La source centrale doit être réestimée* : étendue mais retirée comme un point, elle crée une fausse source (40 % pour 1 m de rayon). 1 cm de décalage : 25 → 34 cm d'erreur.
    ]
  ],
)
