// Fiche synthèse des méthodes de reconstruction
// Compiler : typst compile presentation/fiche_synthese_methodes.typ

#set document(title: "Fiche synthèse des méthodes de reconstruction", author: "Florian Guillaumey, cyril flury-herard, Solal benhaim")
#set page(paper: "a4", margin: (x: 2.2cm, y: 1.7cm), numbering: "1")
#set text(lang: "fr", size: 11pt)
#set par(justify: true)
#set enum(indent: 0.5em)
#set list(indent: 0.5em)
#show heading.where(level: 2): set block(above: 1.6em, below: 0.8em)

= Fiche synthèse des méthodes de reconstruction

Novembre 2026 · Florian Guillaumey

Un outil de simulation, puis deux méthodes pour retrouver des sources ponctuelles à partir de capteurs placés sur un cercle : une formule exacte (Prony), puis son affinage statistique (maximum de vraisemblance).

== Outil de simulation

Un simulateur Python génère des situations aléatoires, simule les mesures des capteurs et teste les méthodes de reconstruction dessus. Tout se règle par des fichiers de configuration, et chaque résultat se reproduit à l'identique à partir d'une graine.

- *Génération* : nombre de sources $N$ selon une loi de Poisson, positions uniformes dans le domaine, intensités de somme fixée, source centrale fixe, bruit relatif gaussien ou de comptage de Poisson.
- *Reconstruction* : chaque méthode reçoit les mesures et renvoie les sources estimées, comparées ensuite aux vraies.
- *Banc d'essai* : compare les méthodes en faisant varier un paramètre (bruit, nombre de capteurs, nombre moyen de sources), avec la borne de Cramér-Rao comme référence.
- *Jeux de données* pour entraîner des modèles d'apprentissage : 100 000 situations en 14 s.

Le modèle direct accepte des capteurs placés n'importe où ; seule la disposition en cercle est codée pour l'instant.

#figure(
  image("figures/situation.png", width: 82%),
  caption: [Une situation simulée : 4 sources (points rouges), la source centrale (étoile), 64 capteurs sur le cercle (orange). À droite, les mesures des capteurs selon leur angle.],
)

== 1. Méthode de Prony

*Idée.* Vues en fonction de l'angle du capteur, les mesures forment une série de Fourier dont les coefficients sont des puissances des positions des sources : on lit les sources directement dans ces coefficients.

*Esquisse de la preuve* (calculs sautés).

+ En complexe, un capteur est en $R e^(i t)$, une source en $z = rho e^(i theta)$, avec $rho < R$.
+ Le noyau $1 \/ r^2$ sur un cercle est le noyau de Poisson ; il se développe en série de Fourier (admis) :
  $ 1 / abs(R e^(i t) - z)^2 = 1 / (R^2 - rho^2) sum_(n in ZZ) (rho / R)^abs(n) e^(i n (t - theta)) $
+ En sommant sur les sources, les coefficients de Fourier des mesures valent :
  $ c_n = sum_(i=1)^N w_i u_i^n, quad u_i = overline(z_i) / R, quad w_i = I_i / (R^2 - rho_i^2) $
+ Une somme de $N$ exponentielles vérifie une récurrence linéaire d'ordre $N$, dont le polynôme caractéristique a pour racines les $u_i$. Conséquence : la matrice de Hankel $[c_(j+k)]$ est de rang $N$, et ses valeurs propres généralisées donnent les $u_i$ (donc les positions).
+ Les $w_i$ (donc les intensités) s'obtiennent ensuite par un système linéaire.

*Résultat.* Sans bruit, reconstruction exacte du nombre de sources, des positions et des intensités, dès $K >= 4N - 1$ capteurs équirépartis. Calcul direct, environ 1 ms.

#figure(
  image("figures/prony_bruit.png", width: 72%),
  caption: [Prony sur une même situation simulée : exact sans bruit (à gauche), une source perdue avec 0,1 % de bruit (à droite). Points rouges : vraies sources ; carrés : sources retrouvées.],
)

*Limites.*
- Capteurs sur un cercle, équirépartis, et sources ponctuelles : la preuve repose sur ces deux points.
- Très sensible au bruit : l'information sur une source décroît comme $(rho \/ R)^n$ avec $n$, et disparaît vite sous le bruit. Dès 0,1 % de bruit, une source faible proche du centre est perdue.

#figure(
  image("figures/fourier_decroissance.png", width: 54%),
  caption: [Contribution de chaque source aux coefficients $c_n$ : elle décroît comme $(rho \/ R)^n$. Les lignes noires marquent le niveau du bruit ; au-dessous, l'information est perdue. Les sources proches du centre ($rho \/ R = 0,42$) ne sont visibles que dans les premiers coefficients.],
)




== 2. Prony + maximum de vraisemblance

*Idée.* Prony donne un bon point de départ ; on l'ajuste ensuite pour trouver les sources qui expliquent le mieux les mesures, compte tenu du bruit et de ce qu'on sait déjà.

#block(sticky: true)[*Principe.*]

+ #block(breakable: false)[Pour un nombre de sources $N$ fixé, on minimise l'écart entre mesures et modèle, chaque capteur étant pondéré par son niveau de bruit $sigma_k$ :
  $ chi^2 (theta) = sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 $]
+ Contraintes : sources dans le domaine, intensités positives, somme des intensités connue.
+ Minimisation itérative (Gauss-Newton avec région de confiance), en partant de la solution de Prony : une dizaine de pas.
+ On recommence pour $N = 1$ à $6$ et on garde le $N$ qui minimise $chi^2 + 3 N log K$ (critère BIC, qui pénalise les sources en trop).

*Résultat.*
- Quand $N$ est bien estimé, la précision est optimale : elle atteint la borne de Cramér-Rao, meilleure précision possible d'un estimateur non biaisé.
- Le comptage reste le point faible : avec 3 sources en moyenne, $N$ est correct dans 59 % des cas à 0,1 % de bruit, et 34 % à 1 % (contre 36 % et 22 % pour Prony seul).
- Environ 100 ms par situation.

#figure(
  image("figures/n_correct.png", width: 75%),
  caption: [Banc d'essai : proportion de situations où le nombre de sources est bien estimé, selon le bruit ($lambda$ = nombre moyen de sources, 200 situations par point).],
)

*Limites.*
- Dépend du point de départ : si Prony se trompe beaucoup, l'optimisation peut s'arrêter sur une mauvaise solution.
- L'estimation de $N$ par le BIC rate surtout des sources faibles ou proches d'une autre.




== Méthode du Frank-Wolfe glissant (BLASSO)

*Idée.* Au lieu de chercher $N$ et les positions (problème non convexe), on cherche une distribution de sources $mu = sum_i I_i thin delta_(z_i)$ qui minimise un critère *convexe* :
$ min_(mu >= 0) thin 1/2 sum_(k=1)^K (y_k - sum_i I_i thin phi(s_k, z_i))^2 + lambda sum_i I_i . $
$lambda$ est le « prix » d'une unité d'intensité : une source n'est gardée que si elle explique assez de signal pour le payer. $N$ sort tout seul.

*Le certificat.* Avec le résidu $r_k = y_k - sum_i I_i thin phi(s_k, z_i)$, on pose
$ eta(z) = 1/lambda sum_k phi(s_k, z) thin r_k , $
la ressemblance entre le résidu et le signal d'une source placée en $z$. Ajouter une petite source $epsilon$ en $z$ change le critère de $epsilon lambda (1 - eta(z))$ : *si $eta(z) > 1$, ajouter une source en $z$ fait baisser le critère ; si $eta <= 1$ partout, plus rien ne l'améliore*, et comme le problème est convexe, on est au minimum global.

*Algorithme.* On part de zéro source ($r = y$) et on répète :
+ *Où ajouter ?* On cherche le maximum $z^star$ de $eta$ (grille fine du domaine, puis affinage). C'est là que le résidu ressemble le plus à une source, donc là qu'un ajout fait le plus baisser le critère.
+ *Faut-il ajouter ?* Si $eta(z^star) <= 1$, aucune source ne paie plus son prix : *on s'arrête*, la solution est certifiée optimale et $N$ est le nombre de sources placées.
+ *Ajouter.* Sinon, on place une source en $z^star$ et on recalcule *toutes* les intensités, positions fixées. À positions fixées, le signal est linéaire en $I$, donc ce sous-problème est convexe et se résout exactement. Les anciennes sources se réajustent, car la nouvelle explique une partie de leur signal.
+ *Glisser.* On ajuste *ensemble* positions et intensités par descente de gradient. Ce n'est pas convexe en $z$, mais on part de très près : c'est une correction locale. Elle est indispensable pour deux sources proches : la première se place d'abord entre elles, et ne glisse vers sa vraie place qu'après l'ajout de la seconde.
+ *Nettoyer.* On supprime les sources d'intensité nulle, on fusionne celles qui se superposent, et on revient en 1 avec le nouveau résidu.
À la fin, on recalcule les intensités sans pénalité (débiaisage), car $lambda$ les a tirées vers le bas.

*Deux préparations.*
- *Blanchir* : diviser chaque capteur par son bruit $s_k = sigma thin y_k^"brut"$, pour que les capteurs bruités (près de la source centrale) ne dictent pas $lambda$. Décisif avec des capteurs dans le domaine.
- *Normaliser* : remplacer $phi(z)$ par $phi(z) \/ norm(phi(z))$. Sinon les sources près des capteurs, qui donnent 215 fois plus de signal, sont « bon marché »(on a toujours $mu>1 $ ici  ), et des sources parasites apparaissent aux coins.

*Garantie* (Duval–Peyré, 2015) #text(fill:red)[ a faire bib]. Succès exact si les $3N$ colonnes $phi(z_i), partial_x phi(z_i), partial_y phi(z_i)$ sont indépendantes (il faut $K >= 3N$) et si le certificat idéal reste sous 1 hors des sources.

*Essais : cercle + grille 16 × 32 (576 capteurs), version blanchie.* 5 tirages par cas. Réussite = bon nombre de sources et chaque source bien placée. Erreurs et temps : médianes sur les 5 tirages (la moyenne serait faussée par quelques tirages extrêmes : erreur de 8,2 ou calcul de 167 s).
#figure(
  {
    set text(size: 8.5pt)
    table(
      columns: 10, align: center + horizon, stroke: 0.4pt + gray,
      table.header(
        table.cell(rowspan: 2)[*$N$*], table.cell(rowspan: 2)[*cas*],
        table.cell(colspan: 4)[*cercle seul (64 capteurs)*],
        table.cell(colspan: 4)[*cercle + grille 16 × 32 (576 capteurs)*],
        [*$N$ estimé*], [*erreur position*], [*erreur intensité*], [*temps*],
        [*$N$ estimé*], [*erreur position*], [*erreur intensité*], [*temps*],
      ),
      [2], [sans bruit, sans centrale], [2,2], [0,002], [$3 dot 10^(-4)$], [0,02 s], [2,0], [$2 dot 10^(-6)$], [$2 dot 10^(-5)$], [0,08 s],
      [2], [sans bruit, avec centrale], [2,2], [0,002], [$3 dot 10^(-4)$], [0,02 s], [2,0], [$2 dot 10^(-6)$], [$2 dot 10^(-5)$], [0,07 s],
      [2], [$sigma = 10^(-3)$, sans centrale], [2,0], [0,005], [$9 dot 10^(-4)$], [0,02 s], [5,0], [$3 dot 10^(-4)$], [$4 dot 10^(-4)$], [0,06 s],
      [2], [$sigma = 10^(-3)$, avec centrale], [2,0], [0,38], [0,02], [0,03 s], [2,0], [$5 dot 10^(-4)$], [$4 dot 10^(-4)$], [0,06 s],
      [5], [sans bruit, sans centrale], [7,8], [3,2], [3,4], [0,32 s], [5,8], [$3 dot 10^(-5)$], [$2 dot 10^(-4)$], [0,36 s],
      [5], [sans bruit, avec centrale], [7,8], [3,2], [3,4], [0,31 s], [5,8], [$3 dot 10^(-5)$], [$2 dot 10^(-4)$], [0,35 s],
      [5], [$sigma = 10^(-3)$, sans centrale], [5,8], [3,1], [1,0], [0,26 s], [5,4], [$6 dot 10^(-4)$], [$5 dot 10^(-4)$], [0,15 s],
      [5], [$sigma = 10^(-3)$, avec centrale], [3,8], [2,3], [1,6], [0,06 s], [6,0], [0,08], [0,33], [0,23 s],
      [10], [sans bruit, sans centrale], [12,6], [7,8], [2,9], [5,9 s], [13,8], [0,02], [0,08], [3,3 s],
      [10], [sans bruit, avec centrale], [12,6], [7,8], [2,9], [6,5 s], [13,6], [0,02], [0,08], [3,0 s],
      [10], [$sigma = 10^(-3)$, sans centrale], [7,8], [3,4], [3,1], [0,40 s], [11,0], [0,02], [0,09], [0,8 s],
      [10], [$sigma = 10^(-3)$, avec centrale], [4,0], [1,7], [7,2], [0,06 s], [11,2], [0,21], [0,80], [1,1 s],
    )
  },
  caption: [Frank-Wolfe glissant blanchi, 5 tirages par cas. $N$ estimé : moyenne sur les tirages. Erreurs : erreur maximale sur les sources du tirage, puis médiane sur les 5 tirages. Temps : médiane.],
)



#grid(
  columns: 2, gutter: 12pt,
  figure(image("figures/3 sources fw.png", width: 85%),
    caption: [Cercle seul (64 capteurs), 5 sources, $sigma = 10^(-3)$, avec centrale : 3 estimées.]),
  figure(image("figures/10 sources fw.png", width: 70%),
    caption: [Cercle + grille 16 × 32, 10 sources, $sigma = 10^(-3)$, avec centrale : 14 estimées.]),
)

#figure(image("figures/30 sources fw.png", width: 55%),
  caption: [Cercle + grille, version blanchie, 30 sources, $sigma = 10^(-3)$, avec centrale : 31 estimées, échec au sens strict, mais 24 vraies sources sur 30 retrouvées à 0,1 près et 26 à 0,5 près.])

*Résultat et limites.* Rapide (moins d'une seconde), $N$ estimé directement, et presque aussi bon que le maximum de vraisemblance pour 1 et 2 sources. Mais $lambda$ biaise les positions (environ 2 fois la borne de Cramér-Rao), et la garantie tombe dès 3 sources (vraie dans 20 % des tirages) : pour 3 sources à 0,1 % de bruit, 5 % de réussite, contre 40 % pour le maximum de vraisemblance.


// Section « Maximum de vraisemblance + BIC » pour la fiche synthèse des méthodes.
// Notations de la fiche : N sources, K capteurs placés en s_k, mesures y_k, bruit du capteur k : sigma_k.
// Les lignes #set ne servent qu'à compiler ce fichier seul : supprime-les si tu colles la section dans la fiche.
// Section « Maximum de vraisemblance + BIC » pour la fiche synthèse des méthodes.
// Notations de la fiche : N sources, K capteurs placés en s_k, mesures y_k, bruit du capteur k : sigma_k.
// Les lignes #set ne servent qu'à compiler ce fichier seul : supprime-les si tu colles la section dans la fiche.

#set text(lang: "fr")
#set par(justify: true)

== Méthode du maximum de vraisemblance + BIC

*Idée.* On sépare les deux questions que le Frank-Wolfe mélange dans $lambda$ : *où* sont les sources (maximum de vraisemblance, sans pénalité) et *combien* il y en a (critère BIC, sans réglage). Les deux viennent de la même probabilité $p(y | dot)$ des mesures.

*D'où vient le $chi^2$ : le maximum de vraisemblance.* Si les sources sont $theta = (z_i, I_i)_(i <= N)$, le capteur $k$ mesure le modèle $f_k (theta) = sum_i I_i thin phi(s_k, z_i)$ plus un bruit gaussien d'écart type $sigma_k = sigma thin y_k^"brut"$. Les bruits sont indépendants, donc on multiplie les densités des $K$ capteurs :
$ p(y | theta) = product_(k=1)^K 1 / (sqrt(2 pi) thin sigma_k) exp(-1/2 ((y_k - f_k (theta)) / sigma_k)^2) prop e^(-chi^2(theta) \/ 2), quad chi^2(theta) = sum_(k=1)^K ((y_k - f_k (theta)) / sigma_k)^2 . $
Les sources les plus probables minimisent donc $chi^2$ : l'écart aux mesures *en unités de bruit*, où chaque capteur compte selon sa fiabilité. Pour les vraies sources, chaque terme vaut environ 1, donc $chi^2 approx K$.

*D'où vient le BIC : la probabilité de $N$ sources.* Pour choisir $N$, on veut la probabilité des mesures s'il y a $N$ sources, *toutes positions confondues*. C'est la moyenne de $p(y | theta)$ sur toutes les configurations possibles, pondérées par un a priori $pi(theta)$ (par exemple positions uniformes) :
$ p(y | N) = integral p(y | theta) thin pi(theta) dif theta . $
On développe $chi^2$ à l'ordre 2 autour de son minimum $hat(theta)$ (le gradient y est nul) : $chi^2(theta) approx chi^2(hat(theta)) + delta^top H delta$, avec $delta = theta - hat(theta)$ et $H approx J^top J$ ($J$ : dérivées du modèle blanchi). L'intégrale devient celle d'une gaussienne :
$ p(y | N) approx e^(-chi^2(hat(theta)) \/ 2) thin pi(hat(theta)) thin (2 pi)^(3N \/ 2) thin abs(H)^(-1\/2) . $
$H$ est une somme de $K$ contributions (une par capteur), donc $log abs(H) approx 3N log K$. En passant à $-2 log$ :
$ C(N) = chi^2(hat(theta)_N) + 3N log K . $
Chaque source coûte $3 log K approx 12","5$ (64 capteurs) : elle n'est gardée que si elle fait baisser $chi^2$ de plus.

*Lien avec la borne de Cramér-Rao.* $H = J^top J$ est aussi la *matrice de Fisher* : $H^(-1)$ est la plus petite covariance possible pour un estimateur sans biais. Près de la vérité, l'erreur du maximum de vraisemblance vaut $H^(-1) J^top w$ ($w$ : bruit blanchi), de covariance exactement $H^(-1)$ : il atteint la borne, on ne peut pas faire mieux.

*Algorithme (glouton).* On ajoute les sources une à une, là où le résidu ressemble le plus à la signature d'une source, puis on réajuste toutes les positions et intensités en minimisant $chi^2$. On s'arrête quand $C(N)$ remonte, puis on retire les sources dont l'absence fait baisser $C$.

*Résultat et limites.* Meilleure méthode dans tous nos tests, sans réglage, en 0,1 à 0,5 s pour 1 à 5 sources. Sur le cercle avec la source centrale, à 0,1 % de bruit : 75 % de réussite pour 2 sources et 40 % pour 3, contre 70 % et 5 % pour le Frank-Wolfe ; sur les tirages que la borne déclare possibles, 94 à 100 %. Ses limites sont celles des données : 4 sources sur 50 avec le cercle, 45 sur 50 avec une grille de capteurs dans le domaine (en 23 min). Il faut connaître $sigma$ : mieux vaut le surestimer que le sous-estimer.


#figure(image("figures/ml 30 sources.png", width: 55%),
  caption: [Cercle + grille, version blanchie, 30 sources, $sigma = 10^(-3)$, avec centrale : 27 estimées, échec au sens strict])
