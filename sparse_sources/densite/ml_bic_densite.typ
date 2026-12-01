// Sources à densité : généralisation du maximum de vraisemblance et du critère BIC
// Compiler : typst compile ml_bic_densite.typ  (la figure delta_chi2_disque.png doit être dans le même dossier)

#set document(title: "Sources à densité : maximum de vraisemblance et BIC")
#set page(paper: "a4", margin: (x: 2.2cm, y: 2cm), numbering: "1 / 1")
#set text(lang: "fr", size: 11pt)
#set par(justify: true)
#set heading(numbering: "1.1.")
#set math.equation(numbering: "(1)")
#show heading.where(level: 1): set block(above: 1.6em, below: 0.9em)
#show figure.caption: set text(size: 9.5pt)

#let encadre(corps) = block(stroke: 0.6pt + luma(120), inset: 10pt, radius: 2pt, width: 100%, corps)
#let enonce(nom, corps) = block(stroke: 0.5pt + luma(170), inset: 9pt, width: 100%, above: 1em, below: 1em)[*#nom.* #corps]
#let preuve(corps) = block(above: 0.6em, below: 1em)[_Preuve._ #corps #h(1fr) $square$]

#align(center)[
  #text(16pt, weight: "bold")[Sources à densité : maximum de vraisemblance et BIC]\
  #v(2pt)
  #text(11.5pt)[Choisir entre source ponctuelle et disque, et mesurer le rayon]\
  #v(2pt)
  #text(10pt)[Novembre 2026 · Cyril Flury-Hérard]
]

#v(0.6em)

#encadre[
  *Ce qu'il faut retenir.*
  + La méthode du maximum de vraisemblance associée au critère BIC se généralise sans changer de principe aux sources à densité : seul le modèle direct change. Pour un disque radial, le signal a une forme fermée, valable pour tout capteur situé hors du disque.
  + Le même critère choisit à la fois le nombre de sources et la forme de chacune : un paramètre de plus coûte $log K$, donc un disque uniforme n'est retenu que s'il fait baisser $chi^2$ de plus de $log K$ par rapport à une source ponctuelle.
  + En $rho = 0$, le problème est singulier : un disque est une source ponctuelle apparente à l'ordre $rho^4$ près. Le BIC reste une règle de décision utilisable, mais sa justification par l'approximation de Laplace tombe ; le test rigoureux est un test du rapport de vraisemblance au bord.
  + Avec le cercle de capteurs du projet, le gain attendu en $chi^2$ ne dépasse pas $10^(-4)$ : le critère garde toujours la source ponctuelle, et la borne de Cramér-Rao sur le rayon dépasse 50 m. Les méthodes ponctuelles suffisent, à condition de lire leur sortie comme une source apparente.
  + Avec une grille de capteurs dans le hangar, le disque est reconnu dès un rayon de 0,5 m dans 100 % des tirages simulés, et son rayon est estimé à environ 1 cm près.
]

= Cadre

== Le problème
Le hangar est modélisé par le domaine plan $D = [0, 10] times [0, 20]$, de centre $c = (5, 10)$. Les mesures sont fournies par $K$ capteurs placés en $s_1, dots, s_K$ : dans le dispositif du projet, $K = 64$ capteurs régulièrement répartis sur le cercle de centre $c$ et de rayon $R = sqrt(125) approx 11","2$ m, qui passe par les coins de $D$. Une source connue d'intensité $I_c = 5000$ occupe le centre $c$ ; l'intensité totale des sources recherchées vaut 100.

Jusqu'ici, les sources recherchées étaient ponctuelles : la source $j$ est décrite par sa position $a_j in D$ et son intensité $M_j > 0$, et le capteur $k$ mesure, une fois retirée la contribution de la source centrale,
$ Phi(s_k) = sum_(j=1)^N M_j / norm(s_k - a_j)^2 . $
Les mesures sont entachées d'un bruit relatif gaussien : la mesure brute $y_k^"brut"$, source centrale comprise, est lue $y_k^"brut" (1 + sigma epsilon_k)$, avec $epsilon_k tilde cal(N)(0, 1)$ indépendants. Le capteur $k$ a donc un bruit d'écart type $sigma_k = sigma thin y_k^"brut"$, dominé par la source centrale.

== Sources à densité
Une source réelle (un dépôt, une contamination étalée) occupe une surface. On la décrit par une densité d'intensité $f >= 0$, intégrable et à support compact. Chaque élément de surface $d A(z)$ rayonne comme une source ponctuelle d'intensité $f(z) d A(z)$, et le capteur $k$ mesure
$ Phi(s_k) = integral f(z) / (norm(s_k - z)^2 + h_k^2) dif A(z), quad M = integral f dif A, $ <eq:densite>
où $M$ est la masse (intensité totale) de la source et $h_k$ la hauteur du capteur au-dessus du sol ($h_k = 0$ pour les capteurs du cercle). Une source ponctuelle est le cas $f = M delta_a$.

La question de ce rapport : *la méthode du maximum de vraisemblance associée au critère BIC, qui donne nos meilleurs résultats pour des sources ponctuelles, peut-elle retrouver des sources à densité, et en particulier leur taille ?*

= Modèles de densité

== Densités radiales
Une densité quelconque n'est pas identifiable : pour toute fonction $psi$ régulière à support compact, la densité signée $(R^2 - abs(z)^2) Delta psi$ produit un signal nul sur le cercle [1]. On se restreint donc aux densités radiales autour d'un centre $a$ : $f(z) = g(norm(z - a))$, nulle hors du disque de rayon $rho$. Le tableau suivant donne les modèles usuels.

#figure(
  table(
    columns: 4, align: (left, left, center, left), stroke: 0.4pt + luma(150), inset: 6pt,
    table.header[*Modèle*][*Profil*][*Paramètres par source*][*Situation physique*],
    [Ponctuel], [$M delta_a$], [3 : $a$, $M$], [source compacte],
    [Disque uniforme], [$M \/ (pi rho^2)$ sur le disque], [4 : $a$, $M$, $rho$], [dépôt homogène à bord net],
    [Bêta], [$prop (1 - s^2 \/ rho^2)^beta$], [5 : $a$, $M$, $rho$, $beta$], [étalement plus ou moins concentré],
  ),
  caption: [Modèles radiaux. La famille Bêta contient le disque uniforme ($beta = 0$) et s'approche d'une gaussienne quand $beta$ grandit.],
)

== Signal d'un disque radial

#enonce[Lemme 1 (moyenne du noyau sur un cercle)][Pour $w in RR^2$ et $0 <= r < norm(w)$,
$ 1 / (2 pi) integral_0^(2 pi) (dif theta) / norm(w - r e^(i theta))^2 = 1 / (norm(w)^2 - r^2) . $]
#preuve[En complexe, $(norm(w)^2 - r^2) \/ abs(w - r e^(i theta))^2$ est le noyau de Poisson du disque de rayon $norm(w)$ évalué au point intérieur $r$ ; sa moyenne sur le cercle vaut 1.]

#enonce[Proposition 1 (disque radial)][Soit un capteur $s$ au sol ($h = 0$) situé hors du disque, $d^2 = norm(s - a)^2 > rho^2$. Pour le disque uniforme de centre $a$, de masse $M$ et de rayon $rho$,
$ Phi(s) = M / rho^2 ln d^2 / (d^2 - rho^2) , $ <eq:uniforme>
et pour le profil Bêta, $Phi(s) = M \/ d^2 thin attach(F, bl: 2, br: 1)(1, 1; beta + 2; rho^2 \/ d^2)$.]
#preuve[En coordonnées polaires autour de $a$, on intègre d'abord en angle avec le lemme 1 appliqué à $w = s - a$, ce qui donne $integral_0^rho (2 pi r g(r) dif r) \/ (d^2 - r^2)$. Pour le disque uniforme, $2 pi r g(r) = 2 M r \/ rho^2$ et l'intégrale vaut @eq:uniforme. Pour le profil Bêta, on pose $r^2 = rho^2 u$ et on reconnaît la représentation d'Euler de la fonction hypergéométrique.]

Le lemme 1 n'utilise que $norm(w) > r$ : *la proposition 1 vaut pour tout capteur au sol situé hors du disque*, pas seulement pour les capteurs du cercle. Pour des capteurs en hauteur ($h_k > 0$), il n'y a pas de forme aussi simple ; nous calculons alors @eq:densite par quadrature (Gauss-Legendre en rayon, 24 points, et 96 angles), qui coïncide avec @eq:uniforme à $7 dot 10^(-15)$ près au sol.

== Le disque vu de loin

#enonce[Proposition 2 (source ponctuelle apparente, [1])][Pour un disque radial de centre $a$, de masse $M$ et de rayon quadratique moyen $⟨s^2⟩$ ($rho^2 \/ 2$ pour le disque uniforme), vu depuis le cercle de capteurs, posons $kappa = ⟨s^2⟩ \/ (R^2 - norm(a - c)^2)$. Alors le disque produit le même signal que la source ponctuelle de masse $(1 + kappa) M$ placée en $c + (1 + kappa)(a - c)$, à $O(rho^4)$ près.]

Au premier ordre en $rho^2$, un rayon non nul se confond donc avec un léger déplacement de la source vers les capteurs et une légère augmentation de sa masse. Toute l'information propre au rayon est d'ordre $rho^4$.

= Maximum de vraisemblance et BIC pour des sources à densité

== Le critère ne change pas
Notons $theta$ l'ensemble des paramètres de toutes les sources et $Phi_theta (s_k)$ le signal prédit, calculé par la proposition 1 ou par quadrature. Le bruit étant gaussien, les sources les plus probables minimisent, exactement comme pour des sources ponctuelles,
$ chi^2(theta) = sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 . $
Pour le disque uniforme, avec $q = rho^2$, le gradient est explicite :
$ (partial Phi) / (partial d^2) = - M / (d^2 (d^2 - q)), quad (partial Phi) / (partial q) = 1 / q (M / (d^2 - q) - Phi) . $
Pour $q$ petit, on utilise plutôt le développement $Phi = M \/ d^2 sum_(n >= 0) (q \/ d^2)^n \/ (n + 1)$, qui donne $partial Phi \/ partial q -> M \/ (2 d^4)$ en $q = 0$.

== Le BIC choisit le nombre et la forme des sources
La dérivation du critère BIC (vraisemblance gaussienne, approximation de Laplace, $log abs(H) approx p log K$) ne suppose rien sur la forme des sources. Pour une configuration où la source $j$ a $p_j$ paramètres ($p_j = 3$ pour un point, 4 pour un disque uniforme, 5 pour un profil Bêta), le critère vaut
$ C = chi^2(hat(theta)) + (sum_j p_j) log K . $
On compare toutes les configurations envisagées (nombre de sources et forme de chacune) et on retient celle de plus petit $C$.

#enonce[Proposition 3 (règle de décision point / disque)][Toutes choses égales par ailleurs, remplacer une source ponctuelle par un disque uniforme fait baisser $C$ si et seulement si
$ Delta chi^2 = chi^2_"point" - chi^2_"disque" > log K , $
soit $4","16$ pour les 64 capteurs du cercle et $6","36$ pour le cercle complété d'une grille de 512 capteurs.]
#preuve[Le disque ajoute un paramètre, donc $log K$ à la pénalité ; il est retenu si la baisse de $chi^2$ la compense.]

== Que vaut $Delta chi^2$ ?
Près de la vraie configuration, le modèle est presque linéaire en ses paramètres, et $Delta chi^2$ suit approximativement une loi du $chi^2$ à un degré de liberté décentrée, de paramètre
$ lambda = min_(a', M') sum_(k=1)^K ((Phi_"disque" (s_k) - Phi_"point"(a', M')(s_k)) / sigma_k)^2 , $ <eq:lambda>
l'écart, en unités de bruit, entre le disque et la meilleure source ponctuelle qui l'imite. La probabilité de choisir le disque vaut alors $P(chi^2_1(lambda) > log K)$ ; pour un vrai point ($lambda = 0$), c'est le taux de fausse alarme, environ 4 % pour 64 capteurs.

#enonce[Remarque (le point $rho = 0$ est singulier)][D'après la proposition 2, en $rho = 0$ la direction « rayon » est contenue dans les directions « position » et « masse » : la jacobienne de $(a, M, rho^2) |-> Phi$ est de rang 3 et non 4, et la contrainte $rho^2 >= 0$ place le point au bord du domaine. Les hypothèses de l'approximation de Laplace (courbure non nulle dans chaque direction, point intérieur) ne sont donc pas satisfaites. Le BIC reste une règle de décision raisonnable, mais un test rigoureux « point contre disque » est le test du rapport de vraisemblance, dont la loi sous l'hypothèse « point » est le mélange $1/2 chi^2_0 + 1/2 chi^2_1$ (paramètre au bord, [2]).]

== Algorithme
+ *Sources ponctuelles.* On applique la méthode ponctuelle (glouton, maximum de vraisemblance, BIC) : elle donne le nombre de sources et leurs positions apparentes.
+ *Test de chaque source.* Pour chaque source, on ajuste un disque en partant de la source ponctuelle trouvée ($rho^2$ petit), en réajustant toutes les sources ensemble sous les contraintes $rho_j^2 >= 0$ et $rho_j < min_k norm(s_k - a_j)$.
+ *Décision.* On garde le disque si $Delta chi^2 > log K$ (proposition 3), et on recommence avec le profil Bêta si l'on veut tester un paramètre de forme de plus.
+ *Précision.* On calcule la borne de Cramér-Rao sur $rho$ à partir de la matrice de Fisher en $(a, M, rho)$, pour savoir si le rayon est mesurable avec le dispositif.

= Ce que voient les capteurs

== Scénario
Un disque uniforme de masse $M = 20$, centré à 3 m ou à 6 m du centre $c$ dans la direction (0,6 ; 0,8), avec la source centrale et un bruit relatif $sigma = 10^(-3)$. Deux dispositifs : le cercle de 64 capteurs du projet, et ce cercle complété d'une grille de $16 times 32$ capteurs dans le hangar, placés à $h = 0","5$ m de hauteur (ce qui évite qu'un capteur se trouve sur le disque). La source ponctuelle de comparaison utilise le même modèle de hauteur.

#figure(
  image("delta_chi2_disque.png", width: 88%),
  caption: [Écart attendu $lambda$ entre le disque et la meilleure source ponctuelle (@eq:lambda), selon le rayon. Traits pleins : cercle seul, qui croît comme $rho^8$ ; tirets : cercle et grille, qui croît comme $rho^4$. Lignes grises : seuils de décision $log K$.],
)

Sur le cercle, $lambda$ croît comme $rho^8$ : c'est le carré du résidu en $rho^4$ de la proposition 2. Avec la grille, des capteurs voient le disque de près, la proposition 2 ne s'applique plus, et $lambda$ ne croît que comme $rho^4$ à partir d'un niveau bien plus élevé.

#figure(
  table(
    columns: 7, align: center, stroke: 0.4pt + luma(150), inset: 5pt,
    table.header[*Dispositif*][*$abs(a - c)$*][*$rho$*][*$lambda$*][*Seuil*][*$P$(disque)*][*CRB sur $rho$*],
    table.cell(rowspan: 4)[cercle (64)], [3 m], [1 m], [$7 dot 10^(-10)$], [4,16], [4 %], [9 300 m],
    [3 m], [2 m], [$2 dot 10^(-7)$], [4,16], [4 %], [1 100 m],
    [6 m], [1 m], [$2 dot 10^(-7)$], [4,16], [4 %], [540 m],
    [6 m], [2 m], [$8 dot 10^(-5)$], [4,16], [4 %], [56 m],
    table.cell(rowspan: 4)[cercle + grille (576)], [3 m], [0,25 m], [7], [6,36], [57 %], [0,04 m],
    [3 m], [0,5 m], [160], [6,36], [100 %], [0,016 m],
    [6 m], [0,25 m], [310], [6,36], [100 %], [0,007 m],
    [6 m], [1 m], [28 000], [6,36], [100 %], [0,004 m],
  ),
  caption: [Prédictions. $P$(disque) : probabilité que le BIC retienne le disque, $P(chi^2_1(lambda) > log K)$ ; sur le cercle elle se réduit au taux de fausse alarme. CRB : borne de Cramér-Rao sur le rayon.],
)

== Vérification par simulation
Pour chaque cas, 20 tirages du bruit ; on ajuste une source ponctuelle puis un disque uniforme (moindres carrés pondérés, positions, masse et rayon libres), et on applique la règle de la proposition 3.

#figure(
  table(
    columns: 6, align: center, stroke: 0.4pt + luma(150), inset: 5pt,
    table.header[*Dispositif*][*$abs(a - c)$*][*$rho$ vrai*][*Disque retenu*][*$rho$ estimé (médiane)*][*Écart type de $hat(rho)$*],
    [cercle], [6 m], [1 m], [0 %], [0,26 m], [1,1 m],
    [cercle], [6 m], [2 m], [0 %], [0,29 m], [1,3 m],
    [cercle + grille], [3 m], [0,25 m], [75 %], [0,27 m], [0,03 m],
    [cercle + grille], [3 m], [0,5 m], [100 %], [0,50 m], [0,013 m],
    [cercle + grille], [6 m], [1 m], [100 %], [1,00 m], [0,003 m],
  ),
  caption: [Simulation, 20 tirages par cas. Sur le cercle, le rayon estimé est sans rapport avec le vrai ; avec la grille, il est retrouvé à la précision prévue par la borne de Cramér-Rao.],
)

Les simulations confirment les prédictions. Sur le cercle, le BIC ne retient jamais le disque, même de 2 m de rayon, et le rayon ajusté ne contient aucune information. Avec la grille, le disque est reconnu dès 0,5 m de rayon, et l'écart type de $hat(rho)$ est de l'ordre de la borne de Cramér-Rao (0,013 m contre 0,016 m ; 0,003 m contre 0,004 m).

= Conclusion

#figure(
  table(
    columns: 3, align: (left, left, left), stroke: 0.4pt + luma(150), inset: 6pt,
    table.header[*Dispositif*][*Ce que la méthode retrouve*][*Ce qu'il faut faire*],
    [Cercle de capteurs], [la source ponctuelle apparente de chaque dépôt ; ni le rayon ni le profil], [garder la méthode ponctuelle et lire sa sortie comme une source apparente (proposition 2)],
    [Capteurs dans le hangar], [la position, la masse et le rayon de chaque disque, au centimètre près], [utiliser le modèle disque et laisser le BIC choisir entre point et disque],
  ),
  caption: [Bilan.],
)

+ *La généralisation est directe.* Le maximum de vraisemblance n'exige qu'un modèle direct ; la proposition 1 le fournit en forme fermée pour les disques radiaux, et le BIC choisit la forme de chaque source avec le même seuil $log K$ par paramètre.
+ *Le critère décide de lui-même ce qui est mesurable.* Avec le cercle, il refuse le disque, car le rayon n'agit sur le signal qu'à l'ordre $rho^4$ ; avec des capteurs proches, il le retient. On n'a aucun seuil à régler pour cela.
+ *Le rayon d'un dépôt n'est accessible qu'avec des capteurs proches des sources*, comme le nombre de sources séparables. C'est un argument de plus pour placer des capteurs dans le hangar, ou pour utiliser un capteur mobile.
+ *Limites.* Les profils non radiaux ne sont pas identifiables sans hypothèse supplémentaire ; deux dépôts alignés avec le centre et qui se recouvrent vus du cercle peuvent être confondus ; et le test « point contre disque » demande, pour être exact, la loi de mélange de la remarque ci-dessus plutôt que le seuil du BIC.

#v(0.8em)
#text(size: 9.5pt)[
*Références.*
#set enum(numbering: "[1]")
+ Sources surfaciques en disque : modèles de densité, signal, identifiabilité. Document de travail de l'équipe, novembre 2026.
+ S. G. Self, K.-Y. Liang. Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard conditions. _Journal of the American Statistical Association_, 82(398):605–610, 1987.
+ G. Schwarz. Estimating the dimension of a model. _The Annals of Statistics_, 6(2):461–464, 1978.

*Reproduire.* `python calculs_disque.py` (tableau des prédictions), `python montecarlo_disque.py` (simulations), `python figure_disque.py` (figure).
]
