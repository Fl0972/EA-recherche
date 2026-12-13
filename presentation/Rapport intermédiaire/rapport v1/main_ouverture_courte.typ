#import "template.typ": *

#show: rapport.with(
  titre: "Localiser des sources faibles à côté d'une source intense",
  sous-titre: "Un problème inverse de localisation de sources radioactives. Rapport intermédiaire",
  auteurs: ("Florian Guillaumey", "Solal Benhaim", "Cyril Flury-Hérard"),
  date: "",                   // pas de date sur la page de titre
  titre-court: "Localisation de sources radioactives", // titre affiché dans l'en-tête de chaque page
  sommaire: true,
)

// Mise en page : figures et tableaux flottants (en haut ou en bas de page), pour éviter les blancs
#set figure(placement: auto, scope: "column")


= Introduction

La localisation de sources radioactives à partir de mesures à distance est un problème aux applications très concrètes : en médecine, elle permet par exemple de détecter des cancers à partir de traceurs radioactifs ; dans le nucléaire, elle sert à l'assainissement et au démantèlement des installations. C'est le cas de ce projet, proposé par un industriel du nucléaire : localiser des sources de plutonium dans un hangar. Une contrainte particulière rend ce problème unique : une source massive et connue est placée au centre du hangar, et son rayonnement domine celui de toutes les autres sources.

Nous considérons $N$ sources ponctuelles inconnues, de positions $z_1, dots, z_N$ et d'intensités $I_1, dots, I_N > 0$, observées par $K$ capteurs placés en $s_1, dots, s_K$. Le capteur $k$ mesure
$ y_k = sum_(i=1)^N I_i / norm(s_k - z_i)^2 + I_c / norm(s_k - c)^2 + epsilon_k , $
où le second terme est la contribution de la source centrale, d'intensité $I_c$ et de position $c$ connues, et $epsilon_k$ un bruit de mesure. Il s'agit d'estimer conjointement le nombre de sources $N$, leurs positions et leurs intensités à partir des mesures $y_1, dots, y_K$ : c'est un problème inverse.

Ce problème présente des difficultés à la fois théoriques et pratiques. Sur le plan théorique, l'existence et l'unicité de la solution ne vont pas de soi, et une méthode de reconstruction doit s'accompagner de garanties de succès et d'une analyse de sa précision. Nous montrons en @annexe-theorie que la solution est unique, mais qu'elle peut ne pas exister et qu'elle ne dépend pas continûment des mesures : le problème est mal posé au sens d'Hadamard. Il redevient bien posé, au sens de Tikhonov, si l'on restreint la recherche à un ensemble compact de configurations. Sur le plan pratique, le problème est mal conditionné : de faibles perturbations des mesures peuvent entraîner de fortes erreurs sur les sources. Le bruit est en outre dominé par la source centrale : son signal peut être retranché puisqu'il est connu, mais pas les fluctuations qu'il induit, si bien que le rapport signal sur bruit des sources recherchées est faible.

De plus contrairement aux travaux sur des sources d'intensité sinusoïdale, où la dimension temporelle rend le problème bien posé, notre signal est constant : toute l'information vient de la répartition spatiale des capteurs. Pour finir la décroissance en $1\/r^2$ rend le modèle non linéaire et très lisse vu de loin, ce qui rend difficile la séparation de sources proches. Nous abordons ce problème avec trois familles de méthodes : algébriques (Prony), parcimonieuses (BLASSO) et statistiques (vraisemblance).

Après l'état de l'art, nous présentons la méthode de l'industriel et nos trois méthodes de reconstruction, puis nous les comparons sur des simulations reproduisant le dispositif du projet. Nous terminons par des pistes d'amélioration pour la seconde moitié du projet.
#pagebreak()


= État de l'art

Retrouver des sources à partir de mesures faites à distance est un problème classique. Nous présentons les trois familles d'approches dont viennent nos méthodes, puis ce qui reste ouvert.

== Localiser des sources radioactives

*La tomographie par émission.* En imagerie médicale, on reconstruit la répartition d'un produit radioactif à partir de comptages de particules, en cherchant l'intensité de chaque case d'un découpage de l'espace @shepp1982. Le principe est le nôtre, dans un cadre plus favorable : des détecteurs très nombreux entourent le patient, et aucune source ne domine. Avec nos quelques dizaines de capteurs, un découpage fin du hangar donnerait plus de cases que de mesures, et plusieurs images expliqueraient les mêmes données : il faudrait plus de capteurs, ou supposer, comme nos méthodes, que les sources sont peu nombreuses.

*Le démantèlement de Fukushima Daiichi.* Il faut y localiser des débris de combustible qui émettent des neutrons. Sugaya et al. @sugaya2017 simulent le trajet des neutrons à travers un mur de béton pour calculer la réponse des détecteurs, mais supposent connue la position des sources et n'en cherchent que l'intensité. Dumazert et al. @dumazert2020 déplacent un petit détecteur sous l'eau, juste au-dessus des débris, et retrouvent l'activité de cases de 5 cm, d'autant plus finement que le comptage est long ; leur détecteur passe tout près de sources de même intensité. Dans ces deux travaux, les positions possibles sont fixées à l'avance et le problème est linéaire ; nous cherchons au contraire les positions elles-mêmes, et leur nombre.

*Les approches par sources ponctuelles.* Avec peu de sources, on cherche directement leurs positions et leurs intensités. Hellfeld et al. @hellfeld2019 ajoutent les sources une à une, tant que chacune explique nettement mieux les mesures : c'est le principe de ML + BIC. Mais leur détecteur se déplace et peut s'approcher des sources, alors que nos capteurs sont fixes et que la source centrale bruite toutes les mesures.

== Lire les sources dans les mesures : la méthode de Prony

Avec des capteurs sur un cercle, chaque source laisse une signature simple dans la série de Fourier des mesures, et un calcul algébrique donne le nombre de sources, leurs positions et leurs intensités : c'est la méthode de Prony @prony1795. Conçue pour des signaux mesurés à intervalles réguliers, comme en analyse spectrale, elle ne s'applique chez nous que grâce au cercle et au modèle en $1 \/ r^2$. Exacte sans bruit et instantanée, elle est très sensible au bruit, et ses variantes plus robustes, comme la méthode du faisceau de matrices, exigent elles aussi un cercle régulier. Ces travaux n'envisagent pas de source dominante : notre source centrale ne marque que le premier coefficient, mais son bruit les touche tous.

== Chercher peu de sources : la super-résolution

On peut aussi chercher, parmi les répartitions de sources compatibles avec les mesures, celle de plus petite intensité totale. Ce problème, appelé BLASSO, est convexe, donc sans faux minimum, et le nombre de sources en découle. Les vraies sources sont retrouvées si elles sont assez éloignées les unes des autres et assez intenses devant le bruit @duval2015. Mais ces garanties portent sur des mesures de Fourier, le plus souvent en dimension un, et ignorent l'écart d'intensité entre les sources, notre principale difficulté. L'algorithme de Frank–Wolfe glissant @denoyelle2020 résout ce problème pour toute disposition de capteurs et toute loi de mesure : c'est notre deuxième méthode.

== Le point de vue statistique

Si l'on connaît la loi du bruit, la meilleure estimation rend les mesures observées les plus probables : c'est le maximum de vraisemblance. Le critère BIC @schwarz1978 choisit le nombre de sources en faisant payer chaque source ajoutée ; il suppose chaque source bien visible dans les mesures, et devient fragile pour une source faible cachée par la source centrale. Enfin, la borne de Cramér–Rao donne la meilleure précision atteignable : elle sert de référence pour juger nos résultats.

== Ce qui reste ouvert

Nos trois méthodes viennent de ces trois familles : Prony des méthodes algébriques, le Frank–Wolfe de la super-résolution, ML + BIC de l'approche statistique. Mais aucun des travaux que nous avons lus ne traite notre difficulté principale : retrouver des sources faibles à côté d'une source centrale très intense.

On la retrouve en astronomie, pour apercevoir une planète tout près de son étoile, avec trois enseignements. D'abord, pour des capteurs qui comptent des particules, le bruit de la source forte croît comme la racine de son intensité : il fixe la plus petite source détectable @currie1968, qui diminue quand on mesure plus longtemps. Ensuite, la source forte n'est jamais connue parfaitement : une erreur d'un pourcent sur son intensité laisse un résidu aussi grand qu'une source cent fois plus faible, et il vaut mieux la réestimer avec les autres que la soustraire telle quelle. Enfin, la difficulté est la plus grande près de la source forte, là où les signaux se confondent.

#pagebreak()


= Méthodes implémentées

== Cadre <sec:cadre>

*Dispositif.* Le hangar est modélisé par le domaine plan $D = [0, 10] times [0, 20]$. Il contient un nombre inconnu $N$ de sources ponctuelles de plutonium ; la source $i$ est caractérisée par sa position $z_i in D$ et son intensité $I_i > 0$, et on regroupe ces $3N$ inconnues dans $theta = (z_1, I_1, dots, z_N, I_N)$. Une source supplémentaire, connue et très intense, occupe le centre $c = (5, 10)$ du hangar : dans le cadre du projet, elle est 100 fois plus intense qu'une source recherchée moyenne, $I_c = 100 S \/ N$, où $S = 100$ est l'intensité totale des sources recherchées. Les mesures sont fournies par $K = 64$ capteurs $s_1, dots, s_K$ régulièrement répartis sur le cercle de centre $c$ et de rayon $R = sqrt(125) approx 11","2$, qui passe par les coins de $D$. Nous étudions aussi une seconde disposition, où ce cercle est complété par une grille de capteurs à l'intérieur du hangar (576 capteurs au total).

*Modèle de mesure.* Le signal reçu d'une source décroît comme l'inverse du carré de la distance : une source d'intensité unité placée en $z$ produit au point $s$ le signal
$ phi(s, z) = 1 / norm(s - z)^2 . $
Les contributions s'additionnent : une fois retirée la contribution connue de la source centrale, le capteur $k$ mesure en l'absence de bruit
$ Phi_theta (s_k) = sum_(i=1)^N I_i thin phi(s_k, z_i) . $ <eq:modele>

*Bruit.* Un capteur compte les désintégrations qu'il reçoit : son nombre de coups $n_k$ suit une loi de Poisson de moyenne $a Phi_k$, où $Phi_k$ est le signal total reçu, *source centrale comprise*, et $a$ l'exposition (temps de mesure fois rendement du détecteur). Il lit $y_k^"brut" = n_k \/ a$, de moyenne $Phi_k$ et de variance $Phi_k \/ a$. Avec des centaines de milliers de coups, cette loi est très proche d'une gaussienne :
$ y_k^"brut" approx Phi_k + sqrt(Phi_k \/ a) thin epsilon_k , $ <eq:bruit>
où les $epsilon_k$ sont des variables gaussiennes centrées réduites indépendantes : *le bruit croît comme la racine du signal reçu*. On retire de la mesure le signal connu de la source centrale, $y_k = y_k^"brut" - I_c thin phi(s_k, c)$, mais pas son bruit : la mesure exploitée $y_k$ ne contient que le signal des sources cherchées, avec un bruit dominé par la source centrale. L'écart type de ce bruit s'estime à partir de la seule mesure du capteur, sans connaître les sources : $sigma_k = sqrt(y_k^"brut" \/ a)$. Ce sont ces $sigma_k$ que nos méthodes utilisent. Seul le bruit de comptage est modélisé ; les autres erreurs d'un capteur réel sont discutées en ouverture.

*Niveau de bruit.* On règle l'exposition par le *niveau de bruit* $sigma$, bruit relatif d'un capteur du cercle : $a = 1 \/ (sigma^2 Y_"ref")$, où $Y_"ref" = 50 S \/ R^2$ est le signal sur le cercle d'une source centrale de référence $I_c = 50 S$. Nous prenons $sigma = 1","6 dot 10^(-3)$ : un capteur du cercle compte alors environ $4 dot 10^5$ coups venant de la source centrale. Diviser $sigma$ par 10 revient à mesurer 100 fois plus longtemps.

*Où est le bruit ?* La mesure brute étant dominée par la source centrale, $sigma_k approx sqrt(I_c \/ a) \/ norm(s_k - c)$ : le bruit est concentré près du centre du hangar (@fig:bruit-carte a). Une source d'intensité $I$ en $z$ a donc sur le capteur $k$ le rapport signal sur bruit
$ "RSB"_k approx I sqrt(a / I_c) dot norm(s_k - c) / norm(s_k - z)^2 . $
Le bruit ne croît que comme la racine de la source centrale, et un capteur est d'autant plus utile qu'il est loin du centre et près de la source cherchée. Sur un capteur du cercle aussi éloigné de la source que du centre, le RSB vaut environ 9 pour une source seule ($I = S$) et 4 pour une source d'intensité moyenne parmi quatre ($I = S \/ 4$), qui émerge à peine du bruit.

#figure(
  image("images/fig_bruit_carte.png", width: 100%),
  caption: [Où est le bruit, dans le cadre du projet ($sigma = 1","6 dot 10^(-3)$, $I_c = 50 S$). (a) Écart type du bruit de chaque capteur (cercle et grille), dû à la source centrale (étoile). (b, c) Précision atteignable sur la position d'une source d'intensité 25 placée en chaque point du hangar (borne de Cramér–Rao, en unités du hangar ; elle est divisée par 4 pour une source d'intensité 100), avec le cercle seul puis le cercle + la grille. Aucune méthode n'intervient : c'est ce que permettent les mesures. Courbes : précision de 0,01 et 0,1.],
) <fig:bruit-carte>

La @fig:bruit-carte b, c montre ce que ce bruit permet au mieux, quelle que soit la méthode. Avec le cercle seul, la précision se dégrade vers le centre, là où la source est loin de tous les capteurs et noyée dans le bruit de la source centrale. Avec la grille, un capteur est toujours proche de la source : la précision atteint le millième presque partout, sauf tout près de la source centrale.

*Problème inverse.* Il s'agit d'estimer $N$ et $theta$ à partir des seules mesures $y_1, dots, y_K$. Pour un nombre de sources fixé, on cherche les sources qui expliquent le mieux les mesures :
$ hat(theta) = op("arg min")_(theta) thin sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 quad "sous les contraintes" z_i in D, thin I_i >= 0 . $ <eq:probleme>
Chaque écart est divisé par $sigma_k$ : il est compté en nombre d'écarts types, et chaque capteur pèse selon sa fiabilité. Un écart de 10 coups compte peu sur un capteur qui en reçoit un million, beaucoup sur un capteur qui en reçoit cent. Toutes nos méthodes n'utilisent pas cette pondération (@tab:bruit-methodes), et c'est ce qui les distingue le plus dans les résultats.

#[
#set text(size: 9pt)
#figure(
  table(
    columns: (auto, 1fr, 1fr),
    align: (left, left, left),
    stroke: none, inset: 4pt,
    table.hline(),
    table.header([*Méthode*], [*Pondère les capteurs par $1 \/ sigma_k$*], [*Utilise $sigma_k$ pour choisir $N$*]),
    table.hline(stroke: 0.5pt),
    [Descente, Gauss–Newton], [non : écart non pondéré], [non : $N$ est donné],
    [Prony], [non : tous les capteurs du cercle comptent autant], [oui : seuil fixé par le bruit simulé des capteurs],
    [Frank–Wolfe], [oui], [oui : pénalité $lambda$ réglée sur les mesures pondérées],
    [ML + BIC], [oui], [oui : critère BIC en unités de bruit],
    table.hline(),
  ),
  caption: [Comment chaque méthode utilise l'écart type $sigma_k$ du bruit de chaque capteur.],
) <tab:bruit-methodes>
]

Trois difficultés distinguent ce problème d'un simple ajustement de courbe. Le nombre de sources est inconnu, et le critère @eq:probleme décroît toujours quand on en ajoute : il faut un critère supplémentaire pour le choisir. Le modèle @eq:modele est non linéaire en les positions, si bien que le critère a en général plusieurs minima locaux. Enfin, le signal en $1 \/ r^2$ varie lentement vu du cercle : deux sources proches produisent des mesures presque identiques, et le bruit empêche vite de les séparer.

== Descente de gradient et Gauss–Newton

*Idée.* L'industriel cherche le minimum par la méthode la plus classique, une descente de gradient, sur l'écart quadratique non pondéré, où tous les capteurs comptent autant :
$ L(theta) = 1/2 sum_(k=1)^K (Phi_theta (s_k) - y_k)^2 . $ <eq:perte-industriel>

*Algorithme.* La descente reçoit $N$ et l'intensité totale $S$. On part de $N$ positions tirées uniformément dans $D$ et d'intensités toutes égales à $S \/ N$ ; positions et intensités sont normalisées (par la taille du hangar et par $S$) pour qu'un même pas ait du sens pour les deux. À chaque pas, on se déplace dans la direction opposée au gradient, calculé à la main à partir de @eq:modele, avec un pas choisi par retour en arrière (règle d'Armijo), puis on ramène les positions dans $D$ et les intensités négatives à 0. On s'arrête quand le gradient devient négligeable, ou après 20 000 itérations. La méthode converge vers un minimum *local*.

*Gauss–Newton.* Pour savoir si un échec vient de l'algorithme ou du critère, nous comparons la descente à Gauss–Newton : même critère @eq:perte-industriel, même point de départ, même $N$, mais chaque pas est corrigé par la courbure du critère (@sec:sans-bruit).

*Limitations.*
- *Le nombre de sources doit être connu à l'avance.*
- *Minimum local seulement* : le critère n'est pas convexe en les positions, et le résultat dépend du point de départ.
- *Mauvais conditionnement* : une source $x$ fois plus faible que les autres rend le critère environ $x^2$ fois plus plat dans sa direction, et la descente y avance très lentement (@sec:sans-bruit).
- *Sources éteintes* : si une intensité tombe à 0, le gradient par rapport à sa position s'annule, et la source ne bouge plus.

Nous présentons maintenant des méthodes qui estiment aussi le nombre de sources.

== Méthode de Prony

*Idée.* Quand les capteurs sont régulièrement répartis sur un cercle, on peut décomposer les mesures en série de Fourier selon l'angle du capteur. Chaque source y laisse une suite géométrique, dont la raison donne la position et le premier terme l'intensité. Retrouver les sources revient à démêler $N$ suites géométriques mélangées, un problème algébrique classique que résout la méthode de Prony @prony1795.

*Les suites géométriques.* On place le centre du cercle à l'origine du plan complexe : les capteurs sont en $s_k = R e^(i t_k)$, $t_k = 2 pi k \/ K$, et les sources en $z_i$, de module $rho_i < R$. Les coefficients de Fourier des mesures, $c_n = 1/K sum_k y_k e^(-i n t_k)$, valent (@annexe-prony)
$ c_n = sum_(i=1)^N w_i u_i^n, quad u_i = overline(z_i) / R quad ("position"), quad w_i = I_i / (R^2 - rho_i^2) quad ("intensité") . $
Comme $abs(u_i) = rho_i \/ R < 1$, la suite d'une source s'éteint d'autant plus vite que la source est proche du centre.

*Algorithme.* À partir des mesures $y_1, dots, y_K$ :
+ *Coefficients.* Calculer $c_0, dots, c_(2M-1)$ par transformée de Fourier discrète, avec $M >= N$.
+ *Nombre de sources.* Sans bruit, la matrice de Hankel $H = [c_(m+k)]_(0 <= m, k < M)$ a exactement $N$ valeurs singulières non nulles. Avec du bruit, on ne garde que celles qui dépassent ce que le bruit seul produit : on simule le bruit des capteurs (écarts types $sigma_k$), et le seuil est le quantile à 99 % de la plus grande valeur singulière de sa matrice de Hankel. Par l'inégalité de Weyl, le bruit ne crée alors une fausse source qu'une fois sur cent. Sans bruit, le seuil est $10^(-12)$ fois la plus grande valeur singulière.
+ *Positions.* Les $u_i$ sont les racines du polynôme $p(x) = product_i (x - u_i) = x^N + sum_(k < N) a_k x^k$, dont les coefficients vérifient $c_(m+N) + sum_(k < N) a_k c_(m+k) = 0$ pour tout $m$ : on les obtient par moindres carrés, puis $z_i = R thin overline(u_i)$.
+ *Intensités.* Les $w_i$ résolvent par moindres carrés $c_n = sum_i w_i u_i^n$, puis $I_i = w_i (R^2 - rho_i^2)$.

*Garantie.* Si les $c_n$ sont exacts, la reconstruction est exacte (nombre, positions et intensités) dès $K >= 4N - 1$ capteurs équirépartis : c'est le théorème d'unicité de l'@annexe-theorie. Avec un nombre fini de capteurs, chaque $c_n$ calculé contient aussi une part des coefficients d'ordre élevé (repliement), mais la méthode reste exacte sans bruit en pratique (@sec:sans-bruit). Le calcul est direct, sans itération : quelques centièmes de seconde.

*Limitations.*
- *Géométrie imposée* : il faut des capteurs régulièrement répartis sur un cercle et une mesure en $1 \/ r^2$. Avec d'autres capteurs ou une physique plus réaliste, la méthode ne s'applique plus, et elle ne peut pas profiter de capteurs supplémentaires.
- *Très sensible au bruit* : l'information sur une source décroît comme $(rho_i \/ R)^n$, alors que le bruit de la source centrale touche tous les coefficients. Une source faible, proche du centre ou d'une autre source, a une petite valeur singulière : elle passe sous le seuil et est perdue, quel que soit le réglage.

Instantanée mais fragile, la méthode de Prony peut surtout servir de point de départ à des méthodes plus précises.

== Frank–Wolfe / BLASSO

*Idée.* Au lieu de chercher $N$ et les positions minimisant @eq:probleme, problème non convexe, on cherche une distribution de sources $mu = sum_i I_i thin delta_(z_i)$ qui minimise un critère *convexe* :
$ min_(mu >= 0) thin 1/2 sum_(k=1)^K ((y_k - sum_i I_i thin phi(s_k, z_i)) / sigma_k)^2 + lambda sum_i I_i . $ <eq:blasso>
$lambda$ est le « prix » d'une unité d'intensité : une source n'est gardée que si elle explique assez de signal pour le payer, et $N$ découle de la minimisation. On la résout par une variante de l'algorithme de Frank–Wolfe @denoyelle2020.

*Algorithme.* Soit $eta(z)$ la ressemblance, divisée par $lambda$, entre le résidu et le signal d'une source placée en $z$ (mesures et signal divisés par $sigma_k$). Ajouter une petite source $epsilon$ en $z$ change le critère de $epsilon lambda (1 - eta(z))$. On part de zéro source et on répète :
+ *Où ajouter ?* On cherche le maximum $z^star$ de $eta$ (grille fine du domaine, puis affinage) : c'est là qu'un ajout fait le plus baisser le critère.
+ *Faut-il ajouter ?* Si $eta(z^star) <= 1$, plus aucun ajout ne fait baisser le critère : comme il est convexe, on est au minimum global, et $N$ est le nombre de sources placées.
+ *Ajouter et glisser.* Sinon, on place une source en $z^star$ et on recalcule les intensités, problème convexe à positions fixées ; puis on ajuste ensemble positions et intensités par descente de gradient, correction locale à partir d'un bon point.
+ *Nettoyer.* On supprime les sources d'intensité nulle, on fusionne celles qui se superposent, et on revient en 1.
À la fin, on recalcule les intensités sans pénalité (débiaisage), car $lambda$ les a tirées vers le bas.

*Réglages.* Nous prenons $lambda = 1","5 sqrt(K)$ : une source n'est ajoutée que si elle explique plus de signal que le bruit seul n'en produit. Nous remplaçons aussi $phi(z)$ par $phi(z) \/ norm(phi(z))$ dans $eta$ : sinon les positions proches des capteurs l'emportent toujours : aux coins du hangar, qui sont sur le cercle, $norm(phi(z))$ est environ 200 fois plus grand qu'au centre (64 capteurs), si bien que $eta > 1$ y est atteint au moindre résidu et que des sources parasites apparaissent aux coins.

*Garantie* (Duval et Peyré @duval2015). Succès exact si les $3N$ colonnes $phi(z_i), partial_x phi(z_i), partial_y phi(z_i)$ sont indépendantes (il faut $K >= 3N$) et si le _pré-certificat_ $eta_V$ reste strictement sous 1 hors des sources. $eta_V (z) = sum_k p_k thin phi(s_k, z)$ est la fonction de cette forme, de plus petite norme $norm(p)$, qui vaut 1 en chaque source avec un gradient nul : c'est le $eta$ vers lequel tend l'algorithme quand le bruit et $lambda$ tendent vers 0.

*Limitations.* Le résultat dépend de $lambda$ : trop petit, des sources parasites apparaissent près des vraies, comme sans bruit où $lambda$ est presque nul (@sec:sans-bruit) ; trop grand, les sources faibles sont perdues.

== ML + BIC

*Idée.* On sépare les deux questions que le Frank–Wolfe mélange dans $lambda$ : où sont les sources (maximum de vraisemblance, sans pénalité) et combien il y en a (critère BIC @schwarz1978, sans paramètre à régler).

*Maximum de vraisemblance.* D'après le modèle de bruit, $y_k tilde cal(N)(Phi_theta (s_k), sigma_k^2)$, indépendamment pour chaque capteur. La vraisemblance vaut donc $p(y | theta) prop e^(-chi^2(theta) \/ 2)$, où $chi^2(theta)$ est le critère de @eq:probleme : maximiser la vraisemblance revient exactement à résoudre @eq:probleme.

*Le BIC.* Pour choisir $N$, on compare les probabilités des mesures s'il y a $N$ sources, toutes configurations confondues, $p(y | N) = integral p(y | theta) thin pi(theta) dif theta$, avec un a priori $pi(theta)$. Une approximation de cette intégrale autour du minimum $hat(theta)_N$ (@annexe-bic) donne le critère
$ C(N) = chi^2(hat(theta)_N) + 3N log K . $
Chaque source coûte $3 log K approx 12","5$ pour $K = 64$ (cercle seul) et $3 log 576 approx 19$ avec la grille : elle n'est gardée que si elle fait baisser $chi^2$ d'au moins cette valeur.

*Lien avec Cramér–Rao.* La matrice $H = J^top J$, où $J$ contient les dérivées du modèle divisées par $sigma_k$, est la matrice de Fisher du problème. Près de la vérité, l'erreur de $hat(theta)$ a pour covariance $H^(-1)$, la borne de Cramér–Rao : aucun estimateur sans biais ne fait mieux (@fig:bruit-carte b, c).

*Algorithme (glouton).* On ajoute les sources une à une, là où le résidu ressemble le plus à la signature $phi(s_k, z)$, puis on réajuste tout $theta$ en résolvant @eq:probleme. On s'arrête quand $C(N)$ remonte, puis on retire les sources dont la suppression fait baisser $C$.

*Limitations.* L'ajustement de @eq:probleme n'est pas convexe : la méthode repose sur une bonne initialisation et peut s'arrêter dans un minimum local. Elle suppose connu le bruit $sigma_k$ de chaque capteur, et c'est la plus lente de nos trois méthodes, car chaque nombre de sources testé demande une optimisation complète.

Nous avons maintenant cinq méthodes à comparer. Il faut pour cela mesurer l'écart entre une reconstruction et les vraies sources.


== Évaluer une reconstruction <sec:mesure>

*Idée de départ.* Pour comparer les méthodes, il faut mesurer l'écart entre la reconstruction et les vraies sources en des termes utiles à l'opérateur : le plutonium manqué et les zones nettoyées pour rien. Les mesures de recouvrement classiques (indices de Dice, de Jaccard) ne distinguent plus, au-delà d'un certain seuil, des erreurs de tailles différentes. Nous utilisons donc une mesure continue.

*Transport optimal non équilibré.* On représente les vraies sources et la reconstruction par deux mesures discrètes, $mu = sum_(k=1)^N I_k delta_(z_k)$ et $hat(mu) = sum_(j=1)^(hat(N)) hat(I)_j delta_(hat(z)_j)$, avec éventuellement $hat(N) != N$, et l'on pose
$ E_R (mu, hat(mu)) = min_(gamma >= 0) underbrace(sum_(k, j) gamma_(k j) abs(z_k - hat(z)_j), "déplacement") + R underbrace((sum_k I_k - sum_(k, j) gamma_(k j)), "plutonium manqué") + R underbrace((sum_j hat(I)_j - sum_(k, j) gamma_(k j)), "nettoyage inutile") $ <eq:transport>
sous les contraintes $sum_j gamma_(k j) <= I_k$ et $sum_k gamma_(k j) <= hat(I)_j$. Le plan $gamma$ apparie l'intensité vraie et l'intensité estimée : déplacer une unité coûte la distance parcourue, la créer ou la détruire coûte $R$, si bien que deux sources ne sont appariées qu'à moins de $2R$. $E_R$ est la norme de Kantorovich–Rubinstein de $mu - hat(mu)$ @lellmann2014 (@annexe-transport). Continue en position et en intensité, elle pèse chaque erreur par l'intensité concernée, et se calcule exactement par un petit programme linéaire.

#figure(
  image("images/fig_lecture_score.png", width: 100%),
  caption: [Intuition et lecture du score de transport ($R = 0","5$) sur trois reconstructions de sources dans le hangar. Score = manqué + en trop + déplacement, termes de @eq:transport normalisés.],
) <fig:lecture-score>

*Lecture du score.* On rapporte le score $E_R \/ (R sum_k I_k)$ : 0 pour une reconstruction parfaite, 1 si l'on n'annonce rien (@fig:lecture-score). *Au-delà de 1, la reconstruction est pire que de ne rien annoncer* : l'intensité placée à plus de $2R$ de sa vraie position est comptée deux fois, comme plutonium manqué et comme nettoyage inutile. Les trois termes de @eq:transport, normalisés de la même façon, donnent le *plutonium manqué*, l'*intensité en trop* et le *déplacement*. Les sources estimées à moins de 0,1 l'une de l'autre sont regroupées en une seule.

*Pistes écartées.* Le taux de détection (part des sources retrouvées à moins de 0,1) ignore les fausses sources et l'erreur sous le seuil. Les mesures qui apparient les sources une à une, comme OSPA et ses variantes, comptent une source manquée sans égard à son intensité et sont discontinues.

= Résultats <sec:resultats>
// Figures : images/fig_sans_bruit, fig_cadre, fig_robustesse (python figures_resultats_comptage.py).
// Sources : resultats/sources/une_source_comptage.jsonl (I_c = 100 S), deux_sources_bruit.jsonl,
// quatre_sources_comptage.jsonl (I_c = 25 S) ; calculs : resultats/calculs_poisson.sh et
// resultats/calculs_resultats_comptage.sh.

#block(fill: luma(248), stroke: 0.4pt + luma(200), inset: 10pt, radius: 4pt, width: 100%)[
  *Protocole commun.*
  - *Deux cas.* « 2 sources » : la source centrale et une source cherchée d'intensité $I = S$, avec $I_c = 100 S$. « 5 sources » : la source centrale et quatre sources cherchées, d'intensités tirées au hasard de somme $S$, avec $I_c = 25 S$. Dans les deux cas, la source centrale est 100 fois plus intense qu'une source cherchée moyenne. Elle est connue et retirée des mesures, et n'agit que par son bruit : le score ne porte que sur les sources cherchées.
  - *Cadre du projet.* Bruit de comptage de niveau $sigma = 1","6 dot 10^(-3)$ (@eq:bruit). Les positions des sources cherchées sont tirées au hasard dans le hangar.
  - *100 tirages par cas*, identiques pour toutes les méthodes. Les figures donnent les intervalles de confiance à 95 %.
  - La descente et Gauss–Newton reçoivent le vrai nombre de sources ; ML + BIC, le Frank–Wolfe et Prony l'estiment. Prony n'utilise que les capteurs du cercle.
  - Les reconstructions sont évaluées par le score de transport (@sec:mesure, $R = 0","5$) : 0 pour une reconstruction parfaite, 1 si l'on n'annonce rien.
  - Calculs sur un processeur Intel Core i5-10210U (4 cœurs).
]

== Sans bruit : ce que chaque méthode sait faire <sec:sans-bruit>

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *À retenir.*
  + *ML + BIC et Prony sont exacts*, à deux comme à cinq sources.
  + *La descente est inexacte même sur le cercle*, à cause du conditionnement. *Avec la grille, la descente et Gauss–Newton échouent*, par un défaut de leur critère.
  + *Le Frank–Wolfe annonce trop de sources à cinq sources* : sans bruit, sa pénalité est presque nulle.
]

On retire d'abord le bruit, pour voir ce que chaque méthode peut faire dans le meilleur des cas (@fig:sans-bruit). Une méthode qui échoue ici échouera aussi avec du bruit.

#figure(
  image("images/fig_sans_bruit.png", width: 100%),
  caption: [Sans bruit : score de transport moyen ($R = 0","5$ ; 0 : parfait, 1 : rien annoncé), 100 tirages, intervalle de confiance à 95 %. (a) 2 sources, (b) 5 sources. Plein : cercle seul ; hachuré : cercle + grille. Prony n'utilise que le cercle.],
) <fig:sans-bruit>

*La descente échoue par conditionnement.* Soit $J$ la jacobienne des mesures par rapport aux paramètres (positions et intensités). Les valeurs propres de $J^top J$ donnent la courbure du critère dans chaque direction, et le conditionnement est leur rapport $kappa = lambda_max \/ lambda_min$. La descente avance selon le gradient $J^top r$ : quand $kappa$ est grand, elle zigzague pendant de l'ordre de $kappa$ itérations. Or $kappa$ explose avec le nombre de sources : une source faible, ou proche d'une autre, rend le critère presque plat dans sa direction. Dans les variables de la descente, $kappa approx 70$ pour une source cherchée et $8 dot 10^6$ pour quatre : la descente converge en environ 500 itérations dans le premier cas, mais atteint son plafond de 20 000 itérations dans tous les tirages du second. Une amélioration serait d'utiliser Gauss–Newton qui utilise la même jacobienne, mais son pas $-(J^top J)^(-1) J^top r$ divise chaque direction par sa courbure : toutes avancent au même rythme, et sa vitesse ne dépend plus de $kappa$. À deux sources sur le cercle, il est exact là où la descente garde un score de 0,06 : c'est donc bien le conditionnement qui fait échouer la descente. À cinq sources, la descente fait pire que de ne rien annoncer (1,04). La descente de gradient n'est donc pas envisageable pour une étude à plusieurs sources. Même à deux sources sur le cercle seul, où elle converge, elle est moins précise que Gauss–Newton (score 0,19 contre 0,13 dans le cadre du projet) et cent fois plus lente : nous pouvons donc l'écarter de nos etudes pour la suite de ce projet.

*Avec la grille, la descente et Gauss–Newton restent bloqués dans des minima locaux*, juste à côté de leur point de départ. Ils ne s'éloignent de leur point de départ que de quelques dizaines de centimètres (0,3 à 0,7 m). Partie loin de la vraie source, la source estimée prédit un fort signal sur les capteurs de la grille voisins, qui ne mesurent presque rien : l'ajustement fait tomber son intensité presque à zéro, et le critère devient plat en position, Nous tombons dans un minimum local et l'algorithm ne converge pas. Nous pouvons donc supprimer pour l'instant l'etude de la descente et de Gauss–Newton pour le cercle avec grille.

*Le Frank–Wolfe éparpille l'intensité.* À cinq sources sur le cercle, il annonce en moyenne 9 sources pour 4 (score 0,52). Sans bruit, son paramètre $lambda$, réglé sur le niveau de bruit, est presque nul : rien n'empêche d'ajouter de petites sources qui expliquent un reste de signal, et une partie de l'intensité est placée à côté des vraies sources.

== Le cadre du projet : deux et cinq sources <sec:cadre-resultats>

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *À retenir.*
  + *À deux sources, le cercle suffit* : toutes les méthodes se valent (score 0,13 à 0,14), sauf la descente (0,19).
  + *À cinq sources, le cercle ne suffit plus* : toutes les méthodes approchent ou dépassent 1. Elles retrouvent à peu près la quantité totale de plutonium, mais la placent au mauvais endroit.
  + *Avec la grille, ML + BIC est quasi parfait* (0,001 dans les deux cas). Le Frank–Wolfe suit (0,007 à cinq sources), avec de petites sources parasites.
]

#figure(
  image("images/fig_cadre.png", width: 100%),
  caption: [Cadre du projet ($sigma = 1","6 dot 10^(-3)$) : score de transport moyen et sa décomposition en plutonium manqué, intensité en trop et déplacement (termes de @eq:transport), 100 tirages par barre. (a, b) 2 sources, (c, d) 5 sources ; cercle seul à gauche, cercle + grille à droite. Prony n'utilise que le cercle et n'apparaît qu'à gauche.],
) <fig:cadre>

*À deux sources, ce sont les mesures qui limitent, pas la méthode* (@fig:cadre a). Gauss–Newton, ML + BIC, le Frank–Wolfe et Prony ont le même score, et presque tout ce score est du déplacement : la source est trouvée, mais placée à environ 0,1 de sa vraie position en moyenne. C'est la précision que permettent les mesures du cercle (@fig:bruit-carte) : avec une seule source, ces méthodes tirent des mesures tout ce qu'elles contiennent.

*À cinq sources, le cercle ne voit pas assez bien l'intérieur du hangar* (@fig:cadre c). ML + BIC, le meilleur, a un score de 0,87 et dépasse 1 dans 39 % des tirages ; le Frank–Wolfe et Prony dépassent 1 en moyenne. Le plutonium manqué et l'intensité en trop sont presque égaux (23 % et 24 % pour ML + BIC) : les méthodes retrouvent la quantité totale, mais en placent une partie loin des vraies sources, si bien qu'elle est comptée deux fois, par exemple quand une source estimée est placée entre deux vraies sources. ML + BIC n'annonce que trois sources dans 81 % des tirages : la source la plus faible ou la plus proche du centre ne se distingue pas du bruit. Connaître le nombre de sources n'aide pas : Gauss–Newton, qui le reçoit, ne fait pas mieux (0,89).

*Avec la grille, ML + BIC est quasi parfait* (@fig:cadre b, d). Il trouve le bon nombre de sources dans 96 % des tirages et place l'intensité à quelques millièmes près. Le Frank–Wolfe est un peu moins précis : il trouve le bon nombre de sources dans 74 % des tirages et annonce sinon de petites sources parasites, qui pèsent peu dans le score. La descente et Gauss–Newton restent bloqués dans des minima locaux, comme sans bruit.

== Robustesse : bruit et source centrale <sec:robustesse>

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *À retenir.*
  + *Avec la grille, ML + BIC et le Frank–Wolfe résistent à tout le balayage* : même avec une mesure cent fois plus courte, ML + BIC reste sous 0,015 à cinq sources.
  + *Sur le cercle, le bruit et la source centrale dégradent toutes les méthodes de la même façon.* À cinq sources, ni une mesure cent fois plus longue ni l'absence de source centrale ne suffisent : ML + BIC reste entre 0,37 et 0,50.
]

On fait varier, autour du cadre du projet, le niveau de bruit, de $sigma = 1","6 dot 10^(-4)$ (mesure cent fois plus longue) à $1","6 dot 10^(-2)$ (mesure cent fois plus courte), puis l'intensité de la source centrale, de 0 à 1000 fois une source cherchée moyenne à deux sources, et jusqu'à 4000 fois à cinq sources (@fig:robustesse). On ne compare que les trois méthodes qui estiment le nombre de sources.

#figure(
  image("images/fig_robustesse.png", width: 100%),
  caption: [Robustesse : score de transport moyen, 100 tirages par point, intervalle de confiance à 95 %. (a, b) Selon le niveau de bruit $sigma$, à source centrale fixée. (c, d) Selon l'intensité de la source centrale, rapportée à une source cherchée moyenne, à $sigma = 1","6 dot 10^(-3)$. Traits pleins : cercle seul ; pointillés : cercle + grille ; trait mixte : cadre du projet.],
) <fig:robustesse>

*Le bruit et la source centrale agissent de la même façon.* Le bruit d'un capteur est dominé par la source centrale et croît comme $sigma sqrt(I_c)$ : multiplier la source centrale par dix revient à multiplier $sigma$ par environ 3. Les courbes le confirment : à deux sources sur le cercle, le score vaut 0,42 avec une source centrale dix fois plus forte, comme avec $sigma$ multiplié par 3.

*À deux sources, le cercle tient jusqu'à une mesure trois fois plus courte* (score 0,42 à $sigma = 5 dot 10^(-3)$). Avec une mesure cent fois plus courte, toutes les méthodes dépassent 1, sauf le Frank–Wolfe (0,85) : sa pénalité l'empêche d'annoncer une source trop faible, et il manque la moitié du plutonium, sans rien annoncer en trop.

*À cinq sources, le cercle reste insuffisant dans tous les cas.* Même avec une mesure cent fois plus longue, ML + BIC n'atteint que 0,37, et 0,50 sans source centrale. Le Frank–Wolfe et Prony font nettement moins bien. Avec la grille, au contraire, ML + BIC reste sous 0,015 et le Frank–Wolfe sous 0,05 sur tout le balayage.

== Synthèse <sec:synthese>

Le @tab:synthese rassemble les scores des sections 4.2 et 4.3 et le temps de calcul de chaque méthode.

#[
#set text(size: 9pt)
#figure(
  table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr, auto),
    align: (left, center, center, center, center, center),
    stroke: none, inset: 4pt,
    table.hline(),
    table.header(
      [], table.cell(colspan: 2)[*2 sources*], table.cell(colspan: 2)[*5 sources*], [],
      [*Méthode*], [Cercle], [Cercle + grille], [Cercle], [Cercle + grille], [*Temps*],
    ),
    table.hline(stroke: 0.5pt),
    [Descente (industriel, $N$ connu)], [0,19], [1,00], [1,18], [1,08], [3 à 14 s],
    [Gauss–Newton ($N$ connu)], [*0,13*], [1,03], [0,89], [1,12], [0,1 s],
    [*ML + BIC*], [0,14], [*0,001*], [*0,87*], [*0,001*], [1,5 s],
    [Frank–Wolfe], [*0,13*], [*0,001*], [1,26], [0,007], [0,9 s],
    [Prony (cercle seul)], [0,14], [0,14], [1,16], [1,16], [0,02 s],
    table.hline(),
  ),
  caption: [Score de transport moyen dans le cadre du projet ($sigma = 1","6 dot 10^(-3)$ ; 0 : parfait, 1 : rien annoncé), 100 tirages par case, et temps de calcul médian d'une reconstruction à cinq sources. En gras : le meilleur score de chaque colonne.],
) <tab:synthese>
]

*ML + BIC est la meilleure méthode, dans tous les cas étudiés* (@tab:synthese). Il obtient le meilleur score, ou un score égal au meilleur aux fluctuations de tirage près, et il est quasi parfait dès que des capteurs sont placés dans le hangar. Trois ingrédients expliquent ce résultat.
- *Il pondère chaque capteur par son bruit.* Un capteur qui reçoit beaucoup de signal est plus bruité. La descente et Gauss–Newton, qui ajustent le même modèle sans cette pondération, restent bloqués dans des minima locaux dès qu'on ajoute une grille.
- *Il choisit le nombre de sources sans réglage.* Le critère BIC n'ajoute une source que si elle explique assez de signal par rapport au bruit. Le Frank–Wolfe dépend de sa pénalité $lambda$ : presque nulle sans bruit, elle laisse passer des sources parasites.
- *Il part d'un bon point.* Chaque nouvelle source est placée là où le résidu ressemble le plus à une source, avant d'être ajustée : on évite les minima locaux où s'arrête la descente.
Son temps de calcul, de l'ordre de la seconde, est négligeable devant la durée d'une campagne de mesures.

*Le facteur limitant est la disposition des capteurs, pas la méthode.* Avec le cercle seul, on localise bien une source à côté de la source centrale, mais pas quatre : toutes les méthodes y font alors presque aussi mal, ou pire, que de ne rien annoncer, et ni une mesure plus longue ni une source centrale plus faible n'y changent beaucoup. Des capteurs dans le hangar changent complètement le résultat.

*Les sources faibles comptent peu dans le score*, puisqu'il est pondéré par l'intensité. C'est voulu pour un inventaire de plutonium : l'échec à éviter est de ne voir que la source centrale, pas de manquer une source minuscule.

Ces conclusions supposent des sources ponctuelles. Sur le terrain, la contamination forme plutôt des taches : la section suivante examine ce que cela change.


= Ouverture : vers des sources étendues <sec:ouverture>
// Version courte. Modèle, résultats détaillés et preuves : annexe B (annexe-surfacique).
// Applications numériques refaites dans le cadre du rapport (64 capteurs, sigma = 1,6e-3, I_c = 100 S / N) :
// script verif_surfacique_cadre_rapport.py ; figures images/fig_surf_*.png (figures_surfaciques.py).

Jusqu'ici, chaque source est un point. Sur le terrain, le plutonium se présente souvent en *taches* : un déversement, un ruissellement, un matériau entreposé sur une surface. Nous avons commencé à étudier ce cas, par une analyse théorique et quelques calculs dans le cadre du projet, mais sans simuler encore nos méthodes sur des taches : les résultats ci-dessous sont *préliminaires*. Le modèle, les résultats détaillés et les preuves figurent en @annexe-surfacique.

*Peut-on se ramener au cas ponctuel ?* L'intuition voudrait qu'une tache ronde rayonne comme un point placé en son centre, par la propriété de la moyenne des fonctions harmoniques. C'est faux ici : le noyau $1 \/ r^2$ n'est pas harmonique (c'est le noyau de Poisson du cercle des capteurs qui l'est). On peut pourtant s'en approcher. Un anneau uniforme produit exactement, sur le cercle des capteurs, le signal d'une source ponctuelle un peu plus intense et un peu plus éloignée du milieu du hangar que son centre. Une tache ronde étant une superposition d'anneaux concentriques, elle équivaut à un court segment de sources ponctuelles, porté par la demi-droite qui part du milieu du hangar et passe par le centre de la tache (@fig:surf-equivalence).

*En théorie, une tache est entièrement identifiable.* Cette structure en segments suffit à étendre le théorème d'unicité des sources ponctuelles (@annexe-theorie) : avec des mesures exactes, on retrouve le nombre de taches, leurs positions, leurs intensités et même leur profil, pourvu qu'aucune tache ne soit centrée au milieu du hangar et que deux taches ne soient jamais vues dans la même direction depuis ce point. Mais ce résultat ne dit rien de la précision atteignable avec des mesures bruitées.

*En pratique, une tache est vue comme un point légèrement décalé.* Pour une tache de centre $a$ et d'intensité $M$, le signal sur les capteurs est, au premier ordre, celui d'une source ponctuelle apparente d'intensité $(1 + kappa) M$ placée en $(1 + kappa) a$, avec $kappa = ⟨q⟩ \/ (R^2 - abs(a)^2)$, où $⟨q⟩$ est la moyenne du carré de la distance au centre de la tache et $R$ le rayon du cercle des capteurs. On retrouve donc la position et l'intensité de la tache à quelques centimètres et quelques pour cent près : le décalage est de 2,5 cm pour une tache de rayon 1 m à 5 m du milieu du hangar. Le rayon, lui, est hors de portée. Son effet principal se confond exactement avec ce léger décalage, et ce qui reste n'apparaît qu'à l'ordre $rho^4$ : dans le cadre du projet, ajouter le rayon au modèle ferait baisser le $chi^2$ d'au plus 0,16, très loin du seuil $log K approx 4$ du BIC (@fig:surf-cadre a). Une tache compte donc pour trois paramètres, comme un point.

*Nos méthodes restent valables pour les taches faibles.* Il suffit de lire chaque source reconstruite comme le point apparent d'une tache : le vrai centre est sur la même demi-droite, quelques centimètres plus près du milieu du hangar.

*La source centrale, en revanche, devra être réestimée.* Retirée des mesures comme un point d'intensité connue, une source centrale en forme de tache, même ronde et centrée, crée une fausse source au milieu du hangar : 10 % de l'intensité cherchée pour un rayon de 0,5 m, 40 % pour 1 m (@fig:surf-cadre b). Un décalage non modélisé de 1 cm de sa position déplace une source cherchée située à 5 m de 25 à 34 cm, soit trois à quatre fois la borne de Cramér–Rao. Cela confirme la recommandation de l'état de l'art (section 2.5) : il faut estimer l'intensité, la position et l'allongement de la source centrale en même temps que les sources cherchées.

#figure(
  image("images/fig_surf_cadre.png", width: 100%),
  caption: [Taches dans le cadre du projet (64 capteurs, $sigma = 1","6 dot 10^(-3)$). (a) Gain de $chi^2$ apporté par le rayon d'une tache uniforme d'intensité $S$, par rapport à la meilleure source ponctuelle : il reste très loin du seuil du BIC. (b) Source centrale en disque uniforme centré, retirée des mesures comme un point d'intensité connue : la constante résiduelle est expliquée par une fausse source au centre, dont l'intensité est donnée en part de l'intensité totale cherchée $S$.],
) <fig:surf-cadre>

#block(fill: rgb("#fffd11a1"), inset: 8pt, radius: 4pt, width: 100%, breakable: false)[
  *Pistes pour la seconde moitié du projet.*
  + *D'autres erreurs de mesure* : nous ne modélisons que le bruit de comptage ; un capteur réel a aussi des erreurs d'étalonnage et un bruit de fond, à ajouter au modèle de bruit.
  + *Une physique plus réaliste* : tenir compte des murs et des protections du hangar, qui atténuent le rayonnement, en simulant la réponse des capteurs comme à Fukushima @sugaya2017.
  + *Mieux placer les capteurs* : leur disposition compte plus que la méthode ; on peut chercher les positions qui apportent le plus d'information.
  + *Des sources étendues* : simuler nos méthodes sur des taches, réestimer la source centrale (intensité, position, allongement) avec les sources cherchées, et mesurer la taille des taches avec des capteurs placés près d'elles, seuls capables de la voir.
  + *Passer en trois dimensions* : les sources ne sont pas toutes au sol, et des capteurs à plusieurs hauteurs apporteraient une information que le plan ne donne pas.
]

#bibliography("biblio.bib", title: "Références", style: "ieee")

// ======================================================================
// ANNEXES
// ======================================================================
#pagebreak()
#counter(heading).update(0)
#set heading(numbering: "A.1", supplement: [Annexe])
// Énoncés numérotés par annexe (A.1, A.2…), sur le modèle de template.typ
#let _env-annexe(nom, titre, corps, italique: true) = {
  counter("thm").step()
  block(above: 15pt, below: 15pt, width: 100%, {
    set par(first-line-indent: 0pt)
    context {
      let s = counter(heading).get().first()
      let n = counter("thm").get().first()
      strong(nom + " " + numbering("A", s) + "." + str(n))
    }
    if titre != none [ (#titre)]
    strong[.]
    h(5pt)
    if italique { emph(corps) } else { corps }
  })
}
#let lemme-a(titre: none, corps) = _env-annexe("Lemme", titre, corps)
#let proposition-a(titre: none, corps) = _env-annexe("Proposition", titre, corps)
#let theoreme-a(titre: none, corps) = _env-annexe("Théorème", titre, corps)
#let corollaire-a(titre: none, corps) = _env-annexe("Corollaire", titre, corps)
#let definition-a(titre: none, corps) = _env-annexe("Définition", titre, corps)

= Cadre théorique : unicité, problème mal posé, Tikhonov <annexe-theorie>

*Cadre.* On place le centre $c$ du hangar à l'origine du plan complexe. Les capteurs sont sur le cercle de rayon $R$, en $R e^(i t)$, et l'on note $D_R = {z in CC : abs(z) < R}$ le disque qu'ils entourent ; le hangar est contenu dans $D_R$. On idéalise la mesure en un signal continu sur tout le cercle (les $K$ capteurs en sont un échantillonnage). Une _configuration_ est la donnée de $N >= 1$, de points $z_1, dots, z_N in D_R$ deux à deux distincts et de réels $I_1, dots, I_N$ non nuls. Elle produit le signal
$ Phi(t) = sum_(i=1)^N I_i / abs(R e^(i t) - z_i)^2 , quad t in [0, 2 pi] . $
On pose $rho_i = abs(z_i)$, $u_i = overline(z_i) \/ R$ et $w_i = I_i \/ (R^2 - rho_i^2)$, comme pour la méthode de Prony (section 3.3). Ainsi $abs(u_i) < 1$ et $w_i != 0$.

== Unicité

#lemme-a(titre: [coefficients de Fourier])[Pour $z = rho e^(i theta) in D_R$ et $n >= 0$,
$ 1/(2 pi) integral_0^(2 pi) e^(-i n t) / abs(R e^(i t) - z)^2 dif t = 1/(R^2 - rho^2) (overline(z) / R)^n . $]

#preuve[Posons $q = (rho \/ R) e^(i(t - theta))$, de sorte que $abs(q) < 1$ et $abs(R e^(i t) - z) = R abs(1 - q)$. Par les séries géométriques,
$ (R^2 - rho^2) / abs(R e^(i t) - z)^2 = (1 - abs(q)^2) / abs(1 - q)^2 = 1/(1 - q) + overline(q) / (1 - overline(q)) = sum_(n in ZZ) (rho / R)^abs(n) e^(i n (t - theta)) . $
La convergence est normale : on intègre terme à terme, et l'orthogonalité des $e^(i n t)$ donne le coefficient $(rho\/R)^n e^(-i n theta) \/ (R^2 - rho^2) = (overline(z)\/R)^n \/ (R^2 - rho^2)$.]

Par linéarité, les coefficients de Fourier du signal sont des sommes de suites géométriques :
$ c_n := hat(Phi)(n) = sum_(i=1)^N w_i u_i^n , quad n >= 0 . $

#lemme-a(titre: [Vandermonde])[Si $v_1, dots, v_M in CC$ sont deux à deux distincts et si $sum_(k=1)^M a_k v_k^n = 0$ pour $n = 0, dots, M - 1$, alors $a_1 = dots = a_M = 0$.]

#preuve[Par combinaison linéaire des $M$ égalités, $sum_k a_k P(v_k) = 0$ pour tout polynôme $P$ de degré au plus $M - 1$. On l'applique au polynôme de Lagrange $P_(k_0) = product_(l != k_0) (X - v_l) \/ (v_(k_0) - v_l)$, qui vérifie $P_(k_0)(v_k) = delta_(k k_0)$ : on obtient $a_(k_0) = 0$.]

#theoreme-a(titre: [unicité])[Si deux configurations $(z_i, I_i)_(i <= N)$ et $(z'_j, I'_j)_(j <= N')$ produisent le même signal, alors $N = N'$ et, quitte à renuméroter, $z_i = z'_i$ et $I_i = I'_i$ pour tout $i$.]

#preuve[Les deux signaux ont les mêmes coefficients de Fourier, donc d'après le lemme A.1, $sum_i w_i u_i^n = sum_j w'_j u'^n_j$ pour tout $n >= 0$. L'application $z |-> overline(z)\/R$ est injective, donc les $u_i$ sont distincts, de même que les $u'_j$. Soient $v_1, dots, v_M$ ($M <= N + N'$) les valeurs distinctes de ${u_i} union {u'_j}$. On pose $a_k = alpha_k - beta_k$, où $alpha_k = w_i$ si $v_k = u_i$ et $0$ sinon, et $beta_k = w'_j$ si $v_k = u'_j$ et $0$ sinon. En regroupant les termes, $sum_k a_k v_k^n = 0$ pour tout $n >= 0$, donc $a = 0$ par le lemme A.2.

Si $u_i = v_k$, alors $beta_k = alpha_k = w_i != 0$, donc $v_k = u'_j$ pour un certain $j$, avec $w'_j = w_i$. Ainsi ${u_i} subset {u'_j}$, et l'inclusion inverse s'obtient par symétrie. Les deux ensembles ont des éléments distincts, donc $N = N'$, et après renumérotation $u_i = u'_i$ et $w_i = w'_i$. On conclut avec $z_i = R overline(u_i)$ et $I_i = w_i (R^2 - abs(z_i)^2)$.]

*Remarques.*
- Seuls les indices $n <= M - 1 <= 2 N_max - 1$ ont servi : si l'on sait que $N <= N_max$, les coefficients $c_0, dots, c_(2 N_max - 1)$ suffisent. C'est la garantie de la méthode de Prony (section 3.3), aux effets du repliement près quand le signal n'est connu qu'en $K$ points.
- L'hypothèse $z_i in D_R$ est nécessaire. Pour $abs(zeta) = R$, on a $abs(zeta - R^2 \/ overline(z)) = (R \/ abs(z)) abs(zeta - z)$ : une source extérieure en $z$ d'intensité $I$ donne le même signal qu'une source en $R^2 \/ overline(z)$ d'intensité $I R^2 \/ abs(z)^2$.

== Le problème est mal posé au sens d'Hadamard

On note $cal(A)$ l'ensemble des configurations, $cal(A)_N$ celles à $N$ sources, et $F : cal(A) -> C([0, 2 pi])$, $F(S) = Phi$, l'application directe. L'espace des données est muni de la norme $norm(dot)_infinity$, et $cal(A)_N$ de la distance
$ d(S, S') = min_(tau in frak(S)_N) max_(i <= N) (abs(z_i - z'_(tau(i))) + abs(I_i - I'_(tau(i)))) . $
Le problème est _bien posé au sens d'Hadamard_ s'il y a existence pour toute donnée, unicité, et dépendance continue de la solution par rapport aux données. L'unicité vient d'être démontrée ; les deux autres conditions échouent.

#lemme-a(titre: [décroissance géométrique])[Pour toute configuration, avec $r = max_i abs(u_i) < 1$ et $C = sum_i abs(w_i)$, on a $abs(hat(Phi)(n)) <= C r^n$ pour tout $n >= 0$.]

#preuve[D'après le lemme A.1, $hat(Phi)(n) = sum_i w_i u_i^n$, et l'inégalité triangulaire donne $abs(hat(Phi)(n)) <= sum_i abs(w_i) abs(u_i)^n <= C r^n$.]

#proposition-a(titre: [non-existence])[Pour tout $Phi in F(cal(A))$ et tout $epsilon > 0$, il existe $Phi_epsilon in C([0, 2 pi])$ tel que $norm(Phi_epsilon - Phi)_infinity <= epsilon$ et $Phi_epsilon in.not F(cal(A))$. Le complémentaire de l'image de $F$ est donc dense : une donnée quelconque, par exemple bruitée, n'a en général aucune solution exacte.]

#preuve[Soit $g(t) = sum_(m >= 1) cos(m t) \/ m^2$. La série converge normalement, donc $g$ est continue, $norm(g)_infinity <= pi^2 \/ 6$ et $hat(g)(n) = 1 \/ (2 n^2)$ pour $n >= 1$. On pose $eta = 6 epsilon \/ pi^2$ et $Phi_epsilon = Phi + eta g$, de sorte que $norm(Phi_epsilon - Phi)_infinity <= epsilon$. Supposons $Phi_epsilon = F(S')$. Le lemme A.4, appliqué à $Phi$ et à $Phi_epsilon$, fournit des constantes $C, C'$ et des rayons $r, r' < 1$. Avec $s = max(r, r')$, on obtient pour tout $n >= 1$
$ eta / (2 n^2) = abs(hat(Phi)_epsilon (n) - hat(Phi)(n)) <= (C + C') s^n , $
donc $eta \/ 2 <= (C + C') n^2 s^n$, qui tend vers $0$ : contradiction.]

#proposition-a(titre: [instabilité])[Soit $z_0 in D_R without {0}$, et pour $epsilon in (0, 1\/2]$ soient $S_epsilon = {(0, 1), (z_0, epsilon)}$ et $S_0 = {(0, 1)}$.
+ $norm(F(S_epsilon) - F(S_0))_infinity -> 0$, alors que $S_epsilon$ a deux sources et $S_0$ une seule : $F^(-1)$ n'est pas continue en $F(S_0)$.
+ Même à $N$ fixé, soit $z_1 in D_R without {0, z_0}$ et $S'_epsilon = {(0, 1), (z_1, epsilon)}$. Alors $norm(F(S_epsilon) - F(S'_epsilon))_infinity -> 0$, mais $d(S_epsilon, S'_epsilon) >= min(abs(z_0 - z_1), 1\/2)$ : $F^(-1)$ n'est pas uniformément continue sur $F(cal(A)_2)$.]

#preuve[Pour $abs(z) < R$ et tout $t$, on a $abs(R e^(i t) - z) >= R - abs(z)$, d'où
$ norm(F(S_epsilon) - F(S_0))_infinity <= epsilon / (R - abs(z_0))^2 -> 0 , $
et de même $norm(F(S_epsilon) - F(S'_epsilon))_infinity <= epsilon ((R - abs(z_0))^(-2) + (R - abs(z_1))^(-2)) -> 0$. Pour la distance, l'appariement identité coûte $abs(z_0 - z_1)$, et l'appariement croisé coûte au moins $1 - epsilon >= 1\/2$ sur les intensités.]

Le problème est donc *mal posé au sens d'Hadamard* : l'existence et la stabilité échouent, seule l'unicité tient. La proposition A.6 est exactement la difficulté du projet : une source faible change très peu les mesures.

== Le cadre de Tikhonov

#definition-a(titre: [Tikhonov])[Soit $cal(M) subset cal(A)$. Le problème $F(S) = Phi$ est bien posé au sens de Tikhonov sur $cal(M)$ si (i) la donnée exacte est supposée a priori dans $F(cal(M))$, (ii) $F$ est injective sur $cal(M)$, et (iii) $F^(-1) : F(cal(M)) -> cal(M)$ est continue.]

#theoreme-a[Soient $N >= 1$, $0 < r < R$, $delta > 0$ et $0 < I_min <= I_max$, et soit $cal(M)$ l'ensemble des configurations à $N$ sources telles que $abs(z_i) <= r$, $abs(z_i - z_j) >= delta$ pour $i != j$, et $I_min <= abs(I_i) <= I_max$. Le problème est bien posé au sens de Tikhonov sur $cal(M)$.]

#preuve[(i) est une hypothèse et (ii) découle du théorème A.3. Pour (iii), l'ensemble $K subset (CC times RR)^N$ des $N$-uplets vérifiant ces contraintes est fermé (inégalités larges) et borné, donc compact. $cal(M)$ est son image par la projection qui oublie l'ordre, qui est 1-lipschitzienne pour $d$, donc $cal(M)$ est compact. Comme $abs(R e^(i t) - z_i) >= R - r > 0$ sur $cal(M)$, l'application $F$ est lipschitzienne de $(cal(M), d)$ dans $(C([0, 2 pi]), norm(dot)_infinity)$. Une bijection continue d'un compact sur un espace séparé est un homéomorphisme (l'image d'un fermé est compacte, donc fermée), donc $F^(-1)$ est continue sur $F(cal(M))$.]

Les contre-exemples de la proposition A.6 sortent de $cal(M)$ : l'intensité $epsilon -> 0$ finit par violer $abs(I_i) >= I_min$, et le nombre de sources change. Le module de continuité de $F^(-1)$ se dégrade quand $delta -> 0$, $I_min -> 0$ ou $r -> R$. C'est ce qui justifie, en présence de bruit, de restreindre la recherche (nombre de sources borné, intensité minimale) et de choisir le nombre de sources par un critère comme le BIC.

= Sources surfaciques : étude préliminaire <annexe-surfacique>

On reprend le cadre de l'annexe A. Une _tache_ est une densité d'intensité $f >= 0$, intégrable et à support compact dans $D_R$, de masse $M = integral f dif A$, et de signal $Phi(t) = integral f(z) \/ abs(R e^(i t) - z)^2 dif A(z)$. Le lemme A.1 et le théorème de Fubini donnent, pour $n >= 0$,
$ c_n = integral f(z) / (R^2 - abs(z)^2) (overline(z) / R)^n dif A(z) . $
Une tache est _radiale_ de centre $a$ si $f(z) = h(abs(z - a))$, nulle hors du disque $B(a, rho)$, avec $abs(a) + rho < R$. On note $nu$ la loi (non normalisée, de masse $M$) de $q = abs(z - a)^2$ sous $f dif A$, $⟨q^k⟩ = M^(-1) integral q^k nu(dif q)$ ses moments, et $d_a (t)^2 = abs(R e^(i t) - a)^2$.

== Vue d'ensemble

Cette annexe développe l'ouverture (@sec:ouverture) : elle présente d'abord le modèle et les résultats, sans preuve, puis les énoncés précis et leurs démonstrations (sections B.2 à B.6). Il s'agit d'un travail préliminaire : les applications numériques ont été refaites dans le cadre du projet, mais les méthodes n'ont pas encore été simulées sur des taches.

=== Modéliser une tache

Une tache est une densité d'intensité $f >= 0$ dans le hangar : chaque élément de surface $dif A(z)$ rayonne comme une source ponctuelle d'intensité $f(z) dif A(z)$. Le modèle @eq:modele devient
$ Phi(s) = integral f(z) / norm(s - z)^2 dif A(z), quad M = integral f dif A , $
où $M$ est l'intensité totale de la tache. Pour une tache radiale de centre $a$ et de rayon $rho$, c'est-à-dire $f(z) = h(abs(z - a))$, on découpe la tache en anneaux concentriques. Un anneau de rayon $r$ et d'intensité $m$ produit exactement le signal $m \/ (norm(s - a)^2 - r^2)$ : son rayon n'intervient que par son carré. On pose donc $q = abs(z - a)^2$. Le signal de la tache est la somme de ceux de ses anneaux, et il ne dépend du profil $h$ qu'à travers la loi de $q$. Comme $q < norm(s - a)^2$, on développe $1 \/ (norm(s - a)^2 - q)$ en série géométrique :
$ Phi(s) = M / norm(s - a)^2 + (M ⟨q⟩) / norm(s - a)^4 + dots, quad ⟨q⟩ = 1/M integral abs(z - a)^2 f(z) dif A(z) . $
Le premier terme est celui d'une source ponctuelle en $a$ ; les suivants sont des corrections qui font intervenir les moments du profil. Les profils usuels (disque uniforme, anneau, profil en cloche) donnent des formes fermées. La famille *Bêta*, $h(s) prop (1 - s^2 \/ rho^2)^beta$, les contient tous : $beta = 0$ est le disque uniforme, $beta -> -1$ l'anneau, et $beta$ grand un profil proche d'une gaussienne. C'est le modèle de travail que nous retenons.

=== Un disque n'est pas un point, mais presque

L'intuition « une tache ronde rayonne comme un point en son centre » viendrait de la propriété de la moyenne des fonctions harmoniques. Elle est fausse ici : le noyau $1 \/ r^2$ n'est pas harmonique, c'est le noyau de Poisson du cercle des capteurs qui l'est. Deux résultats exacts la remplacent (@fig:surf-equivalence).

- *Un anneau est exactement un point.* Un anneau uniforme de centre $a$, de rayon $rho$ et d'intensité $M$ produit, sur le cercle des capteurs, exactement le signal d'une source ponctuelle d'intensité $lambda M$ placée en $lambda a$, avec $lambda > 1$ racine d'une équation du second degré. Le point équivalent est donc un peu plus loin du milieu du hangar que le centre de l'anneau.
- *Un disque est un petit segment de points.* Un disque est une superposition d'anneaux concentriques ; chacun équivaut à un point de la demi-droite qui part du milieu du hangar et passe par $a$. Le disque équivaut donc à une ligne de sources ponctuelles sur un court segment, qui part de $a$ vers les capteurs.

#figure(
  image("images/fig_surf_equivalence.png", width: 100%),
  caption: [(a) Ces anneaux, de centres et de rayons différents, produisent exactement le même signal que la source ponctuelle orange : les capteurs du cercle ne peuvent pas les distinguer. (b) Un disque est une superposition d'anneaux, donc une ligne de points sur un segment de cette demi-droite ; au premier ordre, on n'en voit que la moyenne, le point apparent.],
) <fig:surf-equivalence>

=== Identifiabilité avec des données exactes

C'est le pendant, pour les taches, du théorème d'unicité des sources ponctuelles (@annexe-theorie). *Avec des mesures exactes, les taches radiales sont identifiables à deux conditions : aucune n'est centrée au milieu du hangar, et deux taches ne sont jamais vues dans la même direction depuis ce point.* On retrouve alors leur nombre, leurs positions, leurs intensités et même leur profil complet. La preuve repose sur la structure en segments : des mesures portées par des segments disjoints sont déterminées par leurs moments, ce qui ne serait pas vrai pour des mesures étalées dans le plan.

Plusieurs cas échappent à ce résultat. Les *anneaux* ne sont pas identifiables, puisque toute une famille d'anneaux donne le même signal (@fig:surf-equivalence a). Une tache *placée au milieu du hangar* ne produit qu'un signal constant : seule une combinaison de son intensité et de sa taille est connue. Deux taches *vues dans la même direction* depuis le milieu du hangar peuvent s'échanger une partie de leur intensité. Enfin, une *densité quelconque* n'est jamais identifiable : il existe des densités non nulles qui ne produisent aucun signal sur le cercle.

=== Ce que voient vraiment les capteurs

L'identifiabilité exacte ne dit rien de la précision. Le développement ci-dessus montre que la correction d'ordre $rho^2$ se confond avec un léger déplacement et une légère amplification du terme ponctuel. *Au premier ordre, une tache est vue comme une source ponctuelle apparente*
$ a_"app" = (1 + kappa) a, quad M_"app" = (1 + kappa) M, quad kappa = ⟨q⟩ / (R^2 - abs(a)^2) , $
où $R$ est le rayon du cercle des capteurs. Ce point est décalé vers les capteurs et un peu plus intense. Le rayon et le profil n'apparaissent qu'à l'ordre $rho^4$. Pour une tache uniforme de rayon 1 m à 5 m du milieu du hangar, $kappa = 0","005$ : le point apparent est décalé de 2,5 cm, et de 10 cm pour un rayon de 2 m.

Dans le cadre du projet, cette correction d'ordre $rho^4$ reste invisible (@fig:surf-cadre a). Le gain de $chi^2$ qu'apporterait le rayon, c'est-à-dire l'écart entre la tache et sa meilleure source ponctuelle en unités de bruit, ne dépasse pas 0,16, pour la tache la plus favorable (intensité $S$, rayon 2 m, à 8 m du milieu du hangar, près du mur du fond). Il faudrait au moins $log K approx 4$ pour que le BIC retienne un paramètre de plus. Le rayon n'est donc pas mesurable depuis le cercle, et la tache compte pour *trois paramètres*, comme une source ponctuelle. Côté stabilité, le problème reste bien posé au sens de Tikhonov sur un ensemble compact de taches (théorème B.10), mais l'erreur sur le rayon se dégrade comme $epsilon^(1\/4)$ pour un bruit $epsilon$, contre $epsilon$ pour la position.

== Signal d'une tache radiale

#lemme-a(titre: [moyenne du noyau sur un cercle])[Pour $w in CC$ et $0 <= s < abs(w)$,
$ 1/(2 pi) integral_0^(2 pi) (dif theta) / abs(w - s e^(i theta))^2 = 1 / (abs(w)^2 - s^2) . $]

#preuve[On a $abs(w - s e^(i theta)) = abs(abs(w) e^(i alpha) - s)$ avec $alpha = arg w - theta$. C'est le noyau de Poisson du disque de rayon $abs(w)$ au point intérieur $s$, dont la moyenne vaut $1$ : $1/(2 pi) integral_0^(2 pi) (abs(w)^2 - s^2) \/ abs(abs(w) e^(i alpha) - s)^2 dif alpha = 1$.]

#proposition-a(titre: [signal d'une tache radiale])[
$ Phi(t) = integral_0^(rho^2) (nu(dif q)) / (d_a (t)^2 - q) = sum_(k >= 0) (M ⟨q^k⟩) / d_a (t)^(2k + 2) , $
la série convergeant uniformément car $rho^2 \/ d_a (t)^2 <= (rho \/ (R - abs(a)))^2 < 1$. En particulier, avec $x = rho^2 \/ d_a^2$ : pour un anneau, $Phi = M \/ (d_a^2 - rho^2)$ ; pour un disque uniforme, $Phi = (M \/ rho^2) ln(d_a^2 \/ (d_a^2 - rho^2))$ ; pour le profil Bêta $h(s) prop (1 - s^2\/rho^2)^beta$, $Phi = (M \/ d_a^2) thin attach(F, bl: 2, br: 1)(1, 1; beta + 2; x)$.]

#preuve[En coordonnées polaires autour de $a$, $z = a + s e^(i theta)$, on intègre d'abord en $theta$ avec le lemme B.1 appliqué à $w = R e^(i t) - a$, puis on pose $q = s^2$. Le développement vient de $1 \/ (d^2 - q) = sum_k q^k \/ d^(2k + 2)$. Les formes fermées s'obtiennent en intégrant contre chaque loi ; pour la loi Bêta, $nu(dif q) = M (beta + 1)(1 - y)^beta dif y$ avec $q = rho^2 y$, et la représentation d'Euler $attach(F, bl: 2, br: 1)(1, 1; c; x) = (c - 1) integral_0^1 (1 - y)^(c - 2) (1 - x y)^(-1) dif y$ donne le résultat avec $c = beta + 2$.]

Le noyau $z |-> 1 \/ abs(R e^(i t) - z)^2$ n'est pas harmonique : son laplacien vaut $4 \/ abs(R e^(i t) - z)^4 > 0$. C'est pourquoi une tache radiale n'est pas équivalente à un point en son centre, contrairement à l'intuition tirée de la propriété de la moyenne ; seul le noyau de Poisson $(R^2 - abs(z)^2) \/ abs(R e^(i t) - z)^2$ est harmonique.

== Un anneau est un point, un disque est un segment

#proposition-a(titre: [anneau = point])[Soit un anneau uniforme de centre $a != 0$, de rayon $rho$ et de masse $M$, avec $abs(a) + rho < R$, et soit $lambda$ la plus petite racine de $p(lambda) = abs(a)^2 lambda^2 - (R^2 + abs(a)^2 - rho^2) lambda + R^2$. Alors $1 < lambda < R \/ abs(a)$, et l'anneau produit exactement le même signal que la source ponctuelle d'intensité $lambda M$ placée en $lambda a$.]

#preuve[On a $abs(R e^(i t) - lambda a)^2 = R^2 + lambda^2 abs(a)^2 - 2 lambda R op("Re")(overline(a) e^(i t))$ et $lambda (d_a^2 - rho^2) = lambda (R^2 + abs(a)^2 - rho^2) - 2 lambda R op("Re")(overline(a) e^(i t))$ : ces deux quantités coïncident pour tout $t$ si et seulement si $p(lambda) = 0$. Le discriminant vaut $((R - abs(a))^2 - rho^2)((R + abs(a))^2 - rho^2) > 0$, et $p(1) = rho^2 > 0$, $p(R \/ abs(a)) = (R \/ abs(a))(rho^2 - (R - abs(a))^2) < 0$. Le minimum de $p$ est atteint en $(R^2 + abs(a)^2 - rho^2) \/ (2 abs(a)^2) > 1$, donc la plus petite racine est dans $(1, R \/ abs(a))$. Alors $M \/ (d_a^2 - rho^2) = lambda M \/ abs(R e^(i t) - lambda a)^2$ par la proposition B.2.]

#corollaire-a(titre: [disque = segment de points])[Une tache radiale de centre $a != 0$ produit le même signal que la distribution de sources ponctuelles portée par le segment ${lambda(q) a : q in [0, rho^2]}$, de densité d'intensité $lambda(q) nu(dif q)$, où $lambda(q)$ est la racine de la proposition B.3 pour le rayon $sqrt(q)$. L'application $q |-> lambda(q)$ est strictement croissante, avec $lambda(0) = 1$ et $lambda(q) = 1 + q \/ (R^2 - abs(a)^2) + O(q^2)$.]

#preuve[On décompose la tache en anneaux concentriques et l'on applique la proposition B.3 à chacun. En notant $p(lambda, q)$ le polynôme, $partial_q p = lambda > 0$ et $partial_lambda p < 0$ à la plus petite racine, d'où $lambda'(q) > 0$. Le développement s'obtient en posant $lambda = 1 + e$ : $p = q + e (abs(a)^2 - R^2 + q) + O(e^2)$.]

En variable $u = overline(z) \/ R$, la tache correspond donc à une mesure positive $mu$ portée par un segment du rayon de direction $overline(a)$, qui commence exactement en $overline(a) \/ R$, et dont les moments sont les $c_n$ : $c_n = integral v^n dif mu(v)$.

== Identifiabilité avec des données exactes

#lemme-a(titre: [moments sur un ensemble mince])[Soit $K$ un compact du disque unité, d'aire nulle et de complémentaire connexe (par exemple une réunion finie de segments ne séparant pas le plan). Si deux mesures finies $mu, mu'$ portées par $K$ ont les mêmes moments $integral v^n dif mu = integral v^n dif mu'$ pour tout $n >= 0$, alors $mu = mu'$.]

#preuve[Soit $eta = mu - mu'$ et $C(zeta) = integral dif eta(v) \/ (zeta - v)$ sa transformée de Cauchy. Elle est holomorphe sur $CC without K$ et, pour $abs(zeta) > 1$, $C(zeta) = sum_(n >= 0) zeta^(-n-1) integral v^n dif eta = 0$. Par connexité et prolongement analytique, $C = 0$ sur $CC without K$, donc presque partout puisque $K$ est d'aire nulle. Par ailleurs $C in L^1_"loc"$ et, au sens des distributions, $overline(partial) C = pi eta$, car $overline(partial)(1 \/ (pi zeta)) = delta_0$. Donc $eta = 0$.]

#theoreme-a(titre: [identifiabilité des taches radiales])[Considérons des configurations de $N$ taches radiales, de centres $a_j != 0$ dont les directions $arg a_j$ sont deux à deux distinctes, de lois $nu_j$ quelconques (mesures positives non nulles sur $[0, rho_j^2]$, $abs(a_j) + rho_j < R$) telles que $0 in op("supp") nu_j$. Si deux telles configurations produisent le même signal, alors $N = N'$ et, après renumérotation, $a_j = a'_j$ et $nu_j = nu'_j$ : masses, rayons et profils sont identifiables.]

#preuve[Par le corollaire B.4, chaque configuration correspond à une mesure $mu = sum_j mu_j$ portée par une réunion finie de segments $Gamma_j$, chacun sur un rayon de direction $-arg a_j$ et évitant $0$. La réunion des segments des deux configurations est un compact d'aire nulle de complémentaire connexe, et les moments coïncident, donc $mu = mu'$ par le lemme B.5. Les directions des rayons qui portent $mu$ donnent les $arg a_j$, d'où $N = N'$ et l'appariement. Sur le rayon $j$, comme $0 in op("supp") nu_j$ et que $lambda$ est strictement croissante, le point du support de $mu_j$ le plus proche de $0$ est $overline(a_j) \/ R$, ce qui donne $a_j$. L'application $q |-> lambda(q) overline(a_j) \/ R$ est alors connue et injective, et l'on retrouve $nu_j$ à partir de $mu_j$.]

#proposition-a(titre: [contre-exemples])[
+ _Anneaux._ Pour tout $a' != 0$, tous les anneaux de centre $a = a' \/ lambda(rho)$ et de masse $M = I' \/ lambda(rho)$ donnent le même signal que la source ponctuelle $(a', I')$. L'hypothèse $0 in op("supp") nu$ est donc nécessaire.
+ _Tache centrée._ Une tache radiale centrée en $0$ produit le signal constant $integral nu(dif q) \/ (R^2 - q)$ : rayon, profil et masse ne sont pas séparables.
+ _Centres alignés._ Si deux centres ont la même direction et que leurs segments se recouvrent, la décomposition $mu = mu_1 + mu_2$ n'est plus unique dans la classe non paramétrique.
+ _Densités quelconques._ Pour toute $psi in C_c^infinity (D_R)$ réelle, la densité signée $(R^2 - abs(z)^2) Delta psi$ produit un signal nul : ajoutée avec un petit coefficient à une densité minorée par une constante positive, elle donne une autre densité positive indiscernable.]

#preuve[(1) découle de la proposition B.3 et (2) de la proposition B.2 avec $d_0 = R$. (3) Si $mu_1$ a une densité strictement positive sur $Gamma_1$ et si le segment $Gamma_2$ d'une tache de même direction est inclus dans $Gamma_1$, alors $mu_1 - e mu_2$ est encore, pour $e$ petit, la mesure d'une tache de centre $a_1$, et $mu_1 = (mu_1 - e mu_2) + e mu_2$. (4) Le signal vaut $integral Delta psi(z) P(z, t) dif A(z) = integral psi Delta_z P dif A = 0$ par la formule de Green, car le noyau de Poisson $P(dot, t)$ est harmonique dans $D_R$ et $psi$ est à support compact.]

== La source ponctuelle apparente

#lemme-a[Pour $a in D_R$, en notant $partial_a$ et $partial_(overline(a))$ les dérivées de Wirtinger,
$ 1 / d_a^4 = 1 / (R^2 - abs(a)^2) [1 + a partial_a + overline(a) partial_(overline(a))] 1 / d_a^2 . $]

#preuve[$d_a^2 = (R e^(i t) - a)(R e^(-i t) - overline(a))$ donne $partial_a d_a^(-2) = (R e^(-i t) - overline(a)) \/ d_a^4$. Le membre de droite vaut donc $(d_a^2 + a(R e^(-i t) - overline(a)) + overline(a)(R e^(i t) - a)) \/ ((R^2 - abs(a)^2) d_a^4)$, et le numérateur se simplifie en $R^2 - abs(a)^2$.]

#proposition-a(titre: [source ponctuelle apparente])[Pour une tache radiale de centre $a$, de masse $M$ et de moment $⟨q⟩$, posons $kappa = ⟨q⟩ \/ (R^2 - abs(a)^2)$, $a_"app" = (1 + kappa) a$ et $M_"app" = (1 + kappa) M$. Alors $norm(Phi_"tache" - Phi_"point" (a_"app", M_"app"))_infinity = O(rho^4)$. Au premier ordre en $rho^2$, la direction « rayon » est engendrée par les directions « position » et « masse » : la jacobienne de $(a, M, rho^2) |-> Phi$ est de rang 3 en $rho = 0$, et non 4.]

#preuve[La proposition B.2 donne $Phi_"tache" = M \/ d_a^2 + M ⟨q⟩ \/ d_a^4 + O(rho^4)$. Par le lemme B.8, le second terme vaut $kappa M [1 + a partial_a + overline(a) partial_(overline(a))] d_a^(-2)$, qui est exactement le terme d'ordre 1 du développement de Taylor de $(a', M') |-> M' \/ d_(a')^2$ au point $(a, M)$, pour $a' - a = kappa a$ et $M' - M = kappa M$. Le reste est en $O(kappa^2) = O(rho^4)$.]

Au-delà, le résidu est gouverné par la variance de $q$ : il s'annule pour un anneau (proposition B.3) et vaut, au premier ordre, $M (⟨q^2⟩ - ⟨q⟩^2)$ multipliée par un noyau en $d_a^(-6)$. Deux profils de même $⟨q⟩$ et de même variance sont indiscernables jusqu'à l'ordre $rho^6$.

== Existence et stabilité

*Existence.* La proposition A.5 s'applique sans changement : la mesure $mu$ du corollaire B.4 est portée par un disque ${abs(v) <= r}$ avec $r < 1$, donc $abs(c_n) <= C r^n$, et la perturbation en $1 \/ n^2$ sort de l'image. L'instabilité de la proposition A.6 subsiste aussi.

#theoreme-a(titre: [Tikhonov pour les disques uniformes])[Soit $cal(M)$ l'ensemble des configurations de $N$ disques uniformes $(a_j, M_j, rho_j)$ telles que $abs(a_j) >= a_min > 0$, $abs(a_j) + rho_j <= r < R$, $abs(arg a_j - arg a_k) >= delta > 0$ pour $j != k$, $rho_min <= rho_j <= rho_max$ et $M_min <= M_j <= M_max$. Le problème est bien posé au sens de Tikhonov sur $cal(M)$.]

#preuve[L'ensemble est compact (contraintes larges et bornées). L'application directe est continue (forme fermée de la proposition B.2, avec $d_a^2 - rho^2 >= (R - r)^2 > 0$) et injective par le théorème B.6, chaque disque uniforme étant déterminé par sa loi $nu$. On conclut comme pour le théorème A.8.]

Le module de continuité est bien plus mauvais que pour les sources ponctuelles. D'après la proposition B.9, deux disques de rayons $rho$ et $rho'$ ayant la même source apparente produisent des signaux distants de $O(abs(rho^4 - rho'^4))$. Pour un bruit d'amplitude $epsilon$, l'erreur sur le rayon est donc au mieux de l'ordre de $epsilon^(1\/4)$ près de $rho = 0$, contre $epsilon$ pour la position apparente.

= Calculs détaillés <annexe>

== Prony : coefficients de Fourier des mesures <annexe-prony>

Avec le centre du cercle à l'origine, les capteurs en $R e^(i t)$ et une source en $z_i = rho_i e^(i theta_i)$, $rho_i < R$, le noyau en $1 \/ r^2$ se développe en série de Fourier (c'est le noyau de Poisson du disque) :
$ 1 / abs(R e^(i t) - z_i)^2 = 1 / (R^2 - rho_i^2) sum_(n in ZZ) (rho_i / R)^abs(n) e^(i n (t - theta_i)) . $
Le coefficient d'ordre $n >= 0$ de la source $i$ vaut donc $I_i \/ (R^2 - rho_i^2) dot (rho_i e^(-i theta_i) \/ R)^n = w_i u_i^n$, avec $u_i = overline(z_i) \/ R$ et $w_i = I_i \/ (R^2 - rho_i^2)$. Les contributions des sources s'additionnent, d'où $c_n = sum_i w_i u_i^n$. Avec $K$ capteurs, la transformée de Fourier discrète replie sur $c_n$ les coefficients d'ordre $n + K$, $n + 2K$, etc. : c'est le repliement évoqué dans la garantie de la méthode.

== Le critère BIC <annexe-bic>

Soit $J$ la matrice $K times 3N$ des dérivées du modèle divisé par le bruit, $J_(k j) = partial_(theta_j) Phi_theta (s_k) \/ sigma_k$, et $H = J^top J$. Autour du minimum $hat(theta)_N$,
$ chi^2(theta) approx chi^2(hat(theta)_N) + (theta - hat(theta)_N)^top H (theta - hat(theta)_N) . $
L'intégrale $p(y | N) = integral p(y | theta) thin pi(theta) dif theta$ devient gaussienne (approximation de Laplace) :
$ p(y | N) approx e^(-chi^2(hat(theta)_N) \/ 2) thin pi(hat(theta)_N) thin (2 pi)^(3N \/ 2) abs(H)^(-1\/2) . $
$H$ est une somme de $K$ termes, un par capteur, donc $log abs(H) approx 3N log K$. En prenant $-2 log$ et en négligeant les termes d'ordre 1, on obtient $C(N) = chi^2(hat(theta)_N) + 3N log K$.

== Forme duale du score de transport <annexe-transport>

La quantité $E_R$ de @eq:transport admet la forme duale
$ E_R (mu, hat(mu)) = sup { integral f upright(d) (mu - hat(mu)) : abs(f) <= R, op("Lip")(f) <= 1 } , $
qui en fait la norme de Kantorovich–Rubinstein de $mu - hat(mu)$ @lellmann2014, un cas particulier du transport optimal non équilibré.
