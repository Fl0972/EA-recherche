// Rapport — exemple d'utilisation du modèle polytechnique en Typst.
// Le contenu ci-dessous ne sert qu'à montrer chaque élément de mise en page :
// remplace-le par ton texte.
//
// Compiler en local :  typst compile --font-path fonts main.typ
// Sur typst.app : importer tout le dossier (template.typ, assets/, fonts/, biblio.bib).

#import "template.typ": *

#show: rapport.with(
  titre: "Localiser des sources faibles à côté d'une source intense",
  sous-titre: "Un problème inverse de localisation de sources radioactives. Rapport intermédiaire",
  auteurs: ("Florian Guillaumey", "Solal Benhaim", "Cyril Flury-herard"),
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

Ce problème présente des difficultés à la fois théoriques et pratiques. Sur le plan théorique, l'existence et l'unicité de la solution ne sont pas acquises, et une méthode de reconstruction doit s'accompagner de garanties de succès et d'une analyse de sa précision. Sur le plan pratique, le problème est mal conditionné : de faibles perturbations des mesures peuvent entraîner de fortes erreurs sur les sources. Le bruit est en outre dominé par la source centrale : son signal peut être retranché puisqu'il est connu, mais pas les fluctuations qu'il induit, si bien que le rapport signal sur bruit des sources recherchées est faible.

De plus contrairement aux travaux sur des sources d'intensité sinusoïdale, où la dimension temporelle rend le problème bien posé, notre signal est constant : toute l'information vient de la répartition spatiale des capteurs. Pour finir la décroissance en $1\/r^2$ rend le modèle non linéaire et très lisse vu de loin, ce qui rend difficile la séparation de sources proches. Nous abordons ce problème avec trois familles de méthodes : algébriques (Prony), parcimonieuses (BLASSO) et statistiques (vraisemblance).

Après l'état de l'art, nous présentons la méthode de l'industriel et nos trois méthodes de reconstruction, puis nous les comparons sur des simulations reproduisant le dispositif du projet. Nous terminons par des pistes d'amélioration pour la seconde moitié du projet.
#pagebreak()


= État de l'art

Retrouver des sources à partir de mesures faites à distance est un problème classique, étudié dans plusieurs domaines. Nous présentons les trois familles d'approches dont viennent nos méthodes, puis ce qui reste ouvert.

== Localiser des sources radioactives

*La tomographie par émission.* En imagerie médicale, on reconstruit la répartition d'un produit radioactif dans le corps à partir de comptages de particules. L'approche de référence découpe l'espace en petites cases et cherche l'intensité de chaque case qui explique le mieux les mesures @shepp1982. C'est le même principe que le nôtre, dans un cadre plus favorable : les détecteurs entourent le patient, ils sont très nombreux, et aucune source ne domine les autres. Avec nos quelques dizaines de capteurs, un découpage fin du hangar donnerait plus de cases que de mesures, et plusieurs images expliqueraient les mêmes données : il faudrait ajouter des capteurs, ou supposer, comme nos méthodes, que les sources sont peu nombreuses.

*Le démantèlement de Fukushima Daiichi.* Il pose un problème voisin : localiser des débris de combustible qui émettent des neutrons. Sugaya et al. @sugaya2017 calculent la réponse des détecteurs par une simulation du trajet des neutrons à travers un mur de béton, mais ils ne cherchent que les intensités : la position des sources est supposée connue. Dumazert et al. @dumazert2020 déplacent un petit détecteur sous l'eau, juste au-dessus des débris, et retrouvent l'activité de cases de 5 cm de côté ; plus le comptage est long, plus la localisation est fine. Leur détecteur passe tout près de chaque source, leurs sources ont la même intensité, et aucune ne domine les autres. Dans ces deux travaux, les positions possibles sont fixées à l'avance et le problème devient linéaire ; nous cherchons au contraire les positions elles-mêmes, et leur nombre.

*Les approches par sources ponctuelles.* Lorsqu'il n'y a que quelques sources, il est plus naturel de chercher directement leurs positions et leurs intensités. En détection de rayonnement, Hellfeld et al. @hellfeld2019 ajoutent les sources une à une, tant que chaque nouvelle source explique nettement mieux les mesures : c'est le principe de notre méthode ML + BIC. Leur détecteur se déplace toutefois dans la scène et peut s'approcher des sources, alors que nos capteurs sont fixes et que la source centrale impose son bruit à toutes les mesures.

== Lire les sources dans les mesures : la méthode de Prony

Quand les capteurs sont répartis sur un cercle, on peut décomposer les mesures en série de Fourier, et chaque source y laisse une signature très simple. Un calcul algébrique permet alors de lire directement le nombre de sources, leurs positions et leurs intensités : c'est la méthode de Prony @prony1795. Elle a été conçue pour des signaux mesurés à intervalles réguliers, comme en analyse spectrale ; chez nous, cette structure n'apparaît que parce que les capteurs sont sur un cercle et que nous modélisons la mesure en $1 \/ r^2$. Elle est exacte sans bruit et instantanée, mais très sensible au bruit, et ses variantes plus robustes, comme la méthode du faisceau de matrices, demandent elles aussi des capteurs régulièrement répartis sur un cercle. Ces travaux n'envisagent pas de source qui écrase les autres : chez nous, la source centrale, placée au centre du cercle, ne laisse aucune trace dans ces coefficients, sauf le premier, mais son bruit les affecte tous.

== Chercher peu de sources : la super-résolution

Une autre idée consiste à chercher, parmi toutes les répartitions de sources compatibles avec les mesures, la plus simple, c'est-à-dire celle qui utilise le moins d'intensité au total. Ce problème, appelé BLASSO, a un grand avantage : il est convexe, donc sans faux minimum, et le nombre de sources en découle naturellement. La théorie garantit que les vraies sources sont retrouvées si elles sont assez éloignées les unes des autres et assez intenses par rapport au bruit @duval2015. Ces garanties ont cependant été établies pour des mesures de Fourier, le plus souvent en dimension un, et elles ne disent rien de l'écart d'intensité entre les sources, qui est notre principale difficulté. L'algorithme de Frank–Wolfe glissant @denoyelle2020 résout ce problème pour n'importe quelle disposition de capteurs et n'importe quelle loi de mesure : c'est notre deuxième méthode.

== Le point de vue statistique

Si l'on connaît la loi du bruit, la meilleure estimation est celle qui rend les mesures observées les plus probables : c'est le maximum de vraisemblance. Pour choisir le nombre de sources, le critère BIC @schwarz1978 compare les modèles à une, deux, trois sources, etc., en faisant payer chaque source ajoutée. Ce critère repose sur une approximation valable quand chaque source est bien visible dans les mesures ; pour une source très faible, cachée par la source centrale, elle devient fragile. Enfin, la borne de Cramér–Rao donne la meilleure précision qu'une méthode puisse atteindre : elle sert de référence pour juger nos résultats.

== Ce qui reste ouvert

Nos trois méthodes viennent de ces trois familles : Prony des méthodes algébriques, le Frank–Wolfe de la super-résolution, ML + BIC de l'approche statistique. En revanche, aucun des travaux que nous avons lus ne traite vraiment notre difficulté principale : retrouver des sources faibles à côté d'une source centrale très intense.

Cette difficulté se retrouve pourtant dans d'autres domaines, par exemple en astronomie, pour apercevoir une planète tout près de son étoile. Trois enseignements s'en dégagent. D'abord, des capteurs qui comptent des particules voient le bruit de la source forte croître comme la racine de son intensité : la plus petite source détectable se calcule à partir de ce bruit @currie1968, et elle diminue quand on mesure plus longtemps. Ensuite, la source forte n'est jamais connue parfaitement : une erreur d'un pourcent sur son intensité laisse un résidu aussi grand qu'une source cent fois plus faible ; il vaut donc mieux la réestimer en même temps que les autres que la soustraire telle quelle. Enfin, c'est près de la source forte que la difficulté est la plus grande, là où les signaux se confondent.

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *Pistes pour la seconde moitié du projet.*
  + *Un bruit plus réaliste* : les capteurs comptent des particules, ce que décrit mieux une loi de Poisson que le bruit gaussien utilisé jusqu'ici.
  + *Une physique plus réaliste* : tenir compte des murs et des protections du hangar, qui atténuent le rayonnement, en calculant la réponse des capteurs par simulation comme à Fukushima @sugaya2017 @dumazert2020.
  + *Mieux placer les capteurs* : nos résultats montrent que leur disposition compte plus que la méthode ; on peut chercher les positions qui apportent le plus d'information.
  + *Des sources étendues* : modéliser des dépôts répartis sur une surface, et non plus des points.
  + *Passer en trois dimensions* : les sources ne sont pas toutes au sol, et des capteurs placés à différentes hauteurs apporteraient une information que le plan seul ne donne pas.
]

#pagebreak()


= Méthodes implémentées

==  Cadre <sec:cadre>




*Dispositif.* Le hangar est modélisé par le domaine plan $D = [0, 10] times [0, 20]$. Il contient un nombre inconnu $N$ de sources ponctuelles de plutonium ; la source $i$ est caractérisée par sa position $z_i in D$ et son intensité $I_i > 0$. On regroupe ces $3N$ inconnues dans le vecteur de paramètres $theta = (z_1, I_1, dots, z_N, I_N)$. Une source supplémentaire, connue et très intense, occupe le centre $c = (5, 10)$ du hangar : dans le cadre du projet, elle est 100 fois plus intense qu'une source recherchée moyenne : $I_c = 100 S \/ N$, où $S = 100$ est l'intensité totale des sources recherchées. Les mesures sont fournies par $K = 64$ capteurs, placés en des points $s_1, dots, s_K$ régulièrement répartis sur le cercle de centre $c$ et de rayon $R$, qui passe par les coins de $D$. Nous étudions aussi une seconde disposition, où ce cercle est complété par une grille de capteurs à l'intérieur du hangar (576 capteurs au total).

*Modèle de mesure.* Le signal reçu d'une source décroît comme l'inverse du carré de la distance : une source d'intensité unité placée en $z$ produit au point $s$ le signal
$ phi(s, z) = 1 / norm(s - z)^2 . $
Les contributions des sources s'additionnent, si bien que, une fois retirée la contribution connue de la source centrale, le capteur $k$ mesure en l'absence de bruit
$ Phi_theta (s_k) = sum_(i=1)^N I_i thin phi(s_k, z_i) . $ <eq:modele>

*Bruit.* Le bruit est modélisé en trois temps : ce que compte le capteur, ce qu'on retire de sa mesure, et ce qu'il sait de son propre bruit.

_Comptage._ Un capteur compte les désintégrations qu'il reçoit. Pendant la mesure, son nombre de coups $n_k$ suit une loi de Poisson de moyenne $a Phi_k$, où $Phi_k$ est le signal total reçu par le capteur, *source centrale comprise*, et $a$ l'exposition (temps de mesure fois rendement du détecteur). Le capteur lit $y_k^"brut" = n_k \/ a$, de moyenne $Phi_k$ et de variance $Phi_k \/ a$. Avec des centaines de milliers de coups, la loi de Poisson est très proche d'une loi gaussienne :
$ y_k^"brut" approx Phi_k + sqrt(Phi_k \/ a) thin epsilon_k , $ <eq:bruit>
où les $epsilon_k$ sont des variables gaussiennes centrées réduites indépendantes. Ce sont les variances des sources qui s'additionnent : le bruit croît comme la racine du signal reçu.

_Retrait de la source centrale._ La source centrale est connue : on retire son signal de la mesure, $y_k = y_k^"brut" - I_c thin phi(s_k, c)$. On ne peut pas retirer son bruit : la mesure exploitée $y_k$ ne contient plus que le signal des sources cherchées, mais avec le bruit de tout ce que le capteur a reçu, dominé par la source centrale dès qu'elle est intense.

_Ce que chaque capteur sait de son bruit._ L'écart type du bruit du capteur $k$ s'estime à partir de sa seule mesure brute : $sigma_k = sqrt(y_k^"brut" \/ a)$. Il suffit de connaître l'exposition $a$, pas les sources. Ce sont ces $sigma_k$ que nos méthodes utilisent.

_Niveau de bruit._ On règle l'exposition par le *niveau de bruit* $sigma$, bruit relatif d'un capteur du cercle : $a = 1 \/ (sigma^2 Y_"ref")$, où $Y_"ref" = 50 S \/ R^2$ est le signal sur le cercle d'une source centrale de référence $I_c = 50 S$. Nous prenons $sigma = 1","6 dot 10^(-3)$ : un capteur du cercle compte alors environ $4 dot 10^5$ coups venant de la source centrale. Diviser $sigma$ par 10 revient à mesurer 100 fois plus longtemps.

_Ce que le modèle laisse de côté._ L'approximation gaussienne cesse d'être valable pour une mesure très courte, de quelques coups seulement. Seul le bruit de comptage est modélisé : d'autres erreurs d'un capteur réel (étalonnage, bruit de fond) s'ajouteraient à $sigma_k^2$, sans changer les méthodes.

*Où est le bruit ?* La mesure brute est dominée par la source centrale, si bien que $sigma_k approx sqrt(I_c \/ a) \/ norm(s_k - c)$ : le bruit est concentré près du centre du hangar (@fig:bruit-carte a). Une source d'intensité $I$ en $z$ envoie au capteur $k$ le signal $I \/ norm(s_k - z)^2$, d'où le rapport signal sur bruit
$ "RSB"_k approx I sqrt(a / I_c) dot norm(s_k - c) / norm(s_k - z)^2 . $
On en tire trois conséquences. Le bruit ne croît que comme la racine de la source centrale : la multiplier par dix multiplie le bruit par 3. Un capteur est d'autant plus utile qu'il est loin du centre et près de la source cherchée. Enfin, sur un capteur du cercle aussi éloigné de la source que du centre, $"RSB" = I \/ (sigma sqrt(50 S I_c))$ : dans le cadre du projet, il vaut environ 9 pour une source seule ($I = S$) et 4 pour une source d'intensité moyenne parmi quatre ($I = S \/ 4$), qui émerge à peine du bruit.

#figure(
  image("images/fig_bruit_carte.png", width: 100%),
  caption: [Où est le bruit, dans le cadre du projet ($sigma = 1","6 dot 10^(-3)$, $I_c = 50 S$). (a) Écart type du bruit de chaque capteur (cercle et grille), dû à la source centrale (étoile). (b, c) Précision atteignable sur la position d'une source d'intensité 25 placée en chaque point du hangar (borne de Cramér–Rao, en unités du hangar ; elle est divisée par 4 pour une source d'intensité 100), avec le cercle seul puis le cercle + la grille. Aucune méthode n'intervient : c'est ce que permettent les mesures. Courbes : précision de 0,01 et 0,1.],
) <fig:bruit-carte>

La @fig:bruit-carte b, c montre ce que ce bruit permet au mieux, quelle que soit la méthode. Avec le cercle seul, la précision se dégrade vers le centre, là où la source est loin de tous les capteurs et noyée dans le bruit de la source centrale. Avec la grille, un capteur est toujours proche de la source : la précision atteint le millième presque partout, sauf tout près de la source centrale. C'est ce que retrouvent les résultats : les sources manquées par le cercle sont autour du centre, et la grille les fait apparaître.

*Problème inverse.* Il s'agit d'estimer le nombre de sources $N$ et les paramètres $theta$ à partir des seules mesures $y_1, dots, y_K$. Pour un nombre de sources fixé, on cherche les sources qui expliquent le mieux les mesures, c'est-à-dire qui minimisent l'écart entre mesures et modèle :

$ hat(theta) = op("arg min")_(theta) thin sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 quad "sous les contraintes" z_i in D, thin I_i >= 0 . $ <eq:probleme>


*Ce que les méthodes font du bruit.* Dans @eq:probleme, chaque écart est divisé par $sigma_k$ : il est compté en nombre d'écarts types, et chaque capteur pèse selon sa fiabilité. Un écart de 10 coups compte peu sur un capteur qui en reçoit un million, beaucoup sur un capteur qui en reçoit cent. Toutes nos méthodes n'utilisent pas cette pondération (@tab:bruit-methodes), et c'est ce qui les distingue le plus dans les résultats.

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

_Trois difficultés distinguent ce problème d'un simple ajustement de courbe. Le nombre de sources $N$ est inconnu, et le critère @eq:probleme décroît toujours lorsqu'on ajoute des sources : il faut donc un critère supplémentaire pour le choisir. Le modèle @eq:modele est linéaire en les intensités mais non linéaire en les positions, de sorte que le critère admet en général plusieurs minima locaux. Enfin, le signal en $1 \/ r^2$ varie lentement vu depuis le cercle de capteurs : deux sources proches produisent des mesures presque identiques, et leur séparation devient impossible dès que le bruit est trop fort._


== Descente de gradient

Comme vous l'avez compris, nous cherchons un minimum : la solution la plus classique, et celle qui vient directement en tête, est une simple descente de gradient sur la fonction coût. C'est d'ailleurs ce que l'industriel a implémenté, et c'est l'une des méthodes auxquelles nous comparerons les nôtres.

*Idée.* On fixe le nombre de sources $N$, que l'on suppose connu, et on part d'une position initiale $theta_0$. À chaque pas, on fait un petit déplacement dans la direction où le critère descend le plus vite, c'est-à-dire l'opposé du gradient, jusqu'à ce que plus rien ne bouge. L'industriel utilise l'écart quadratique non pondéré, où tous les capteurs comptent autant :
$ L(theta) = 1/2 sum_(k=1)^K (Phi_theta (s_k) - y_k)^2 . $ <eq:perte-industriel>

*Résolution.* Le gradient se calcule à la main à partir du modèle @eq:modele :
$ (partial L) / (partial I_i) = sum_k r_k thin phi(s_k, z_i), quad (partial L) / (partial z_i) = sum_k r_k thin I_i thin (2 (s_k - z_i)) / norm(s_k - z_i)^4 , $
où $r_k = Phi_theta (s_k) - y_k$ est le résidu du capteur $k$. On le recalcule à chaque pas, et on reste dans le domaine physique en projetant : les positions sont ramenées dans $D$ et les intensités négatives remises à 0.

*Algorithme.* On part de $N$ positions tirées au hasard dans $D$ et d'intensités égales, puis on répète :
+ *Direction.* Calculer le gradient $nabla L(theta)$.
+ *Pas.* Choisir le pas $eta$ par retour en arrière (règle d'Armijo) : on part d'un grand pas et on le divise par deux jusqu'à ce que le critère baisse suffisamment.
+ *Mise à jour.* $theta <- "proj"_(D, I >= 0) (theta - eta thin nabla L(theta))$.
+ *Arrêt.* Quand le gradient devient négligeable, ou après un nombre maximal d'itérations (20 000 dans nos tests).

*Garantie.* Avec la règle d'Armijo, le critère baisse à chaque pas et la méthode converge vers un point stationnaire, c'est-à-dire un minimum *local*. Près de ce minimum, l'erreur est multipliée à chaque pas par environ $1 - 1\/kappa$, où $kappa = lambda_max \/ lambda_min$ est le conditionnement de la hessienne : il faut de l'ordre de $kappa log(1\/epsilon)$ itérations pour atteindre une précision $epsilon$.

*Limitations.*
- *Le nombre de sources doit être connu à l'avance* : la méthode ne l'estime pas.
- *Minimum local seulement* : le critère n'est pas convexe en les positions, et le résultat dépend du point de départ.
- *Mauvais conditionnement* : le gradient par rapport à $z_i$ est proportionnel à $I_i$, donc une source $x$ fois plus faible que les autres rend le critère environ $x^2$ fois plus plat dans sa direction. $kappa$ explose, et la convergence devient extrêmement lente.
- *Sources éteintes* : si la projection met une intensité à 0, le gradient par rapport à sa position s'annule, et cette source ne bouge plus jamais.
- *Pas de pondération par le bruit* : avec des capteurs proches des sources, quelques capteurs dominent le critère, qui se couvre de minima locaux.

\

Cette méthode présente donc de nombreuses limites, et nous verrons en @sec:resultats qu'elle échoue dès deux sources. Nous présentons maintenant des méthodes qui estiment simultanément le nombre de sources $N$, et qui sont plus fiables.

 
== Méthode de Prony

*Idée.* Quand les capteurs sont régulièrement répartis sur un cercle, on peut voir les mesures comme une fonction de l'angle du capteur et les décomposer en série de Fourier. Chaque source y laisse une signature très simple : ses coefficients forment une suite géométrique, dont la raison donne la position de la source et le premier terme son intensité. Retrouver les sources revient alors à démêler $N$ suites géométriques mélangées, un problème algébrique classique que résout la méthode de Prony @prony1795.

*Pourquoi des suites géométriques* (calculs sautés). On place le centre du cercle à l'origine du plan complexe : les capteurs sont en $s_k = R e^(i t_k)$, avec $t_k = 2 pi k \/ K$, et les sources en $z_i = rho_i e^(i theta_i)$, avec $rho_i < R$. Le noyau en $1 \/ r^2$ se développe en série de Fourier (c'est le noyau de Poisson du disque) :
$ 1 / abs(R e^(i t) - z_i)^2 = 1 / (R^2 - rho_i^2) sum_(n in ZZ) (rho_i / R)^abs(n) e^(i n (t - theta_i)) . $
Les coefficients de Fourier des mesures, $c_n = 1/K sum_k y_k e^(-i n t_k)$, valent donc
$ c_n = sum_(i=1)^N w_i u_i^n, quad u_i = overline(z_i) / R quad ("position"), quad w_i = I_i / (R^2 - rho_i^2) quad ("intensité") . $
Chaque source contribue par la suite géométrique $w_i u_i^n$. Comme $abs(u_i) = rho_i \/ R < 1$, cette suite s'éteint d'autant plus vite que la source est proche du centre.

*Algorithme.* À partir des mesures $y_1, dots, y_K$ :
+ *Coefficients.* Calculer $c_0, dots, c_(2M-1)$ par transformée de Fourier discrète, avec $M >= N$.
+ *Nombre de sources.* Former la matrice de Hankel $H = [c_(m+k)]_(0 <= m, k < M)$. Sans bruit, elle a exactement $N$ valeurs singulières non nulles, une par source. Avec du bruit, toutes deviennent non nulles : il faut un *seuil*, sans quoi on verrait des sources partout, mais un seuil fixe élimine aussi les sources faibles quand il n'y a pas de bruit. Nous fixons donc le seuil par le bruit lui-même : on simule le bruit seul des capteurs (écarts types $sigma_k$ estimés à partir des mesures), on forme sa matrice de Hankel, et le seuil est le quantile à 99 % de sa plus grande valeur singulière. Par l'inégalité de Weyl, le bruit seul ne crée alors une fausse source qu'une fois sur cent. Sans bruit, le seuil tombe à $10^(-12)$ fois la plus grande valeur singulière, la précision du calcul.
+ *Positions.* Les $u_i$ sont les racines du polynôme $p(x) = product_i (x - u_i) = x^N + sum_(k < N) a_k x^k$. Ses coefficients vérifient $c_(m+N) + sum_(k < N) a_k c_(m+k) = 0$ pour tout $m$ : on les obtient par moindres carrés sur ce système linéaire, on calcule les racines $u_i$, puis $z_i = R thin overline(u_i)$.
+ *Intensités.* Les poids $w_i$ résolvent par moindres carrés le système linéaire $c_n = sum_i w_i u_i^n$, puis $I_i = w_i (R^2 - rho_i^2)$.

*Garantie.* Si les coefficients $c_n$ sont exacts, la reconstruction est exacte (nombre de sources, positions et intensités) dès $K >= 4N - 1$ capteurs équirépartis. En pratique, deux effets s'y ajoutent même sans bruit. Avec $K$ capteurs, chaque $c_n$ calculé contient aussi une part des coefficients d'ordre élevé (repliement), d'autant plus grande que les sources sont proches du cercle. Et une source proche du centre ou d'une autre source laisse une valeur singulière très faible : à 10 sources, de l'ordre de $10^(-8)$ fois la plus grande. Avec un seuil de $10^(-12)$, Prony retrouve encore 99 % des sources dans ce cas. Le calcul est direct, sans itération : environ 1 ms.

*Limitations.*
- *Géométrie imposée* : la structure en suites géométriques n'existe que pour des capteurs régulièrement répartis sur un cercle et une mesure en $1 \/ r^2$. Avec d'autres capteurs (grille, hauteurs différentes) ou une physique plus réaliste, la méthode ne s'applique plus, et elle ne peut pas profiter de capteurs supplémentaires.
- *Très sensible au bruit* : l'information sur une source décroît comme $(rho_i \/ R)^n$, alors que le bruit est le même sur tous les coefficients. Seuls les premiers coefficients sont exploitables, et il en faut environ $2N$ ; les sources proches du centre disparaissent les premières.
- *Sources faibles perdues, à cause du seuil* : la valeur singulière associée à une source est proportionnelle à son intensité, et elle est d'autant plus petite que la source est proche du centre (sa suite $u_i^n$ s'éteint vite) ou d'une autre source. Une source faible et éloignée du cercle passe donc sous le seuil et n'est pas comptée. Sans bruit, le seuil est quasi nul et la méthode reste exacte ; avec du bruit, le seuil doit dépasser le niveau du bruit, fixé par la source centrale, et ces sources sont perdues quel que soit le réglage. La source centrale, elle, ne contribue qu'à $c_0$, mais son bruit touche tous les coefficients.
- *Pas de pondération par le bruit* : tous les coefficients comptent autant, alors que les capteurs proches de la source centrale sont bien plus bruités que les autres.

Instantanée mais fragile, la méthode de Prony peut surtout servir de point de départ à des méthodes plus précises.

== Frank–Wolfe / BLASSO 


*Idée.* Au lieu de chercher $N$ et les positions minimisant @eq:probleme (ce qui est très difficile, car le problème n'est pas convexe), on cherche une distribution de sources, représentée sous la forme d'une mesure $mu = sum_i I_i thin delta_(z_i)$ qui minimise un critère *convexe* :
$ min_(mu >= 0) thin 1/2 sum_(k=1)^K (y_k - sum_i I_i thin phi(s_k, z_i))^2 + lambda sum_i I_i . $ <eq:blasso>
$lambda$ est le « prix » d'une unité d'intensité (nous utilisons la norme TV) : une source n'est gardée que si elle explique assez de signal pour le payer. $N$ découle de cette minimisation. On résout ce problème par une variante de l'algorithme de Frank–Wolfe @denoyelle2020.

\

*Résolution.* On pose le résidu $r_k = y_k - sum_i I_i thin phi(s_k, z_i)$, et
$ eta(z) = 1/lambda sum_k phi(s_k, z) thin r_k , $
la ressemblance entre le résidu et le signal d'une source placée en $z$. Nous nommons critère la fonctionnelle que nous voulons minimiser dans @eq:blasso. Ajouter une petite source $epsilon$ en $z$ change le critère de $epsilon lambda (1 - eta(z))$ : si $eta(z) > 1$, ajouter une source en $z$ fait baisser le critère ; si $eta <= 1$ partout, plus rien ne l'améliore, et comme le problème est convexe, on est au minimum global.

\ 

*Algorithme.* On part de zéro source ($r = y$) et on répète :
+ *Où ajouter ?* On cherche le maximum $z^star$ de $eta$ (grille fine du domaine, puis affinage). C'est là que le résidu ressemble le plus à une source, donc là qu'un ajout fait le plus baisser le critère.
+ *Faut-il ajouter ?* Si $eta(z^star) <= 1$, aucune source ne paie plus son prix : on s'arrête, la solution est certifiée optimale et $N$ est le nombre de sources placées.
+ *Ajouter.* Sinon, on place une source en $z^star$ et on recalcule toutes les intensités, positions fixées. À positions fixées, le problème est convexe en $I$ et se résout exactement. 
+ *Glisser.* On ajuste ensemble positions et intensités par descente de gradient. Ce n'est pas convexe en $z$, mais on part de très près : c'est une correction locale.
+ *Nettoyer.* On supprime les sources d'intensité nulle, on fusionne celles qui se superposent, et on revient en 1 avec le nouveau résidu.
À la fin, on recalcule les intensités sans pénalité (débiaisage), car $lambda$ les a tirées vers le bas.

*Remarque.* En pratique, comme dans @eq:probleme, mesures et signatures sont divisées par $sigma_k$, et $lambda = 1","5 sqrt(K)$ : une source n'est ajoutée que si elle explique plus de signal que le bruit seul n'en produit. Nous devons aussi remplacer $phi(z)$ par $phi(z) \/ norm(phi(z))$. Sinon les sources près des capteurs, qui donnent 215 fois plus de signal, ont toujours $eta > 1$, et des sources parasites apparaissent aux coins.

*Garantie* (Duval et Peyré @duval2015). Succès exact si les $3N$ colonnes $phi(z_i), partial_x phi(z_i), partial_y phi(z_i)$ sont indépendantes (il faut $K >= 3N$) et si le certificat idéal reste sous 1 hors des sources.

*Limitations.* Le résultat dépend du paramètre $lambda$, à régler selon le niveau de bruit : trop petit, des sources parasites apparaissent près des vraies ; trop grand, les sources faibles sont perdues. La pénalité biaise aussi les intensités vers le bas, d'où le débiaisage final, et la méthode décroche quand le bruit devient fort ($sigma gt.tilde 2 dot 10^(-3)$) dû au fait que les hypothèses ne sont plus vérifiées. 

== ML + BIC
*Idée.* On sépare les deux questions que le Frank–Wolfe mélange dans $lambda$ : où sont les sources (maximum de vraisemblance, sans pénalité) et combien il y en a (critère BIC @schwarz1978, sans paramètre à régler). Les deux découlent de la loi $p(y | dot)$ des mesures.

*D'où vient le $chi^2$.* D'après le modèle de bruit, $y_k tilde cal(N)(Phi_theta (s_k), sigma_k^2)$, indépendamment pour chaque capteur. La vraisemblance est donc
$ p(y | theta) = product_(k=1)^K 1 / (sqrt(2 pi) thin sigma_k) exp(-1/2 ((y_k - Phi_theta (s_k)) / sigma_k)^2) prop e^(-chi^2(theta) \/ 2), quad chi^2(theta) = sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 . $
Maximiser la vraisemblance revient donc exactement à résoudre @eq:probleme : on minimise l'écart aux mesures en unités de bruit, chaque capteur étant pondéré par sa fiabilité $1 \/ sigma_k$.

*D'où vient le BIC.* Pour choisir $N$, on calcule la probabilité des mesures s'il y a $N$ sources, toutes configurations confondues, avec un a priori $pi(theta)$ :
$ p(y | N) = integral p(y | theta) thin pi(theta) dif theta . $
Soit $J$ la matrice $K times 3N$ des dérivées du modèle blanchi, $J_(k j) = partial_(theta_j) Phi_theta (s_k) \/ sigma_k$, et $H = J^top J$. Autour du minimum $hat(theta)_N$, on a $chi^2(theta) approx chi^2(hat(theta)_N) + (theta - hat(theta)_N)^top H (theta - hat(theta)_N)$. L'intégrale est alors gaussienne :
$ p(y | N) approx e^(-chi^2(hat(theta)_N) \/ 2) thin pi(hat(theta)_N) thin (2 pi)^(3N \/ 2) abs(H)^(-1\/2) . $
$H$ est une somme de $K$ termes, un par capteur, donc $log abs(H) approx 3N log K$. En prenant $-2 log$ et en négligeant les termes d'ordre 1 :
$ C(N) = chi^2(hat(theta)_N) + 3N log K . $
Chaque source coûte $3 log K approx 12","5$ pour $K = 64$ : elle n'est gardée que si elle fait baisser $chi^2$ d'au moins cette valeur.

*Lien avec Cramér–Rao.* $H$ est aussi la matrice de Fisher du modèle. Près de la vérité, l'erreur de $hat(theta)$ a pour covariance $H^(-1)$, qui est la borne de Cramér–Rao : aucun estimateur sans biais ne fait mieux.

*Algorithme (glouton).* On ajoute les sources une à une, à l'endroit $z$ où le résidu $y_k - Phi_hat(theta) (s_k)$ ressemble le plus à la signature $phi(s_k, z)$, puis on réajuste tout $theta$ en résolvant @eq:probleme. On s'arrête quand $C(N)$ remonte, puis on retire les sources dont la suppression fait baisser $C$.

*Limitations.* L'ajustement de @eq:probleme n'est pas convexe : la méthode repose sur une bonne initialisation et peut s'arrêter dans un minimum local. Elle suppose connu le niveau de bruit $sigma_k$ de chaque capteur, et c'est la plus lente des trois, car chaque nombre de sources testé demande une optimisation complète.


== Évaluer une reconstruction <sec:mesure>

*Idée de départ.* Pour comparer les méthodes sur données simulées, il faut mesurer l'écart entre la reconstruction et les vraies sources en des termes utiles à l'opérateur : le plutonium manqué et les zones nettoyées pour rien. Les mesures classiques de recouvrement (indices de Dice, de Jaccard) ne sont pas adaptées à notre problème : au-delà d'un certain seuil, elles ne distinguent pas des erreurs de différentes magnitudes. Nous introduisons donc une mesure continue.

*Transport optimal non équilibré.* On représente les vraies sources et la reconstruction par deux mesures discrètes, $mu = sum_(k=1)^N I_k delta_(z_k)$ et $hat(mu) = sum_(j=1)^(hat(N)) hat(I)_j delta_(hat(z)_j)$, avec éventuellement $hat(N) != N$, et l'on pose
$ E_R (mu, hat(mu)) = min_(gamma >= 0) underbrace(sum_(k, j) gamma_(k j) abs(z_k - hat(z)_j), "déplacement") + R underbrace((sum_k I_k - sum_(k, j) gamma_(k j)), "plutonium manqué") + R underbrace((sum_j hat(I)_j - sum_(k, j) gamma_(k j)), "nettoyage inutile") $ <eq:transport>
sous les contraintes $sum_j gamma_(k j) <= I_k$ et $sum_k gamma_(k j) <= hat(I)_j$. Le plan $gamma$ apparie l'intensité vraie et l'intensité estimée : déplacer une unité coûte la distance parcourue, la créer ou la détruire coûte $R$, si bien que deux sources ne sont appariées qu'à moins de $2R$. Dans la littérature $E_R$ est la norme de Kantorovich–Rubinstein de $mu - hat(mu)$ @lellmann2014, de forme duale
$ E_R (mu, hat(mu)) = sup { integral f upright(d) (mu - hat(mu)) : abs(f) <= R, op("Lip")(f) <= 1 }, $
C'est un cas particulier du transport optimal non équilibré. Continue en position et en intensité, elle pèse chaque erreur par l'intensité concernée. On rapporte le score $E_R \/ (R sum_k I_k)$, qui vaut 0 pour une reconstruction parfaite et 1 si l'on n'annonce rien (@fig:lecture-score) ; il se calcule exactement par un petit programme linéaire.

#figure(
  image("images/fig_lecture_score.png", width: 100%),
  caption: [Intuition et lecture du score de transport ($R = 0","5$) sur trois reconstructions de sources dans le hangar. Score = manqué + en trop + déplacement qui sont les termes de @eq:transport normalisé.],
) <fig:lecture-score>

*Lecture du score.* 0 : reconstruction parfaite ; 1 : on n'a rien annoncé ; *au-delà de 1, la reconstruction est pire que de ne rien annoncer* : l'intensité placée à plus de $2R$ de sa vraie position est comptée deux fois, comme plutonium manqué et comme nettoyage inutile. Le score se décompose en trois parts : le *plutonium manqué* (part de l'intensité vraie non retrouvée), l'*intensité en trop* (intensité estimée qui ne correspond à rien, en part de l'intensité vraie) et le *déplacement* (distance moyenne de l'intensité appariée, divisée par $R$). Les sources estimées à moins de 0,1 l'une de l'autre sont regroupées en une seule.

*Pistes écartées.* Le taux de détection (part des sources retrouvées à moins de 0,1), analogue au rappel avec tolérance @sage2019, ignore les fausses sources et l'erreur sous le seuil. Les mesures qui apparient les sources une à une, comme OSPA et GOSPA @schuhmacher2008 @rahmathullah2017, comptent une source manquée sans égard à son intensité et sont discontinues.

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

*La descente échoue par conditionnement, ce que montre Gauss–Newton.* Soit $J$ la jacobienne des mesures par rapport aux paramètres (positions et intensités). Les valeurs propres de $J^top J$ donnent la courbure du critère dans chaque direction, et le conditionnement est leur rapport $kappa = lambda_max \/ lambda_min$. La descente avance selon le gradient $J^top r$ : quand $kappa$ est grand, elle zigzague pendant de l'ordre de $kappa$ itérations. Or une source $x$ fois plus faible que les autres rend le critère environ $x^2$ fois plus plat dans sa direction : $kappa$ croît comme $x^2$. Gauss–Newton utilise la même jacobienne, mais son pas $-(J^top J)^(-1) J^top r$ divise chaque direction par sa courbure : toutes avancent au même rythme, et sa vitesse ne dépend plus de $kappa$. À deux sources sur le cercle, il est exact là où la descente garde un score de 0,06 : c'est donc bien le conditionnement qui fait échouer la descente. À cinq sources, la descente fait pire que de ne rien annoncer (1,04), et même Gauss–Newton s'arrête parfois dans un minimum local (0,10).

*Avec la grille, la descente et Gauss–Newton restent bloqués dans des minima locaux*, juste à côté de leur point de départ. Ils ne se déplacent que de 0,3 à 0,7. Partie loin de la vraie source, la source estimée prédit un fort signal sur les capteurs de la grille voisins, qui ne mesurent presque rien : l'ajustement fait tomber son intensité presque à zéro, et le critère devient plat en position. Sans pondération par le bruit, ce piège existe dans chaque maille de la grille. Gauss–Newton y tombe aussi : ce n'est pas un problème de conditionnement, mais de critère. Les capteurs les plus proches de la source estimée dominent alors tout. ML + BIC et le Frank–Wolfe pondèrent chaque capteur par son bruit et placent chaque nouvelle source là où le résidu ressemble le plus à une source : ils évitent ce piège.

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


= Ouverture

#highlight[densité, temps de détection (réduire le bruit), modèle 3D, changer le prior du modèle une fois que l'on aura les résultats, noyau de Poisson pour la source, expliquer pourquoi cela ne marche pas si l'on ajoute plus de capteurs]

== Mesurer plus longtemps pour réduire le bruit
// Figure : images/fig_moyenne_captures.png = resultats/tests/moyenne_comparaison/figure_sans_precision.png
// (python main_test_moyenne.py, depuis la racine du dépôt).

Les capteurs peuvent mesurer pendant un temps donné. Si l'on fait la moyenne de $T$ mesures indépendantes d'une même configuration, l'écart type du bruit est divisé par $sqrt(T)$. Nous avons testé cette idée avec $sigma = 10^(-3)$, une source centrale $I_c = 100 S$, $T = 1$, 10 et 100 mesures, et 50 tirages par cas (@fig:moyenne, @tab:moyenne).

#figure(
  image("images/fig_moyenne_captures.png", width: 100%),
  caption: [Moyenne de $T$ mesures d'une même configuration ($sigma = 10^(-3)$, $I_c = 100 S$), 50 tirages par point. De haut en bas : part des sources détectées à moins de 0,5 puis de 0,1, et part des tirages où le nombre de sources $N$ est bien estimé. Traits pleins : cercle + grille ; pointillés : cercle.],
) <fig:moyenne>

#[
#set text(size: 9pt)
#figure(
  table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr),
    align: (left, center, center, center, center),
    stroke: none, inset: 4pt,
    table.hline(),
    table.header(
      [*Méthode, capteurs*], [$N = 2$], [$N = 4$], [$N = 6$], [$N = 10$],
    ),
    table.hline(stroke: 0.5pt),
    [*ML + BIC, grille*], [*100 → 100*], [*98 → 99*], [*99 → 100*], [*98 → 99*],
    [Frank–Wolfe, grille], [100 → 100], [95 → 98], [94 → 100], [91 → 99],
    [*ML + BIC, cercle*], [*76 → 93*], [*46 → 72*], [*33 → 53*], [*19 → 32*],
    [Frank–Wolfe, cercle], [50 → 91], [30 → 48], [19 → 32], [13 → 20],
    [Prony, cercle], [44 → 90], [28 → 57], [18 → 37], [11 → 21],
    table.hline(),
  ),
  caption: [Part des sources détectées à moins de 0,5 (en %), pour $T = 1$ → $T = 100$ mesures moyennées ; 50 tirages par case.],
) <tab:moyenne>
]

*Mesurer plus longtemps améliore les résultats.* Toutes les méthodes détectent plus de sources. ML + BIC reste la meilleure méthode.

*Mais cela ne règle pas l'estimation du nombre de sources.* Sur le cercle, même avec 100 mesures, $N$ n'est bien estimé que dans moins de 60 % des tirages dès $N = 4$, et presque jamais à $N = 10$. Avec la grille, le Frank–Wolfe ne fait pas mieux avec 100 mesures qu'avec une seule (62 % à $N = 4$, 18 % à $N = 10$). Réduire le bruit ne suffit donc pas : l'estimation de $N$ est la vraie limite, et il faudra approfondir ce point.

== Affiner ML + BIC : l'a priori et le calcul du BIC

*Nous avons supposé un a priori uniforme.* ML + BIC n'utilise aucune connaissance préalable sur les sources : toutes les positions du hangar sont jugées également probables, de même que toutes les intensités positives et tous les nombres de sources. L'a priori intervient à deux moments du calcul.

+ *Pour placer les sources, à $N$ fixé.* Avec un a priori $pi(theta)$, la meilleure estimation est celle qui maximise $p(y | theta) thin pi(theta)$, c'est-à-dire qui minimise
  $ chi^2(theta) - 2 log pi(theta) . $
  Avec un a priori uniforme, le second terme est constant : il ne reste que $chi^2$, et l'on retrouve exactement le maximum de vraisemblance utilisé dans nos calculs.
+ *Pour choisir $N$.* L'a priori apparaît dans l'intégrale $p(y | N) = integral p(y | theta) thin pi(theta) dif theta$, à travers le facteur $pi(hat(theta)_N)$, ainsi que dans la probabilité $p(N)$ de chaque nombre de sources. Avec un a priori uniforme, ces termes ne dépendent presque pas de la configuration, et le BIC les néglige.

Un a priori plus réaliste pourrait donc améliorer l'estimation. Par exemple, les sources peuvent se trouver plus souvent dans certaines zones du hangar ou le long des murs ; leurs intensités peuvent suivre une loi connue ; le nombre de sources attendu peut être connu à l'avance. Ces informations dépendent du terrain : *il nous faut davantage de contexte et d'informations de la part de l'industriel* pour construire un a priori pertinent.

*Le BIC est une estimation grossière de l'intégrale.* Pour obtenir le critère $C(N) = chi^2(hat(theta)_N) + 3N log K$, nous avons fait deux approximations successives dans le calcul de $p(y | N)$.

+ *L'approximation gaussienne autour du minimum* (approximation de Laplace). Elle suppose que $p(y | theta)$ a un seul pic, de forme gaussienne. C'est faux quand deux sources sont proches, ou quand une source est faible et donc mal localisée. C'est faux aussi quand une source touche les bornes du problème : bord du hangar, ou intensité nulle.
+ *L'approximation $log abs(H) approx 3N log K$.* Elle remplace le vrai volume du pic par une valeur moyenne qui ne dépend que du nombre de capteurs. Or $H$ dépend fortement de la géométrie et des intensités : dans le cas à deux sources, son conditionnement passe de $7 dot 10^3$ à $4 dot 10^5$ quand l'une devient cent fois plus faible que l'autre.

On peut affiner ce calcul en deux étapes. D'abord, garder les termes négligés par le BIC : calculer exactement $abs(H) = abs(J^top J)$, que nous savons déjà calculer, et conserver $pi(hat(theta)_N)$. Ensuite, si nécessaire, calculer l'intégrale numériquement, par échantillonnage de Monte-Carlo ou par une méthode MCMC. Cela coûterait plus de calcul, mais pourrait améliorer l'estimation du nombre de sources, qui est aujourd'hui la principale limite de nos méthodes.



#bibliography("biblio.bib", title: "Références", style: "ieee")
