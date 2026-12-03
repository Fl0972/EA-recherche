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


= Introduction

La localisation de sources radioactives à partir de mesures à distance est un problème aux applications très concrètes : en médecine, elle permet par exemple de détecter des cancers à partir de traceurs radioactifs ; dans le nucléaire, elle sert à l'assainissement et au démantèlement des installations. C'est le cas du problème posé par un industriel du nucléaire, qui a proposé ce sujet : localiser des sources de plutonium dans un hangar. Une contrainte particulière rend ce problème unique : une source massive et connue est placée au centre du hangar, et son rayonnement domine celui de toutes les autres sources.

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




*Dispositif.* Le hangar est modélisé par le domaine plan $D = [0, 10] times [0, 20]$. Il contient un nombre inconnu $N$ de sources ponctuelles de plutonium ; la source $i$ est caractérisée par sa position $z_i in D$ et son intensité $I_i > 0$. On regroupe ces $3N$ inconnues dans le vecteur de paramètres $theta = (z_1, I_1, dots, z_N, I_N)$. Une source supplémentaire, connue et très intense, occupe le centre $c = (5, 10)$ du hangar : son intensité vaut $I_c = 50 S = 5000$, où $S = 100$ est l'intensité totale des sources recherchées. Les mesures sont fournies par $K = 64$ capteurs, placés en des points $s_1, dots, s_K$ régulièrement répartis sur le cercle de centre $c$ et de rayon $R$, qui passe par les coins de $D$. Nous étudions aussi une seconde disposition, où ce cercle est complété par une grille de capteurs à l'intérieur du hangar (576 capteurs au total).

*Modèle de mesure.* Le signal reçu d'une source décroît comme l'inverse du carré de la distance : une source d'intensité unité placée en $z$ produit au point $s$ le signal
$ phi(s, z) = 1 / norm(s - z)^2 . $
Les contributions des sources s'additionnent, si bien que, une fois retirée la contribution connue de la source centrale, le capteur $k$ mesure en l'absence de bruit
$ Phi_theta (s_k) = sum_(i=1)^N I_i thin phi(s_k, z_i) . $ <eq:modele>

*Bruit.* Les mesures sont entachées d'un bruit relatif que l'on suppose gaussien : la mesure brute du capteur $k$, avant soustraction de la source centrale, vaut $y_k^"brut" (1 + sigma epsilon_k)$, où les $epsilon_k$ sont des variables gaussiennes centrées réduites indépendantes et $sigma in [10^(-4), 10^(-2)]$ est le niveau de bruit relatif. La mesure exploitée $y_k$ est donc affectée d'un bruit d'écart type $sigma_k = sigma thin y_k^"brut"$. 

*Problème inverse.* Il s'agit d'estimer le nombre de sources $N$ et les paramètres $theta$ à partir des seules mesures $y_1, dots, y_K$. Pour un nombre de sources fixé, on cherche les sources qui expliquent le mieux les mesures, c'est-à-dire qui minimisent l'écart entre mesures et modèle :

$ hat(theta) = op("arg min")_(theta) thin sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 quad "sous les contraintes" z_i in D, thin I_i >= 0 . $ <eq:probleme>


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
+ *Nombre de sources.* Former la matrice de Hankel $H = [c_(m+k)]_(0 <= m, k < M)$. Sans bruit, elle a exactement $N$ valeurs singulières non nulles, une par source. Avec du bruit, toutes deviennent non nulles : on ne compte que celles qui dépassent un *seuil*, fixé au-dessus du niveau du bruit. Nous prenons 0,5 % de la plus grande valeur singulière.
+ *Positions.* Les $u_i$ sont les racines du polynôme $p(x) = product_i (x - u_i) = x^N + sum_(k < N) a_k x^k$. Ses coefficients vérifient $c_(m+N) + sum_(k < N) a_k c_(m+k) = 0$ pour tout $m$ : on les obtient par moindres carrés sur ce système linéaire, on calcule les racines $u_i$, puis $z_i = R thin overline(u_i)$.
+ *Intensités.* Les poids $w_i$ résolvent par moindres carrés le système linéaire $c_n = sum_i w_i u_i^n$, puis $I_i = w_i (R^2 - rho_i^2)$.

*Garantie.* Sans bruit, la reconstruction est exacte (nombre de sources, positions et intensités) dès $K >= 4N - 1$ capteurs équirépartis. Le calcul est direct, sans itération : environ 1 ms.

*Limitations.*
- *Géométrie imposée* : la structure en suites géométriques n'existe que pour des capteurs régulièrement répartis sur un cercle et une mesure en $1 \/ r^2$. Avec d'autres capteurs (grille, hauteurs différentes) ou une physique plus réaliste, la méthode ne s'applique plus, et elle ne peut pas profiter de capteurs supplémentaires.
- *Très sensible au bruit* : l'information sur une source décroît comme $(rho_i \/ R)^n$, alors que le bruit est le même sur tous les coefficients. Seuls les premiers coefficients sont exploitables, et il en faut environ $2N$ ; les sources proches du centre disparaissent les premières.
- *Sources faibles perdues, à cause du seuil* : la valeur singulière associée à une source est proportionnelle à son intensité, et elle est d'autant plus petite que la source est proche du centre (sa suite $u_i^n$ s'éteint vite) ou d'une autre source. Une source faible et éloignée du cercle passe donc sous le seuil et n'est pas comptée. Sans bruit, un seuil quasi nul suffirait et la méthode resterait exacte ; avec du bruit, le seuil doit dépasser le niveau du bruit, fixé par la source centrale, et ces sources sont perdues quel que soit le réglage. La source centrale, elle, ne contribue qu'à $c_0$, mais son bruit touche tous les coefficients.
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

*Remarque.* En pratique nous devons remplacer $phi(z)$ par $phi(z) \/ norm(phi(z))$. Sinon les sources près des capteurs, qui donnent 215 fois plus de signal, ont toujours $eta > 1$, et des sources parasites apparaissent aux coins.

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


= Résultats <sec:resultats>
// Figures : images/fig_deux_sources_fusion, images/cr_exemple, images/fig_comparaison_bruit et
// images/fig_comparaison_faibles (python figures_resultats.py, depuis les sources de resultats/).
// Chiffres des tableaux : resultats/sources/*.jsonl (main_test.py --preset …, seuil 0,5).

#block(fill: luma(248), stroke: 0.4pt + luma(200), inset: 10pt, radius: 4pt, width: 100%)[
  *Protocole commun.*
  - Sauf mention contraire, on se place dans le cadre du projet décrit en @sec:cadre : bruit $sigma = 10^(-3)$ et source centrale $I_c = 50 S$.
  - Chaque cas est testé sur *100 tirages*, identiques pour toutes les méthodes. Les figures donnent les intervalles de confiance à 95 %.
  - Les sources estimées à moins de 0,1 l'une de l'autre sont regroupées en une seule.
  - Une vraie source $z_i$ est *détectée* si la source estimée qui lui est appariée est à une distance $d_i < 0","5$. On mesure la part $tau$ des sources détectées et l'*erreur de position* $e$, médiane des distances des sources détectées :
  $ tau = (\# {i : d_i < 0","5}) / (100 N), quad e = op("médiane")_(d_i < 0","5) thin d_i . $ <erreur_3_sources>
  - Calculs sur un processeur Intel Core i5-10210U (4 cœurs), environ 3 h 30 au total.
]
== Methodes de mesure <sec:mesure> 

*Idée de départ.* Pour évaluer et comparer les méthodes de reconstruction, on les teste sur des données simulées, où les vraies sources sont connues ; on a alors besoin d'une mesure de l'écart entre la reconstruction et la vérité. Cette mesure ne sert qu'à l'évaluation : sur des mesures réelles, les vraies sources sont inconnues et elle n'est pas calculable. Pour comparer une reconstruction aux vraies sources, on cherche une mesure qui ait un sens pour l'opérateur : quelle quantité de plutonium a-t-on manquée, et quelle surface a-t-on nettoyée pour rien ? Une première idée consiste à représenter chaque source par une tache de densité uniforme, d'aire proportionnelle à son intensité, puis à compter le plutonium resté hors des zones nettoyées et les zones nettoyées sans plutonium. Cette mesure est toutefois du « tout ou rien » : dès que la tache estimée ne recouvre plus la vraie, le score est le même, que l'erreur soit de quelques centimètres ou de plusieurs mètres. C'est le défaut connu des mesures de recouvrement (indices de Dice, de Jaccard) @taha2015.

*Transport optimal non équilibré.* La littérature sur la comparaison de mesures propose de garder ces deux termes et d'y ajouter le déplacement. On écrit les $N$ vraies sources et les $hat(N)$ sources reconstruites comme deux mesures discrètes $mu = sum_(k=1)^N I_k delta_(z_k)$ et $hat(mu) = sum_(j=1)^(hat(N)) hat(I)_j delta_(hat(z)_j)$, où $N$ et $hat(N)$ peuvent différer. Comme on ne sait pas a priori quelle source reconstruite correspond à quelle vraie source, la mesure choisit elle-même la meilleure correspondance : c'est le plan de transport $gamma_(k j) >= 0$, la part de l'intensité de la vraie source $k$ attribuée à la source reconstruite $j$. Il n'est pas donné, il est calculé par la minimisation :
$ E_R (mu, hat(mu)) = min_(gamma >= 0) underbrace(sum_(k=1)^N sum_(j=1)^(hat(N)) gamma_(k j) abs(z_k - hat(z)_j), "déplacement") + R underbrace((sum_(k=1)^N I_k - sum_(k, j) gamma_(k j)), "plutonium manqué") + R underbrace((sum_(j=1)^(hat(N)) hat(I)_j - sum_(k, j) gamma_(k j)), "nettoyage inutile") $
sous les contraintes $sum_j gamma_(k j) <= I_k$ et $sum_k gamma_(k j) <= hat(I)_j$. Déplacer une unité de masse coûte la distance parcourue, la créer ou la détruire coûte $R$. Il n'est donc avantageux d'apparier deux sources que si leur distance est inférieure à $2R$ : $2R$ est la tolérance spatiale, choisie d'après un critère physique (par exemple le rayon de nettoyage). On rapporte le score normalisé $E_R \/ (R sum_(k=1)^N I_k)$, qui vaut 0 pour une reconstruction parfaite et 1 si l'on ne trouve rien.

Cette quantité est la norme de Kantorovich–Rubinstein de $mu - hat(mu)$ @lellmann2014, qui admet la forme duale
$ E_R (mu, hat(mu)) = sup { integral f upright(d) (mu - hat(mu)) : abs(f) <= R, op("Lip")(f) <= 1 }, $
et elle appartient à la famille du transport optimal non équilibré, qui étend la distance de Wasserstein à des mesures de masses totales différentes @chizat2018. C'est une distance sur les mesures : continue en position et en intensité, elle gère les sources manquées ou fausses proportionnellement à leur intensité, et le plan optimal se décompose en erreur de position, plutonium manqué et nettoyage inutile. Notre idée de départ en est le cas limite $R -> 0$, où aucun déplacement n'est autorisé. Le calcul est un petit programme linéaire, résolu exactement par un solveur de transport classique @flamary2021 après ajout, de chaque côté, d'un point fictif à distance $R$ de tous les autres.

*Comment lire le score.* La @fig:lecture-score montre trois reconstructions de ML + BIC dans le cadre du projet, avec $R = 0","5$ (tolérance $2R = 1$).
- *Bon (a), score 0,003.* Avec la grille, chacune des dix sources est retrouvée dans son cercle de tolérance, avec la bonne intensité : rien n'est manqué, rien n'est en trop, et le déplacement est de l'ordre du millième.
- *Intermédiaire (b), score 0,42.* Avec le cercle seul et cinq sources, toutes les sources sont retrouvées, mais placées à 0,2 près en moyenne : le score vient presque entièrement du déplacement (0,35), le reste de petites erreurs d'intensité (4 % manqué, 4 % en trop).
- *Mauvais (c), score 1,28.* Avec le cercle seul et dix sources, ML + BIC ne retrouve que quatre sources et annonce une source au mauvais endroit : 45 % du plutonium est manqué et 50 % de l'intensité annoncée est en trop. Le score dépasse 1 : une carte vide aurait fait moins de dégâts, car elle n'aurait pas fait nettoyer de zone inutile.

#figure(
  image("images/fig_lecture_score.png", width: 100%),
  caption: [Lecture du score de transport ($R = 0","5$) sur trois reconstructions de ML + BIC ($sigma = 10^(-3)$, $I_c = 50 S$). Cercles noirs : vraies sources (nombres : intensités), grisés si elles sont manquées ; pointillés : tolérance de rayon $2R = 1$ ; carrés rouges : sources estimées (aire proportionnelle à l'intensité), vides si elles sont en trop ; traits : appariement calculé par le transport. Sous chaque panneau : le score et sa décomposition en plutonium manqué, intensité en trop et déplacement. (a) et (c) ont les mêmes sources.],
) <fig:lecture-score>

*Autres pistes écartées.* Deux autres mesures ont été envisagées.
- _Intensité retrouvée dans un rayon_ : la part de l'intensité vraie qui a une source estimée à moins d'un rayon $r$. C'est le rappel avec tolérance utilisé en microscopie de localisation @sage2019. Il varie par sauts au passage du rayon, ne pénalise pas les fausses sources et ne voit ni l'erreur à l'intérieur du rayon ni les intensités estimées. On le garde seulement comme indicateur de lecture.
- _Appariement optimal avec coefficients_ : minimum sur les permutations de la somme des erreurs de position et d'intensité, plus une pénalité sur l'écart du nombre de sources. C'est la logique des métriques OSPA et GOSPA du pistage multi-cibles @schuhmacher2008 @rahmathullah2017. Les coefficients n'ont pas d'unité commune et sont difficiles à fixer, et une source manquée coûte autant qu'elle porte 1 % ou 50 % de l'intensité totale, ce qui ne convient pas à des quantités de plutonium.



== Deux sources : la méthode de l'industriel ne fonctionne pas

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *À retenir.* La descente de gradient de l'industriel échoue dès deux sources, même sans bruit et en connaissant leur nombre. La cause est le conditionnement du problème, auquel la descente est sensible et pas nos méthodes.
]

*Le test.* L'industriel a testé une descente de gradient sur *deux sources*, dont l'une est $x$ fois plus intense que l'autre ($I_1 = x I_2$), en lui donnant le vrai nombre de sources. Nous avons refait ce test pour $x$ allant de 1 à 300, dans les conditions de l'industriel (sans bruit ni source centrale) puis dans le cadre du projet. Un tirage est *réussi* si les deux sources sont détectées. Le critère plus strict de l'industriel (0,1 au lieu de 0,5) donne les mêmes conclusions (@fig:deux-sources, en haut).

#figure(
  image("images/fig_deux_sources_fusion.png", width: 100%),
  caption: [Cas à deux sources, 100 tirages par point : part des tirages où les deux sources sont retrouvées à moins de 0,1 (en haut) ou de 0,5 (en bas), avec l'intervalle de confiance à 95 %. (a, d) Sans bruit ni source centrale (conditions de l'industriel) ; croix : résultats de l'industriel. (b, e) Avec bruit ($sigma = 10^(-3)$) et source centrale ($I_c = 50 S$), cercle seul (traits pleins) et cercle + grille (pointillés). (c) Conditionnement $kappa$ à la solution.],
) <fig:deux-sources>

#[
#set text(size: 9pt)
#figure(
  table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr),
    align: (left, center, center, center, center, center, center, center, center, center),
    stroke: none, inset: 4pt,
    table.hline(),
    table.header(
      [], table.cell(colspan: 3)[*Conditions de l'industriel*], table.cell(colspan: 3)[*Projet, cercle*],
      table.cell(colspan: 3)[*Projet, cercle + grille*],
      [*Méthode*], [$x = 1$], [$30$], [$300$], [$x = 1$], [$30$], [$300$], [$x = 1$], [$30$], [$300$],
    ),
    table.hline(stroke: 0.5pt),
    [Descente (industriel, $N$ connu)], [82], [33], [*2*], [78], [27], [1], [*0*], [*0*], [*0*],
    [Gauss–Newton ($N$ connu)], [100], [100], [99], [89], [35], [10], [0], [0], [0],
    [*ML + BIC*], [*100*], [*100*], [*100*], [*88*], [*36*], [*10*], [*100*], [*100*], [*96*],
    [Frank–Wolfe], [100], [100], [100], [49], [23], [4], [100], [97], [54],
    [Prony], [98], [70], [24], [45], [23], [6], [45], [23], [6],
    table.hline(),
  ),
  caption: [Part des tirages réussis (en %), les deux sources retrouvées à moins de 0,5 ; 100 tirages par case. $x$ : rapport d'intensité entre les deux sources.],
) <tab:deux-sources>
]

*La descente échoue même dans le cas le plus favorable* (@tab:deux-sources). Sans bruit et en connaissant le nombre de sources, elle ne réussit plus qu'un tirage sur trois dès $x = 30$, et presque jamais à $x = 300$. ML + BIC et le Frank–Wolfe réussissent dans tous les tirages. On retrouve la tendance observée par l'industriel (@fig:deux-sources d). Prony décline lui aussi sans bruit (@fig:deux-sources a), mais pour une autre raison : son seuil de 0,5 %, réglé pour le bruit, écarte la source faible. Avec un seuil de $10^(-8)$, il retrouve les deux sources dans tous les tirages testés.

*La cause est le conditionnement, pas le problème.* Le conditionnement est $kappa = lambda_max \/ lambda_min$, calculé sur $J^top J$, où $J$ est la jacobienne du résidu aux vraies sources : il mesure à quel point la perte est plus plate dans une direction que dans une autre. La dérivée des mesures par rapport à la position d'une source étant proportionnelle à son intensité, la source faible rend la perte environ $x^2$ fois plus plate dans sa direction : $kappa$ passe de $7 dot 10^3$ à $x = 1$ à $4 dot 10^5$ à $x = 100$ (@fig:deux-sources c). Or une descente de gradient demande de l'ordre de $kappa$ itérations : plus de la moitié s'arrêtent sur leur budget de 20 000 sans avoir convergé. Gauss–Newton, avec le même critère et le même départ mais en corrigeant la courbure, réussit presque toujours : l'échec vient de l'algorithme.

*Avec bruit, l'écart se creuse* (@fig:deux-sources e). Avec la grille, la descente échoue dans tous les tirages. Son critère donne le même poids à tous les capteurs, or un capteur proche d'une source reçoit un signal énorme, en $1 \/ r^2$. Dès que la source estimée passe près d'un capteur, l'écart sur ce capteur explose : le critère présente un pic sur chaque capteur de la grille, avec des creux entre eux, et la descente reste bloquée dans un de ces creux, loin des vraies sources. ML + BIC évite ce piège : il divise l'écart de chaque capteur par son niveau de bruit, ce qui efface ces pics, et il place chaque source par une recherche sur une grille de positions avant de l'ajuster. Il réussit au moins 96 % des tirages.

Sur le cercle seul, toutes les méthodes réussissent moins souvent, car le bruit de la source centrale brouille les mesures. Pour savoir si c'est la méthode ou les mesures qui limitent, on compare à Gauss–Newton, à qui l'on donne le vrai nombre de sources : ML + BIC, qui doit pourtant le trouver lui-même, réussit aussi souvent que lui (88 % contre 89 % à $x = 1$, @tab:deux-sources). Il tire donc de ces mesures à peu près tout ce qu'elles contiennent : pour faire mieux, il faut d'autres capteurs, pas une autre méthode.

*Les échecs de la descente ne sont pas des imprécisions.* Passer d'une tolérance de 0,1 à 0,5 ne la sauve pas quand $x$ est grand (2 % de réussite à $x = 300$ dans les deux cas) : ses sources restent loin de leur cible.

== Plus de deux sources : comparaison de nos trois méthodes

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *À retenir.* 
  + *ML + BIC est la meilleure méthode dans tous les cas*, sans réglage : il détecte le plus de sources, en particulier les plus faibles, et les localise avec une erreur proportionnelle au bruit.
  + *Le facteur limitant est la disposition des capteurs, pas la méthode.* Sur le cercle seul, la source centrale masque au moins la moitié des sources dès 4 sources ; avec des capteurs dans le hangar, ML + BIC détecte presque toutes les sources.
  + Le Frank–Wolfe est un bon second, deux fois plus rapide, mais moins précis et plus fragile au bruit. Prony est instantané, mais ne sert que de point de départ.
]

*Le test.* On fait varier un paramètre à la fois autour du cadre du projet : le nombre de sources ($N = 2$ à 10), le bruit et l'intensité de la source centrale. Les trois méthodes estiment elles-mêmes le nombre de sources. Prony n'utilise que les capteurs du cercle.

#figure(
  image("images/cr_exemple.png", width: 88%),
  caption: [Un tirage à $N = 6$ dans le cadre du projet. Cercles noirs : vraies sources (nombres : intensités) ; pointillés : zone de détection de rayon 0,5 ; symboles colorés : sources estimées.],
) <fig:exemple>



#figure(
  image("images/fig_comparaison_bruit.png", width: 100%),
  caption: [Effet du bruit, 100 tirages par point. (a–c) Part $tau$ des sources détectées et (d–f) erreur de position $e$, en fonction du bruit $sigma$, pour $N = 4$, 6 et 10 ($I_c = 50 S$). Pour chaque vraie source détectée, on mesure la distance $d_i$ à la source estimée qui lui est appariée ; $e$ est la médiane de ces distances sur les 100 tirages, dans les unités du hangar ($10 times 20$). Traits pleins : cercle ; pointillés : cercle + grille ; trait mixte : cadre du projet.],
) <fig:bruit>

#[
#set text(size: 9pt)
#figure(
  table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr),
    align: (left, center, center, center, center, center, center),
    stroke: none, inset: 4pt,
    table.hline(),
    table.header(
      [], table.cell(colspan: 2)[*Cercle : sources détectées*], table.cell(colspan: 2)[*Grille : sources détectées*],
      table.cell(colspan: 2)[*Grille, $N = 10$*],
      [*Méthode*], [$N = 4$], [$N = 10$], [$N = 4$], [$N = 10$], [erreur $e$], [temps],
    ),
    table.hline(stroke: 0.5pt),
    [*ML + BIC*], [*50 %*], [*22 %*], [*99 %*], [*99 %*], [*$1","4 dot 10^(-3)$*], [8,6 s],
    [Frank–Wolfe], [33 %], [17 %], [98 %], [96 %], [$5","1 dot 10^(-3)$], [4,6 s],
    [Prony (cercle seul)], [31 %], [17 %], [31 %], [17 %], [0,16], [1,5 ms],
    table.hline(),
  ),
  caption: [Cadre du projet ($sigma = 10^(-3)$, $I_c = 50 S$), 100 tirages par case. Une source est détectée à moins de 0,5 ; $e$ : erreur de position médiane des sources détectées, dans les unités du hangar ($10 times 20$) ; temps médian par tirage.],
) <tab:comparaison>
]

*Sur le cercle, on rate au moins la moitié des sources dès $N = 4$* (@tab:comparaison). Même la meilleure méthode, ML + BIC, n'en détecte que la moitié, et moins d'une sur quatre à $N = 10$. Diviser le bruit par dix ne suffit pas : il plafonne alors aux trois quarts (@fig:bruit a–c). Les sources détectées le sont à environ 0,1 près : le cercle situe certaines sources à peu près, mais en manque beaucoup.

*Avec la grille, ML + BIC détecte presque tout.* Il retrouve 99 % des sources, même à $N = 10$, avec une erreur de l'ordre de $10^(-3)$. Cette erreur est proportionnelle au bruit (@fig:bruit d–f) : c'est le comportement attendu d'un estimateur du maximum de vraisemblance.

*Le Frank–Wolfe suit, mais décroche quand le bruit augmente.* À faible bruit, il détecte presque autant de sources que ML + BIC, avec une erreur environ trois fois plus grande. À $sigma = 10^(-2)$ et $N = 10$, il manque près d'une source sur trois, quand ML + BIC en retrouve encore 94 %.

*La source centrale agit comme du bruit.* Le bruit de chaque capteur est proportionnel au signal qu'il reçoit, et ce signal est dominé par la source centrale : multiplier son intensité par dix revient à peu près à multiplier le bruit par dix. Sans source centrale, ML + BIC détecte 88 % des sources à $N = 4$ sur le cercle, au lieu de la moitié.

#figure(
  image("images/fig_comparaison_faibles.png", width: 100%),
  caption: [Cadre du projet ($sigma = 10^(-3)$, $I_c = 50 S$), 100 tirages par point. (a) Part des sources détectées selon leur intensité, rapportée à l'intensité totale $S$ des sources recherchées ($N = 4$, 6 et 10, soit 2 000 sources par méthode). (b) Temps de calcul médian par tirage. Traits pleins : cercle ; pointillés : cercle + grille.],
) <fig:faibles>

*Ce sont les sources faibles qu'on rate* (@fig:faibles a). Sur le cercle, ML + BIC ne détecte que 9 % des sources qui portent moins de 2 % de l'intensité totale. Avec la grille, il en détecte 93 %, alors qu'elles sont 2 500 fois moins intenses que la source centrale.

*Le temps de calcul n'est pas un obstacle* (@fig:faibles b). Prony répond en une milliseconde. ML + BIC prend au plus une dizaine de secondes avec la grille et 10 sources, et le Frank–Wolfe deux fois moins : c'est négligeable devant la durée d'une campagne de mesures.

= Résultats évalués par transport optimal <sec:resultats-ot>
// Nouvelle partie Résultats, évaluée avec la mesure de la section « Méthodes de mesure » (transport
// optimal non équilibré). L'ancienne partie Résultats est conservée au-dessus pour comparaison.
// Calcul : calcul_transport.py (relit resultats/sources/*.jsonl, aucune méthode relancée) ;
// figures : figures_transport.py -> images/fig_ot_deux_sources, images/fig_ot_nsources.

#block(fill: luma(248), stroke: 0.4pt + luma(200), inset: 10pt, radius: 4pt, width: 100%)[
  *Protocole commun.*
  - Les reconstructions sont celles de la partie précédente : mêmes situations, mêmes 100 tirages par cas, identiques pour toutes les méthodes. Aucune méthode n'est relancée ; seul le critère d'évaluation change. Nous avons vérifié sur 16 cas tirés au hasard (toutes les méthodes, les deux dispositions de capteurs) que le code actuel redonne exactement ces reconstructions.
  - Chaque reconstruction est notée par le score de transport $E_R \/ (R sum_k I_k)$ de la section « Méthodes de mesure » @sec:mesure, avec $R = 0","5$ : deux sources ne sont appariées que si elles sont à moins de $2R = 1$.
  - *Lecture du score.* 0 : reconstruction parfaite ; 1 : on n'a rien annoncé ; *au-delà de 1, la reconstruction est pire que de ne rien annoncer* : l'intensité placée à plus de 1 de sa vraie position est comptée deux fois, comme plutonium manqué et comme nettoyage inutile.
  - Le score se décompose en trois parts : le *plutonium manqué* (part de l'intensité vraie non retrouvée), l'*intensité en trop* (intensité estimée qui ne correspond à rien, en part de l'intensité vraie) et le *déplacement* (distance moyenne de l'intensité appariée, divisée par $R$).
  - On donne la moyenne sur les 100 tirages ; les figures montrent son intervalle de confiance à 95 %.
]

*Un exemple pour lire le score* (@fig:ot-exemple). On reprend le tirage à six sources de la partie précédente. Avec la grille (b), ML + BIC et le Frank–Wolfe placent chaque source dans son cercle de tolérance, avec la bonne intensité : leur score est presque nul. Avec le cercle seul (a), les trois méthodes retrouvent la plupart des petites sources, mais confondent les deux sources du centre (45 et 23) en une seule, d'intensité 70 à 85. ML + BIC la place à 0,9 de la source 45 : cette intensité est appariée mais déplacée, et la source 23 est manquée (score 1,39). Le Frank–Wolfe et Prony la placent à plus de 1 : rien n'est apparié, l'intensité est comptée deux fois, comme plutonium manqué et comme nettoyage inutile, et le score dépasse 1,7. Les trois méthodes font ici pire que de ne rien annoncer, alors que l'ancienne mesure leur accordait trois sources détectées sur six.

#figure(
  image("images/fig_ot_exemple.png", width: 88%),
  caption: [Le tirage à $N = 6$ de la @fig:exemple, évalué par le score de transport ($R = 0","5$). Cercles noirs : vraies sources (nombres : intensités) ; pointillés : tolérance du score, de rayon $2R = 1$ ; symboles colorés : sources estimées (aire proportionnelle à l'intensité). Sous chaque panneau : score de chaque méthode (0 : parfait, 1 : rien annoncé).],
) <fig:ot-exemple>

== Deux sources : la méthode de l'industriel ne fonctionne pas

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *À retenir.* Même sans bruit et en connaissant le nombre de sources, la descente de gradient de l'industriel laisse un écart important, qui grandit avec le rapport d'intensité $x$, quand nos méthodes sont exactes. ML + BIC reste la meilleure avec bruit. Avec une grille de capteurs, la descente manque presque tout le plutonium, alors que ML + BIC est parfait.
]

*Le test.* On reprend le cas test de l'industriel : deux sources dont l'une est $x$ fois plus intense que l'autre ($I_1 = x I_2$), avec $x$ de 1 à 300, d'abord sans bruit ni source centrale, puis dans le cadre du projet (avec bruit), sur le cercle seul et avec la grille. La descente et Gauss–Newton reçoivent le vrai nombre de sources ; Prony, ML + BIC et le Frank–Wolfe l'estiment eux-mêmes.

#figure(
  image("images/fig_ot_deux_sources.png", width: 100%),
  caption: [Cas à deux sources : score de transport moyen ($R = 0","5$) en fonction du rapport d'intensité $x$, 100 tirages par point, avec l'intervalle de confiance à 95 %. (a) Sans bruit ni source centrale, cercle. (b) Avec bruit ($sigma = 10^(-3)$) et source centrale ($I_c = 50 S$), cercle. (c) Même cadre, cercle + grille. Pointillés : score d'une reconstruction vide.],
) <fig:ot-deux-sources>

#[
#set text(size: 9pt)
#figure(
  table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr),
    align: (left, center, center, center, center, center, center, center, center, center),
    stroke: none, inset: 4pt,
    table.hline(),
    table.header(
      [], table.cell(colspan: 3)[*Sans bruit*], table.cell(colspan: 3)[*Avec bruit, cercle*],
      table.cell(colspan: 3)[*Avec bruit, cercle + grille*],
      [*Méthode*], [$x = 1$], [$30$], [$300$], [$x = 1$], [$30$], [$300$], [$x = 1$], [$30$], [$300$],
    ),
    table.hline(stroke: 0.5pt),
    [Descente (industriel, $N$ connu)], [0,27], [0,39], [0,42], [0,47], [0,50], [0,66], [1,08], [1,09], [1,08],
    [Gauss–Newton ($N$ connu)], [0,00], [0,00], [0,00], [0,33], [0,24], [0,23], [1,15], [1,08], [1,08],
    [*ML + BIC*], [*0,00*], [*0,00*], [*0,00*], [*0,34*], [*0,19*], [*0,08*], [*0,00*], [*0,00*], [*0,00*],
    [Frank–Wolfe], [0,00], [0,00], [0,00], [0,78], [0,29], [0,09], [0,01], [0,01], [0,00],
    [Prony], [0,03], [0,04], [0,02], [0,95], [0,50], [0,41], [0,95], [0,50], [0,41],
    table.hline(),
  ),
  caption: [Score de transport moyen ($R = 0","5$ ; 0 : parfait, 1 : rien annoncé), 100 tirages par case. $x$ : rapport d'intensité entre les deux sources. Prony n'utilise que le cercle.],
) <tab:ot-deux-sources>
]

*La descente échoue même dans le cas le plus favorable* (@tab:ot-deux-sources). Sans bruit et en connaissant le nombre de sources, son score vaut déjà 0,27 pour deux sources de même intensité et monte à 0,42 à $x = 300$, quand ML + BIC, le Frank–Wolfe et Gauss–Newton sont exacts. Son erreur ne se limite pas à la source faible : à $x = 300$, celle-ci ne porte que 0,3 % de l'intensité, et pourtant l'intensité appariée est placée en moyenne à 0,18 de sa vraie position. La source forte elle-même reste mal placée, parce que la descente s'arrête sur son budget d'itérations avant d'avoir convergé : c'est la conséquence du mauvais conditionnement (@fig:deux-sources c).

*Prony est presque exact sans bruit, mais pas tout à fait.* Son score reste sous 0,05 : quand il échoue, c'est en laissant de côté la source faible, qui pèse peu. Ce défaut n'est pas dans la méthode, qui est exacte sans bruit, mais dans son seuil de rang : on ne garde que les valeurs singulières supérieures à 0,5 % de la plus grande, un réglage choisi pour résister au bruit. À $x = 300$, la valeur singulière de la source faible passe sous ce seuil dans les trois quarts des tirages, et Prony la prend pour du bruit. Avec un seuil de $10^(-8)$, adapté à des données exactes, il retrouve les deux sources à 0,1 près dans tous les tirages que nous avons testés.

*Avec bruit, la pondération par le bruit fait la différence* (@fig:ot-deux-sources b). Sur le cercle, aucune méthode n'est exacte : pour deux sources de même intensité, ML + BIC et Gauss–Newton placent l'intensité à 0,13 près en moyenne (score 0,33). Quand $x$ grandit, presque toute l'intensité est portée par la source forte, plus facile à localiser : ML + BIC et le Frank–Wolfe descendent à 0,08 et 0,09. Le score baisse alors même que la source faible est de moins en moins retrouvée : ML + BIC la retrouve à 0,5 près dans 36 % des tirages à $x = 30$, 18 % à $x = 100$ et 10 % à $x = 300$. Mais elle ne porte plus que 1 % puis 0,3 % de l'intensité, si bien que la manquer ne coûte presque rien, et la source forte, moins perturbée par elle, est placée un peu plus précisément. Le score mesure la quantité de plutonium bien placée, pas le nombre de sources retrouvées : c'est voulu pour un inventaire, et le taux de détection de la partie précédente reste nécessaire pour juger des sources faibles. Gauss–Newton, lui, reste à 0,23 bien qu'il connaisse le nombre de sources : il ajuste le même modèle que ML + BIC, mais sans pondérer les capteurs par leur bruit, et place la source forte 2,5 fois moins précisément. La descente, au contraire, se dégrade jusqu'à 0,66.

*Avec la grille, la descente manque presque tout* (@fig:ot-deux-sources c). Son critère non pondéré présente un pic sur chaque capteur ; elle s'arrête dans un minimum local, loin des sources, et manque 97 % du plutonium (score 1,08, pire que de ne rien annoncer), comme Gauss–Newton parti du même point. ML + BIC est exact quel que soit $x$ (score moyen inférieur à 0,005), le Frank–Wolfe presque (0,01).

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *Conclusion.* La méthode de l'industriel ne fonctionne pas dès deux sources, à cause du conditionnement du problème et de son critère non pondéré. ML + BIC est la seule méthode à la fois exacte sans bruit, la plus précise avec bruit et insensible au rapport d'intensité. Nous comparons maintenant nos trois méthodes, qui estiment elles-mêmes le nombre de sources, au-delà de deux sources.
]

== Plus de deux sources : comparaison de nos trois méthodes

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *À retenir.*
  + *Sur le cercle seul, au-delà de deux sources, les méthodes font pire que de ne rien annoncer* : le Frank–Wolfe et Prony dès quatre sources, ML + BIC à dix sources. Elles trouvent la bonne quantité totale d'intensité, mais la placent au mauvais endroit.
  + *Avec la grille, ML + BIC est quasi parfait* jusqu'à dix sources ; le Frank–Wolfe suit, mais se dégrade avec le nombre de sources et le bruit.
  + Le bruit et la source centrale dégradent toutes les méthodes de la même façon : c'est la disposition des capteurs qui décide du résultat.
]

*Le test.* On fait varier un paramètre à la fois autour du cadre du projet : le nombre de sources ($N = 2$ à 10), le bruit et l'intensité de la source centrale. Les positions sont tirées au hasard dans le hangar, les intensités aussi (somme $S = 100$) : beaucoup de sources sont donc faibles, et la nouvelle mesure les pèse selon leur intensité.

#figure(
  image("images/fig_ot_nsources.png", width: 100%),
  caption: [Plus de deux sources, 100 tirages par point. (a) Score de transport moyen selon le nombre de sources, cadre du projet ($sigma = 10^(-3)$, $I_c = 50 S$). (b) Décomposition du score à $N = 4$ et $N = 10$ : plutonium manqué, intensité en trop et déplacement. (c) Score selon le bruit, $N = 10$. (d) Score selon l'intensité de la source centrale, $N = 4$. Traits pleins : cercle ; pointillés : cercle + grille ; pointillés fins : score d'une reconstruction vide.],
) <fig:ot-nsources>

#[
#set text(size: 9pt)
#figure(
  table(
    columns: (auto, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr),
    align: (left, center, center, center, center, center, center),
    stroke: none, inset: 4pt,
    table.hline(),
    table.header(
      [], table.cell(colspan: 3)[*Cercle*], table.cell(colspan: 3)[*Cercle + grille*],
      [*Méthode*], [$N = 2$], [$N = 4$], [$N = 10$], [$N = 2$], [$N = 4$], [$N = 10$],
    ),
    table.hline(stroke: 0.5pt),
    [*ML + BIC*], [*0,29*], [*0,80*], [*1,42*], [*0,00*], [*0,00*], [*0,01*],
    [Frank–Wolfe], [0,66], [1,21], [1,72], [0,01], [0,02], [0,08],
    [Prony (cercle seul)], [0,84], [1,23], [1,68], [0,84], [1,23], [1,68],
    table.hline(),
  ),
  caption: [Score de transport moyen ($R = 0","5$ ; 0 : parfait, 1 : rien annoncé) dans le cadre du projet ($sigma = 10^(-3)$, $I_c = 50 S$), 100 tirages par case.],
) <tab:ot-nsources>
]

*Sur le cercle, au-delà de deux sources, les méthodes font pire que de ne rien annoncer* (@tab:ot-nsources). Le Frank–Wolfe et Prony dépassent 1 dès quatre sources ; ML + BIC, le moins mauvais, y reste à 0,80 mais dépasse 1 dans un tirage sur trois, et dans 85 % des tirages à dix sources (score moyen 1,42). La décomposition (@fig:ot-nsources b) dit pourquoi : le plutonium manqué et l'intensité en trop sont presque égaux (21 % et 22 % pour ML + BIC à quatre sources). Les méthodes retrouvent la bonne quantité totale d'intensité, mais en placent une partie à plus de 1 des vraies sources, si bien qu'elle est comptée deux fois. Le cercle ne voit pas assez bien l'intérieur du hangar pour séparer plus de deux sources.

*Avec la grille, ML + BIC est quasi parfait* (@fig:ot-nsources a). Son score reste sous 0,015 jusqu'à dix sources : il ne manque presque pas de plutonium, n'en invente pas, et place l'intensité à quelques millièmes près. Le Frank–Wolfe suit de près à quatre sources (0,02), mais son score monte à 0,08 à dix sources : il annonce des sources parasites, qui portent 3 % d'intensité en trop, et il place l'intensité cinq fois moins précisément que ML + BIC.

*Le bruit et la source centrale agissent de la même façon* (@fig:ot-nsources c, d). Le bruit de chaque capteur est proportionnel au signal qu'il reçoit, et ce signal est dominé par la source centrale : multiplier son intensité par dix revient à peu près à multiplier le bruit par dix. Avec la grille, ML + BIC résiste (0,09 à $sigma = 10^(-2)$ et $N = 10$), alors que le Frank–Wolfe décroche (0,40). Sur le cercle, il faut supprimer la source centrale pour que ML + BIC retrouve quatre sources correctement (score 0,18) ; une source centrale de seulement dix fois l'intensité des autres suffit à faire monter le score à 0,49.

*Ce que change la nouvelle mesure.* Une source faible manquée ne coûte plus que sa part de l'intensité totale, et une source annoncée en trop coûte son intensité. Le classement des méthodes ne change pas, et il ne dépend pas du choix de $R$ : nous l'avons vérifié pour $R = 0","05$, $0","25$, $1$ et $5$. En revanche, la mesure dit plus clairement ce que vaut une reconstruction pour l'opérateur : sur le cercle, au-delà de deux sources, la carte proposée ferait nettoyer les mauvais endroits ; avec la grille, elle indique presque exactement où se trouve le plutonium.

*Le temps de calcul n'est pas un obstacle.* Prony répond en une milliseconde, ML + BIC en au plus une dizaine de secondes avec la grille et dix sources, le Frank–Wolfe en deux fois moins : c'est négligeable devant la durée d'une campagne de mesures.

== Conclusion des résultats <sec:conclusion-resultats>

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *ML + BIC est la meilleure méthode, dans tous les cas étudiés.* Il obtient le score le plus faible pour deux sources comme pour dix, avec et sans bruit, sur le cercle comme avec la grille, et il est quasi parfait dès que des capteurs sont placés dans le hangar.
]

*Pourquoi ML + BIC.* Trois ingrédients expliquent sa supériorité.
- *Il pondère chaque capteur par son bruit.* Le bruit d'un capteur est proportionnel au signal qu'il reçoit : un capteur proche d'une source ou de la source centrale est moins fiable. Gauss–Newton, qui ajuste le même modèle sans cette pondération, est 2,5 fois moins précis à deux sources, et la descente non pondérée se perd dans les pics du critère dès qu'on ajoute une grille.
- *Il choisit le nombre de sources sans réglage.* Le critère BIC n'ajoute une source que si elle explique assez de signal par rapport au bruit. Le Frank–Wolfe doit, lui, régler la pénalité $lambda$, ce qui laisse passer de petites sources parasites et le rend fragile quand le bruit augmente.
- *Il part d'un bon point.* Chaque nouvelle source est placée là où le résidu ressemble le plus à une source, avant d'être ajustée : on évite les minima locaux où s'arrête la descente.
Son seul défaut est le temps de calcul, de l'ordre de la dizaine de secondes, sans conséquence pour l'application.

*Le classement des autres méthodes.*
- *Le Frank–Wolfe* est un bon second avec la grille, deux fois plus rapide, mais il se dégrade quand le nombre de sources ou le bruit augmente.
- *Prony* répond instantanément, mais n'utilise que les capteurs du cercle et ne vaut que comme point de départ.
- *La descente de l'industriel* échoue dès deux sources, même sans bruit et en connaissant leur nombre.

*Remarques.*
- *Prony n'est pas toujours exact sans bruit, alors que la théorie le garantit.* Le coupable est son seuil de rang, réglé pour le bruit (0,5 % de la plus grande valeur singulière) : il élimine une source faible comme si c'était du bruit. Un seuil adapté au niveau de bruit, plutôt que fixe, corrigerait ce défaut.
- *Le facteur limitant est la disposition des capteurs, pas la méthode.* Avec la source centrale du projet, le cercle seul ne permet pas de dépasser deux sources : au-delà, toutes les méthodes y font pire que de ne rien annoncer. Ajouter des capteurs dans le hangar change complètement le résultat.
- *Les sources faibles comptent peu dans le score*, puisqu'il est pondéré par l'intensité : c'est voulu pour un inventaire de plutonium, mais une source faible manquée reste une source manquée. Si l'on veut aussi les compter, il faut regarder en plus le taux de détection de la partie précédente.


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
