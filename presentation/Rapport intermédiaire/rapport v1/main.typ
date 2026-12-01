// Rapport — exemple d'utilisation du modèle polytechnique en Typst.
// Le contenu ci-dessous ne sert qu'à montrer chaque élément de mise en page :
// remplace-le par ton texte.
//
// Compiler en local :  typst compile --font-path fonts main.typ
// Sur typst.app : importer tout le dossier (template.typ, assets/, fonts/, biblio.bib).

#import "template.typ": *

#show: rapport.with(
  titre: "Détection de sources de plutonium",
  sous-titre: "Rapport 1 EA recherche long",
  auteurs: ("Florian Guillaumay ", "Solal Benhaim", "Cyril Flury-herard"),
  date: auto,                 // date du jour en français ; ou bien "17 novembre 2026"
  titre-court: "Rapport 1 ea recherhce long", // titre affiché dans l'en-tête de chaque page
  sommaire: true,
)


= Introduction

La localisation de sources radioactives à partir de mesures à distance est un enjeu important pour la sûreté des installations nucléaires, qu'il s'agisse de contrôler un entreposage ou de vérifier un inventaire de matières. Ce travail, mené en collaboration avec l'entreprise Orano qui en a proposé le sujet, porte sur la localisation de sources de plutonium dans un hangar. Il présente une contrainte particulière : une source massive et connue est placée au centre du hangar, et son rayonnement domine celui de toutes les autres sources.

Nous considérons $K$ sources ponctuelles inconnues, de positions $z_1, dots, z_K$ et d'intensités $I_1, dots, I_K > 0$, observées par $M$ capteurs placés en $x_1, dots, x_M$. Le capteur $i$ mesure
$ y_i = sum_(k=1)^K I_k / norm(x_i - z_k)^2 + I_c / norm(x_i - c)^2 + epsilon_i , $
où le second terme est la contribution de la source centrale, d'intensité $I_c$ et de position $c$ connues, et $epsilon_i$ un bruit de mesure gaussien. Il s'agit d'estimer conjointement le nombre de sources $K$, leurs positions et leurs intensités à partir des mesures $y_1, dots, y_M$ : c'est un problème inverse.

Ce problème présente des difficultés à la fois théoriques et pratiques. Sur le plan théorique, l'existence et l'unicité de la solution ne sont pas acquises, et une méthode de reconstruction doit s'accompagner de garanties de succès et d'une analyse de sa précision. Sur le plan pratique, le problème est mal conditionné : de faibles perturbations des mesures peuvent entraîner de fortes erreurs sur les sources. Le bruit est en outre dominé par la source centrale : son signal peut être retranché puisqu'il est connu, mais pas les fluctuations qu'il induit, si bien que le rapport signal sur bruit des sources recherchées est faible.

Les travaux que nous avons étudiés portent principalement sur des sources dont l'intensité varie de façon sinusoïdale au cours du temps. La dimension temporelle fournit alors une information supplémentaire : par des décompositions en séries de Fourier, le problème devient bien posé et se résout par des algorithmes classiques. Notre situation diffère sur deux points. D'une part, le signal émis est constant dans le temps, de sorte que toute l'information provient de la répartition spatiale des capteurs. D'autre part, la décroissance du signal en $1\/r^2$ rend le modèle non linéaire en les positions et très régulier vu de loin, ce qui rend difficile la séparation de sources proches.


Plusieurs familles de méthodes permettent néanmoins d'aborder ce problème : les méthodes algébriques, qui reconstruisent les sources à partir des moments de leur distribution, Prony ; les méthodes de reconstruction parcimonieuse sur les mesures, BLASSO ; et les méthodes statistiques fondées sur la vraisemblance des mesures. 

Ce rapport s'organise en trois temps.

Dans une première partie, aprés une courte presentation de l’état de l'art et du cadre nous présentons trois méthodes de reconstruction.

Dans une deuxième partie, nous comparons ces méthodes. Nous confrontons leurs résultats sur des simulations reproduisant le dispositif du projet, et nous analysons leurs limites théoriques et pratiques. Nous comparons également ces méthodes à celle actuellement mise en œuvre par Orano.

Dans une troisième partie, nous proposons des améliorations visant à rendre la reconstruction plus réaliste .
#pagebreak()


= État de l'art

Notre problème se situe à la croisée de quatre littératures : la localisation de sources radioactives, les méthodes algébriques de type Prony, la super-résolution sans grille et l'estimation statistique. Chacune éclaire une partie des méthodes que nous avons implémentées, et aucune ne traite exactement notre cas : un flux statique en $1 \/ r^2$, quelques dizaines de capteurs et une source connue qui domine toutes les autres.

== Localisation de sources radioactives

*Reconstruction sur grille.* L'approche historique vient de la tomographie d'émission : on discrétise le domaine en cellules d'intensités inconnues et l'on maximise la vraisemblance de Poisson des comptages par l'algorithme MLEM de Shepp et Vardi @shepp1982, accéléré par sous-ensembles ordonnés (OSEM) @hudson1994, et connu en astronomie sous le nom de Richardson–Lucy @richardson1972 @lucy1974. Il préserve la positivité et s'adapte à toute géométrie de capteurs, mais sa résolution est limitée par la grille. Il a été appliqué au démantèlement de Fukushima Daiichi, avec une matrice de détection calculée par transport adjoint, ce qui permet de dépasser le modèle en $1 \/ r^2$ et d'intégrer murs et blindages @sugaya2017 @fukushimaFission.

*Approches paramétriques.* D'autres travaux décrivent directement chaque source par sa position et son intensité. Miller et Charlton @miller2010 déplacent la source par descente de gradient sur l'écart quadratique, comme le fait Orano. Hykes et Azmy @hykes2015 adoptent un cadre bayésien qui fournit aussi une incertitude sur la carte. Pour plusieurs sources, Morelande et Ristic @morelande2009 traitent le choix du nombre de sources comme une sélection de modèle bayésienne, et Hellfeld et al. @hellfeld2019 ajoutent les sources ponctuelles une à une sous vraisemblance de Poisson. Ce dernier schéma, glouton et paramétrique, est très proche de notre méthode ML + BIC.

*Le point faible commun.* Les travaux récents réussissent pour les sources fortes, mais les sources faibles voisines de sources fortes restent mal localisées, à cause du recouvrement des signaux et des fluctuations de comptage @sato2025 @lazna2025. C'est précisément la difficulté que pose la source centrale du hangar.

== Méthodes algébriques et sous-espaces

Le problème inverse de sources à partir de mesures au bord a une longue histoire. Pour des sources ponctuelles et un potentiel harmonique, El Badia et Ha-Duong @elbadia2000 retrouvent nombre, positions et intensités par une méthode algébrique. Pour des densités, l'unicité est en général perdue sans a priori supplémentaire @novikov1938 @isakov1990. Sur un cercle, notre noyau en $1 \/ r^2$ se ramène au noyau de Poisson : les coefficients de Fourier des mesures sont une somme d'exponentielles dont les bases codent les positions, ce qui ouvre la voie à la méthode de Prony. Ses variantes stabilisées par décomposition en valeurs singulières, MUSIC @schmidt1986, ESPRIT @roy1989 et le matrix pencil @hua1990, sont nettement moins sensibles au bruit. Les sources sont aussi les pôles d'une fonction rationnelle, que l'algorithme AAA @nakatsukasa2018 approche sans fixer le degré à l'avance ; les pôles parasites dus au bruit forment des doublets de Froissart, ce qui permet d'estimer $N$ @baker1996. Toutes ces méthodes exigent cependant des capteurs régulièrement répartis sur un cercle.

== Super-résolution sans grille

Le BLASSO de De Castro et Gamboa @decastro2012 cherche une mesure positive $mu = sum_i I_i delta_(z_i)$ en pénalisant sa variation totale, sans grille de discrétisation. Candès et Fernandez-Granda @candes2014 montrent que des sources assez séparées sont retrouvées exactement à partir de mesures de Fourier basse fréquence. Duval et Peyré @duval2015 caractérisent la stabilité du support en présence de bruit sous une hypothèse de non-dégénérescence, Denoyelle @denoyelle2018 étudie le cas de sources positives proches, et Poon, Keriven et Peyré @poon2018 mesurent la séparation avec une métrique de Fisher, adaptée à une résolution qui varie dans le domaine. L'algorithme Sliding Frank–Wolfe @denoyelle2020 résout le BLASSO pour des opérateurs non convolutifs, ce qui couvre notre noyau en $1 \/ r^2$ et une géométrie de capteurs quelconque. Les hypothèses de ces théorèmes (séparation, intensité minimale, bruit faible) rejoignent celles sous lesquelles notre problème est bien posé au sens de Tikhonov ; en revanche, nous n'avons pas trouvé de garantie qui tienne compte d'un fort écart d'intensité entre sources.

== Estimation statistique et apprentissage

*Vraisemblance et bornes.* Le maximum de vraisemblance est l'estimateur de référence lorsque le modèle de bruit est connu : Stoica et Nehorai @stoica1989 comparent ses performances à celles de MUSIC et à la borne de Cramér–Rao, qui donne la meilleure précision possible d'un estimateur sans biais. Le nombre de sources se choisit alors par un critère d'information comme le BIC @schwarz1978, ou dans un cadre bayésien par des méthodes de Monte-Carlo à sauts réversibles, qui explorent conjointement $N$ et les paramètres @green1995.

*Apprentissage.* Les réseaux déroulés reprennent un nombre fixé d'itérations d'un algorithme classique, MLEM par exemple, en n'apprenant que l'a priori @gong2019 @mehranian2021 ; ils conservent la physique du modèle, alors que les réseaux de reconstruction purement appris peuvent être instables @antun2020. L'inférence par simulation @cranmer2020 apprend directement la loi a posteriori des paramètres à partir de simulations, ce que permet notre générateur de jeux de données.

== Positionnement et pistes

Nos trois méthodes relèvent de ces familles : Prony des méthodes algébriques, le Frank–Wolfe de la super-résolution sans grille, ML + BIC de l'estimation paramétrique. La méthode d'Orano correspond à l'approche paramétrique la plus simple, une descente de gradient @miller2010. La littérature laisse ouverte la question qui nous occupe le plus : détecter des sources faibles à côté d'une source dominante.

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *Pistes pour la seconde moitié du projet.*
  + *Vraisemblance de Poisson* : remplacer le bruit gaussien par la loi exacte des comptages, dans ML + BIC ou dans le BLASSO avec une attache de Kullback–Leibler, qui le rapproche de MLEM.
  + *Modèle physique réaliste* : calculer la réponse des capteurs par transport adjoint @sugaya2017 pour intégrer les murs et les blindages du hangar.
  + *Placement des capteurs* : choisir leurs positions en maximisant l'information de Fisher, puisque la disposition des capteurs limite plus que la méthode.
  + *Sources étendues* : modéliser les dépôts par des densités, via la reconstruction de formes à partir de moments @golub1999 @elad2004 et les domaines de quadrature @gustafsson2005.
]

#pagebreak()


= Methodes implementées (a finir la bib)

==  Cadre <sec:cadre>




*Dispositif.* Le hangar est modélisé par le domaine plan $D = [0, 10] times [0, 20]$. Il contient un nombre inconnu $N$ de sources ponctuelles de plutonium ; la source $i$ est caractérisée par sa position $z_i in D$ et son intensité $I_i > 0$. On regroupe ces $3N$ inconnues dans le vecteur de paramètres $theta = (z_1, I_1, dots, z_N, I_N)$. Une source supplémentaire, connue et très intense ($I_c = 5000$, contre une intensité totale de 100 pour les sources recherchées), occupe le centre $c = (5, 10)$ du hangar. Les mesures sont fournies par $K $ capteurs, placés en des points $s_1, dots, s_K$ régulièrement répartis sur le cercle de centre $c$ et de rayon $R$, qui passe par les coins de $D$.

*Modèle de mesure.* Le signal reçu d'une source décroît comme l'inverse du carré de la distance : une source d'intensité unité placée en $z$ produit au point $s$ le signal
$ phi(s, z) = 1 / norm(s - z)^2 . $
Les contributions des sources s'additionnent, si bien que, une fois retirée la contribution connue de la source centrale, le capteur $k$ mesure en l'absence de bruit
$ Phi_theta (s_k) = sum_(i=1)^N I_i thin phi(s_k, z_i) . $ <eq:modele>

*Bruit.* Les mesures sont entachées d'un bruit relatif que l'on suppose gaussien : la mesure brute du capteur $k$, avant soustraction de la source centrale, vaut $y_k^"brut" (1 + sigma epsilon_k)$, où les $epsilon_k$ sont des variables gaussiennes centrées réduites indépendantes et $sigma in [10^(-4), 10^(-2)]$ est le niveau de bruit relatif. La mesure exploitée $y_k$ est donc affectée d'un bruit d'écart type $sigma_k = sigma thin y_k^"brut"$. 

*Problème inverse.* Il s'agit d'estimer le nombre de sources $N$ et les paramètres $theta$ à partir des seules mesures $y_1, dots, y_K$. Pour un nombre de sources fixé, on cherche les sources qui expliquent le mieux les mesures, c'est-à-dire qui minimisent l'écart entre mesures et modèle :

$ hat(theta) = op("arg min")_(theta) thin sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 quad "sous les contraintes" z_i in D, thin I_i >= 0 . $ <eq:probleme>


_Trois difficultés distinguent ce problème d'un simple ajustement de courbe. Le nombre de sources $N$ est inconnu, et le critère @eq:probleme décroît toujours lorsqu'on ajoute des sources : il faut donc un critère supplémentaire pour le choisir. Le modèle @eq:modele est linéaire en les intensités mais non linéaire en les positions, de sorte que le critère admet en général plusieurs minima locaux. Enfin, le signal en $1 \/ r^2$ varie lentement vu depuis le cercle de capteurs : deux sources proches produisent des mesures presque identiques, et leur séparation devient impossible dès que le bruit est trop fort._


== Descente de gradient

Comme vous l'avez compris nous cherchons un minimum : la solution la plus classique, et celle qui vient directement en tête, est une simple descente de gradient sur la fonction coût. C'est d'ailleurs ce qu'Orano a implémenté, et c'est une des méthode à laquelle nous comparerons les nôtres.

*Idée.* On fixe le nombre de sources $N$, que l'on suppose connu, et on part d'une position initiale $theta_0$. À chaque pas, on fait un petit déplacement dans la direction où le critère descend le plus vite, c'est-à-dire l'opposé du gradient, jusqu'à ce que plus rien ne bouge. Orano utilise l'écart quadratique non pondéré, où tous les capteurs comptent pareil :
$ L(theta) = 1/2 sum_(k=1)^K (Phi_theta (s_k) - y_k)^2 . $ <eq:perte-orano>

*Résolution.* Le gradient se calcule à la main à partir du modèle @eq:modele :
$ (partial L) / (partial I_i) = sum_k r_k thin phi(s_k, z_i), quad (partial L) / (partial z_i) = sum_k r_k thin I_i thin (2 (s_k - z_i)) / norm(s_k - z_i)^4 , $
où $r_k = Phi_theta (s_k) - y_k$ est le résidu du capteur $k$. On le retrouve à chaque pas, et on reste dans le domaine physique en projetant : les positions sont ramenées dans $D$ et les intensités négatives remises à 0.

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

Cette méthode présente donc de nombreuses limites, et nous verrons en @sec:resultats qu'elle échoue dès deux sources. Nous présentons maintenant des méthodes qui estiment simultanément le nombre de sources $N$, plus rapides et plus fiables dans l'obtention des résultats.

 
== Prony ( \@flo a toi d'expliquer mieux jcp comment faire sythetique ) (donner les limitaion et l'algo) 
*Idée.* On décompose les mesures en série de Fourier selon l'angle du capteur. Chaque source y contribue par une suite géométrique, si bien que les coefficients sont une somme de $N$ exponentielles dont les bases codent les positions des sources.

*Esquisse de la preuve* (calculs sautés).

+ Les capteurs sont en $R e^(i t_k)$ et les sources en $z_i = rho_i e^(i theta_i)$. On note $c_n = 1/K sum_k y_k e^(-i n t_k)$ les coefficients de Fourier des mesures $y_k$.
+ Le noyau de Poisson du disque unité est $P_r (t) = (1 - r^2) / (1 - 2 r cos t + r^2) = sum_(n in ZZ) r^abs(n) e^(i n t)$, pour $0 <= r < 1$. C'est la fonction qui donne une fonction harmonique à l'intérieur du disque à partir de ses valeurs au bord. Le noyau $1 \/ r^2$ entre capteur et source en est un multiple :
  $ 1 / abs(R e^(i t) - z_i)^2 = 1 / (R^2 - rho_i^2) P_(rho_i \/ R) (t - theta_i). $
  En sommant sur les sources, on obtient
  $ c_n = sum_(i=1)^N w_i u_i^n, quad u_i = overline(z_i) / R quad ("position"), quad w_i = I_i / (R^2 - rho_i^2) quad ("intensité"). $
+ Le polynôme $p(x) = product_i (x - u_i) = x^N + sum_k a_k x^k$ annule la suite : $c_(m+N) + sum_k a_k c_(m+k) = 0$ pour tout $m$. On obtient donc $a$ par
  $ min_a norm(H a + h)^2, quad H = [c_(m+k)], quad h = (c_(m+N))_m, $
  qui est un système linéaire de Hankel, exact sans bruit. Le rang de $H$ vaut $N$.
+ Les racines de $p$ sont les $u_i$, d'où les positions $z_i = R thin overline(u_i)$.
+ Les poids s'obtiennent par $min_w norm(V w - c)^2$ avec $V = [u_i^n]$, puis $I_i = w_i (R^2 - rho_i^2)$.

*Résultat.* Sans bruit, reconstruction exacte du nombre de sources, des positions et des intensités, dès $K >= 4N - 1$ capteurs équirépartis. Calcul direct, environ 1 ms.

== Franck-Wolf / Blasso 


*Idée.* Au lieu de chercher $N$ et les positions minimisant @eq:probleme : (ce qui est très difficile car problème non convexe), on cherche une distribution de sources représenté sous la forme de mesures $mu = sum_i I_i thin delta_(z_i)$ qui minimise un critère *convexe* :
$ min_(mu >= 0) thin 1/2 sum_(k=1)^K (y_k - sum_i I_i thin phi(s_k, z_i))^2 + lambda sum_i I_i . $ <eq:blasso>
$lambda$ est le « prix » d'une unité d'intensité (Nous utilisont la norme TV) : une source n'est gardée que si elle explique assez de signal pour le payer. $N$ en découle de cette minimisation.

\

*Résolution* On pose le résidu $r_k = y_k - sum_i I_i thin phi(s_k, z_i)$, et
$ eta(z) = 1/lambda sum_k phi(s_k, z) thin r_k , $
la ressemblance entre le résidu et le signal d'une source placée en $z$ .Nous nommons critère la fonctionnel que nous voulons minimiser dans  @eq:blasso Ajouter une petite source $epsilon$ en $z$ change  le critère de $epsilon lambda (1 - eta(z))$ : si $eta(z) > 1$, ajouter une source en $z$ fait baisser le critère ; si $eta <= 1$ partout, plus rien ne l'améliore, et comme le problème est convexe, on est au minimum global.

\ 

*Algorithme.* On part de zéro source ($r = y$) et on répète :
+ *Où ajouter ?* On cherche le maximum $z^star$ de $eta$ (grille fine du domaine, puis affinage). C'est là que le résidu ressemble le plus à une source, donc là qu'un ajout fait le plus baisser le critère.
+ *Faut-il ajouter ?* Si $eta(z^star) <= 1$, aucune source ne paie plus son prix : on s'arrête, la solution est certifiée optimale et $N$ est le nombre de sources placées.
+ *Ajouter.* Sinon, on place une source en $z^star$ et on recalcule toutes les intensités, positions fixées. À positions fixées, le problème est convexe en $I$et se résout exactement. 
+ *Glisser.* On ajuste ensemble positions et intensités par descente de gradient. Ce n'est pas convexe en $z$, mais on part de très près : c'est une correction locale.
+ *Nettoyer.* On supprime les sources d'intensité nulle, on fusionne celles qui se superposent, et on revient en 1 avec le nouveau résidu.
À la fin, on recalcule les intensités sans pénalité (débiaisage), car $lambda$ les a tirées vers le bas.

*Remarque* En pratique nous devons remplacer $phi(z)$ par $phi(z) \/ norm(phi(z))$. Sinon les sources près des capteurs, qui donnent 215 fois plus de signal on toujours $mu>1 $ ici, et des sources parasites apparaissent aux coins.

*Garantie* (Duval–Peyré, 2015) #text(fill:red)[ a faire bib]. Succès exact si les $3N$ colonnes $phi(z_i), partial_x phi(z_i), partial_y phi(z_i)$ sont indépendantes (il faut $K >= 3N$) et si le certificat idéal reste sous 1 hors des sources.

*Limitations.* Le résultat dépend du paramètre $lambda$, à régler selon le niveau de bruit : trop petit, des sources parasites apparaissent près des vraies ; trop grand, les sources faibles sont perdues. La pénalité biaise aussi les intensités vers le bas, d'où le débiaisage final, et la méthode décroche quand le bruit devient fort ($sigma gt.tilde 2 dot 10^(-3)$) du au fait que les hypothèses ne sont pas vérifiées. 

== ML + BIC
*Idée.* On sépare les deux questions que le Frank–Wolfe mélange dans $lambda$ : où sont les sources (maximum de vraisemblance, sans pénalité) et combien il y en a (critère BIC, sans paramètre à régler). Les deux découlent de la loi $p(y | dot)$ des mesures.

*D'où vient le $chi^2$.* D'après le modèle de bruit, $y_k tilde cal(N)(Phi_theta (s_k), sigma_k^2)$, indépendamment pour chaque capteur. La vraisemblance est donc
$ p(y | theta) = product_(k=1)^K 1 / (sqrt(2 pi) thin sigma_k) exp(-1/2 ((y_k - Phi_theta (s_k)) / sigma_k)^2) prop e^(-chi^2(theta) \/ 2), quad chi^2(theta) = sum_(k=1)^K ((y_k - Phi_theta (s_k)) / sigma_k)^2 . $
Maximiser la vraisemblance revient donc exactement à résoudre @eq:probleme : on minimise l'écart aux mesures en unités de bruit, chaque capteur étant pondéré par sa fiabilité $1 \/ sigma_k$8.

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


= Resultats <sec:resultats>
// Synthèse des résultats (≈ 4 pages). À inclure sous « = Résultats » :
//   #include "synthese_resultats.typ"
// Figures : images/fig_deux_sources (partie 1), images/cr_exemple, cr_bruit, cr_defaut (partie 2),
// produites par figures_compte_rendu.py à partir de results/sources/comparaison_*.jsonl.

== Conditions des calculs

Le hangar, le modèle de mesure et les dispositions de capteurs sont décrits en @sec:cadre ; sauf mention contraire, on se place dans le cadre du projet ($sigma = 10^(-3)$, $I_c = 50 S$). Les calculs ont été faits sur un processeur Intel Core i5-10210U (4 cœurs), sans carte graphique dédiée, en environ 3 h 30 au total. Chaque cas est testé sur 100 tirages, identiques pour toutes les méthodes ; les sources estimées à moins de 0,1 l'une de l'autre sont regroupées en une seule. On donne la proportion de réussite ou de détection, la médiane des erreurs et des temps, et un intervalle de confiance à 95 % par bootstrap.

== Deux sources : la méthode d'Orano ne fonctionne pas

*Le test.* Orano a retenu l'approche la plus simple : une descente de gradient sur l'écart quadratique non pondéré, à laquelle on donne le vrai nombre de sources, testée sur *deux sources* dont l'une est $x$ fois plus intense que l'autre ($I_1 = x I_2$). Nous avons refait ce test avec 100 tirages pour chaque $x in {1, 3, 10, 30, 100, 300}$, d'abord dans les conditions d'Orano (sans bruit, sans source centrale), puis dans le cadre du projet ($sigma = 10^(-3)$, $I_c = 50 S$). Au total, 1 800 tirages par méthode _(6 valeurs de $x$, 3 cadres, 100 tirages)_ ; _l'intervalle de confiance à 95 % d'un taux de réussite est d'au plus $plus.minus 10$ points (pour les phases ou nous avons 50% de réussite), et d'environ $plus.minus 3$ points près de 0 % ou de 100 %._
#figure(
  image("images/fig_deux_sources_fusion.png", width: 100%),
  caption: [Cas à deux sources, 100 tirages par point. Un tirage est *réussi* si les deux sources sont retrouvées chacune à moins de 0,1 (en haut) ou de 0,5 (en bas) de leur vraie position ; le taux de réussite est la proportion de tirages réussis, avec son intervalle de confiance à 95 % (bandes). (a, d) Conditions d'Orano ; croix : résultats d'Orano. (b, e) Cadre du projet, cercle seul (traits pleins) et cercle + grille (pointillés). (c) Conditionnement $kappa$ à la solution (médiane et quartiles). La descente de gradient échoue d'autant plus que le conditionnement augmente, alors que nos méthodes n'y sont pas sensibles.],
) <fig:deux-sources>

*La descente échoue dès deux sources, nos méthodes réussissent.* Même sans bruit et en connaissant $N$, la réussite de la descente passe de 71 % à $x = 1$ à 13 % à $x = 100$ et 2 % à $x = 300$ (@fig:deux-sources a), ce qui reproduit la tendance observée par Orano. Dans les mêmes conditions, ML + BIC et le Frank–Wolfe réussissent dans 100 % des tirages.

*La cause est le conditionnement.* La position de la source faible n'agit sur les mesures qu'à travers son intensité $I_2$ : la perte est donc environ $x^2$ fois plus plate dans ces directions que dans celles de la source forte. Le conditionnement $kappa = lambda_max \/ lambda_min$ de la perte croît comme $x^(1","8)$ et atteint $4 dot 10^5$ à $x = 100$ (@fig:deux-sources c). Or une descente de gradient demande de l'ordre de $kappa$ itérations : 55 % des descentes s'arrêtent sur leur budget de 20 000 itérations sans avoir convergé, et 6 % « éteignent » une source (son intensité tombe à 0 et elle ne bouge plus). Gauss–Newton, qui part du même point avec le même critère mais corrige la courbure, réussit dans 100 % des tirages : l'échec vient bien de l'algorithme de descente, pas du problème.

*Dans le cadre du projet, l'écart se creuse* (@fig:deux-sources b). Avec la grille de capteurs, la descente échoue dans 100 % des tirages : le critère non pondéré présente un pic sur chaque capteur et elle s'arrête dans un minimum local. ML + BIC réussit dans 86 à 100 % des tirages. Sur le cercle seul, ML + BIC réussit aussi souvent que Gauss–Newton parti des vraies sources (43 % à $x = 1$) : il atteint la limite de ce que les données permettent.

*Relâcher la tolérance ne sauve pas la descente* (@fig:deux-sources d, e). À 0,5 près, sa réussite dans les conditions d'Orano passe de 71 % à 82 % à $x = 1$, mais reste à 13 % à $x = 100$ et 2 % à $x = 300$ : ses échecs ne sont pas des sources légèrement mal placées, mais des sources restées loin de leur cible. Dans le cadre du projet, sur le cercle, ML + BIC retrouve les deux sources à 0,5 près dans 88 % des tirages à $x = 1$ (contre 78 % pour la descente, qui connaît pourtant $N$), et l'écart se maintient jusqu'à $x = 100$ (18 % contre 11 %). Avec la grille, ML + BIC réussit dans 96 à 100 % des tirages, la descente dans aucun.

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *Conclusion.* La méthode d'Orano ne fonctionne pas dès deux sources, même sans bruit et en connaissant leur nombre, à cause du conditionnement du problème. Nos méthodes ne souffrent pas de ce défaut. Nous comparons maintenant nos trois méthodes, qui estiment elles-mêmes le nombre de sources, au-delà de deux sources.
]
== Plus de deux sources : comparaison de nos trois méthodes

*Protocole.* On teste $N in {2, 4, 6, 10}$ sources, en faisant varier un paramètre à la fois autour du cadre du projet (bruit, intensité de la source centrale, nombre de sources) : 48 cas de 100 tirages, soit 4 800 tirages et 14 400 reconstructions par disposition de capteurs. Prony n'utilise que les capteurs du cercle. Après regroupement des sources proches, une vraie source est *détectée* si une source estimée est à moins de 0,5 ; pour les sources détectées, on mesure l'*erreur de position* qui est calculé par cette méthode.

Pour chaque vraie source $z_i$, on note $d_i = norm(hat(z)_i - z_i)$ sa distance à la source estimée qui lui est appariée, et on la dit détectée si $d_i < 0","5$. Sur les 100 tirages d'un point, le taux de détection est la part des vraies sources détectées, et l'erreur de position est la médiane des $d_i$ des sources détectées :
$ tau = (\# {i : d_i < 0","5}) / (100 N), quad e = op("médiane")_(d_i < 0","5) thin d_i . $ <erreur_3_sources>
Les intervalles de confiance à 95 % des taux de détection valent environ $plus.minus 5$ points sur le cercle et $plus.minus 1$ point avec la grille, ce qui est petit devant les écarts commentés ci-dessous.
#figure(
  image("images/cr_exemple.png", width: 88%),
  caption: [Un tirage à $N = 6$ dans le cadre du projet. Cercles noirs : vraies sources (nombres : intensités) ; pointillés : zone de détection de rayon 0,5 ; symboles colorés : sources estimées après fusion. Sur le cercle, les sources proches de la source centrale sont manquées ; avec la grille, ML + BIC et le Frank–Wolfe les retrouvent toutes.],
) <fig:exemple>

*Ce que « détecter » veut dire* (@fig:exemple). Sur le cercle seul, les trois méthodes retrouvent les trois sources proches des coins, mais manquent les trois autres : les deux sources les plus proches de la source centrale (intensités 45 et 23) sont confondues en une seule, et la source d'intensité 9 est placée trop loin. Avec la grille, ML + BIC et le Frank–Wolfe retrouvent les 6 sources ; Prony, qui n'utilise que le cercle, reste à 3.

#figure(
  image("images/fig_comparaison.png", width: 100%),
  caption: [Comparaison des trois méthodes, 100 tirages par point. Une vraie source est *détectée* si une source estimée est à moins de 0,5 ; $tau$ est la part des vraies sources détectées et $e$ la médiane de la distance des sources détectées à leur vraie position (@erreur_3_sources). (a–c) $tau$ et (e–g) $e$ en fonction du bruit $sigma$, pour $N = 4$, 6 et 10 ($I_c = 50 S$). (d) $tau$ selon l'intensité de la source rapportée à $S$ (cadre du projet, 2 000 sources). (h) Temps de calcul médian. Traits pleins : cercle ; pointillés : cercle + grille. Bandes : intervalle de confiance à 95 % pour $tau$, quartiles pour $e$ et le temps. Sur le cercle, au plus la moitié des sources est détectée, et ce sont les plus faibles qui manquent ; avec la grille, ML + BIC détecte presque tout, avec une erreur proportionnelle au bruit.],
) <fig:comparaison>

*Sur le cercle, on ne détecte pas plus de la moitié des sources* (@fig:comparaison a–c). Dans le cadre par défaut, ML + BIC détecte 50 % des sources à $N = 4$ et 22 % à $N = 10$ ; même avec dix fois moins de bruit ($sigma = 10^(-4)$), il plafonne à 76 % et 38 %. Le Frank–Wolfe et Prony font nettement moins bien (33 % et 31 % à $N = 4$). Les sources détectées le sont à environ 0,1 près (de 0,03 à 0,2), quel que soit le bruit (@fig:comparaison e–g) : le cercle situe certaines sources à peu près, mais en manque beaucoup.

*Avec la grille, ML + BIC détecte presque tout, avec une erreur proportionnelle au bruit.* Il détecte au moins 99 % des sources dans le cadre par défaut et encore 94 % à $sigma = 10^(-2)$ et $N = 10$. Son erreur de position est proportionnelle à $sigma$ : de $6 dot 10^(-5)$ à $6 dot 10^(-3)$ à $N = 4$ quand $sigma$ passe de $10^(-4)$ à $10^(-2)$, comportement attendu d'un estimateur du maximum de vraisemblance. Le Frank–Wolfe suit de près à faible bruit, avec une erreur 2 à 4 fois plus grande, puis décroche au-delà de $sigma approx 2 dot 10^(-3)$ : à $sigma = 10^(-2)$, il ne détecte plus que 84 % des sources à $N = 4$ et 69 % à $N = 10$.

*La source centrale agit comme le bruit.* Le bruit au capteur $k$ vaut $sigma y_k^"brut"$, et $y_k^"brut"$ est dominé par la source centrale : multiplier $I_c$ par 10 revient à peu près à multiplier $sigma$ par 10. Sans source centrale, ML + BIC détecte 88 % des sources à $N = 4$ sur le cercle, contre 50 % avec $I_c = 50 S$. Avec la grille, il en détecte encore 97 % à $N = 10$ et $I_c = 200 S$.

*Ce sont les sources faibles qu'on rate* (@fig:comparaison d). Sur le cercle, ML + BIC détecte 55 % des sources qui portent plus de 20 % de l'intensité totale, mais seulement 9 % de celles qui en portent moins de 2 %. Avec la grille, il détecte 93 % de ces sources très faibles, pourtant 2 500 fois moins intenses que la source centrale, et 100 % des autres ; le Frank–Wolfe en détecte 78 %.

*Temps de calcul* (@fig:comparaison h). Prony répond en 1 ms quel que soit $N$. Sur le cercle, le Frank–Wolfe prend 0,06 à 0,14 s et ML + BIC 0,2 à 0,5 s. Avec la grille, les deux méthodes deviennent plus coûteuses : 0,3 à 4,6 s pour le Frank–Wolfe et 0,5 à 8,6 s pour ML + BIC à $N = 10$, ce qui reste négligeable devant la durée d'une campagne de mesures.

#block(fill: luma(242), inset: 8pt, radius: 4pt, width: 100%)[
  *À retenir.*
  + *ML + BIC est la meilleure méthode dans tous les cas*, sans réglage : il détecte le plus de sources, en particulier les plus faibles, estime correctement leur nombre et les localise avec une erreur proportionnelle au bruit.
  + *Le facteur limitant est la disposition des capteurs, pas la méthode.* Sur le cercle seul, la source centrale masque la moitié des sources dès $N = 4$ ; avec des capteurs dans le hangar, ML + BIC détecte 99 % de 10 sources à environ $10^(-3)$ près.
  + Le Frank–Wolfe est un bon second, deux fois plus rapide, mais moins précis, plus fragile au bruit, et il ajoute de petites sources parasites ; Prony est instantané mais ne sert que de point de départ.
]


= Introduction

#lorem(80)

#lorem(60)

== Une sous-section

Texte avec des mathématiques en ligne, $integral_0^1 f(x) dif x = sum_n a_n$, et une équation numérotée :
$ E = m c^2 . $ <eq:energie>
On peut y faire référence : @eq:energie.

=== Une sous-sous-section

#theoreme[Tout espace contractile a un groupe fondamental trivial.]

#preuve[Évident.]

#definition(titre: "lacet")[Un lacet est une application continue $gamma : [0, 1] -> X$ telle que $gamma(0) = gamma(1)$.]

#rappel[Un rappel s'écrit en caractères droits.]

Voici une liste :
- un premier élément ;
- un second élément.

On peut aussi faire une liste numérotée :
+ de 1 ;
+ de 2.



= Deuxième section avec un titre plus long

#lorem(50)

#bibliography("biblio.bib", title: "Références", style: "ieee")
