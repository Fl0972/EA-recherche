#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(lang: "fr", size: 11pt)
#set par(justify: true)
#set heading(numbering: "1.")
#show heading.where(level: 1): set block(above: 1.6em, below: 0.8em)

#let encadre(corps) = block(fill: luma(242), inset: 10pt, radius: 4pt, width: 100%, corps)
#let enonce(nom, corps) = block(above: 1.1em)[*#nom.* #emph(corps)]

#align(center)[
  #text(17pt, weight: "bold")[Localisation de sources sur un cercle]\
  #v(2pt)
  #text(12pt)[Méthode par fonction rationnelle (AAA) et moindres carrés]
]

#v(1em)

#encadre[
  *En bref.* Les mesures réelles faites sur le cercle se transforment, par une FFT dont on ne garde que les fréquences négatives, en une fonction holomorphe $C(z) = sum_i m_i \/ (z - z_i)$. Les sources sont exactement les pôles de $C$. L'algorithme AAA approche $C$ par une fraction rationnelle et donne le nombre de sources et leurs positions approximatives. Des moindres carrés sur les mesures brutes affinent ensuite le résultat.
]

= Le problème

On identifie $RR^2$ à $CC$ et on place le centre du cercle en $0$. Les $K$ capteurs sont aux points $z_k = R e^(i t_k)$, avec $t_k = t_0 + 2 pi k \/ K$. Les $N$ sources ponctuelles sont aux points $z_i$ du disque $abs(z) < R$, avec des intensités $I_i > 0$. Le capteur $k$ mesure
$ Phi_k = sum_(i=1)^N I_i / abs(z_k - z_i)^2. $
On cherche $N$, les $z_i$ et les $I_i$. On note $rho_i = abs(z_i)$ et
$ w_i = I_i / (R^2 - rho_i^2) > 0, quad m_i = w_i z_i. $

= Du signal réel à une fonction holomorphe

== Le signal n'est pas holomorphe, mais sa restriction au cercle l'est

$Phi$ dépend de $z$ _et_ de $overline(z)$, puisque $abs(z - z_i)^2 = (z - z_i)(overline(z) - overline(z_i))$. Ce n'est pas un carré $(z - z_i)^2$ : on multiplie le facteur par son conjugué.

Sur le cercle, et seulement là, on a $overline(z) = R^2 \/ z$. On peut donc remplacer chaque terme par une fonction de $z$ seul :
$ I_i / abs(z - z_i)^2 = (I_i z) / ((z - z_i)(R^2 - overline(z_i) z)) quad "pour" abs(z) = R. $
Cette fonction rationnelle a deux pôles simples, en $z_i$ (intérieur) et en $R^2 \/ overline(z_i)$ (extérieur). Sa décomposition en éléments simples est
$ (I_i z) / ((z - z_i)(R^2 - overline(z_i) z)) = underbrace((w_i z_i) / (z - z_i), "pôle intérieur") + underbrace((w_i R^2) / (R^2 - overline(z_i) z), "pôle extérieur"). $

#encadre[
  *Le pôle extérieur n'est pas une source.* C'est un artefact du remplacement $overline(z) = R^2 \/ z$, qui n'est valable que sur le cercle. Avec une source en $z_1 = 0.5$ et $R = 1$, le pôle extérieur est en $2$. En ce point, le vrai signal vaut $I \/ 2.25$, une valeur finie, alors que la fonction rationnelle est infinie. Les deux fonctions coïncident sur le cercle et diffèrent ailleurs.
]

== Séparer les fréquences

Sur le cercle, on développe les deux termes en série géométrique :
- le terme intérieur vaut $sum_(n >= 1) w_i (z_i \/ z)^n$ et ne contient que des fréquences _négatives_ $e^(-i n t)$ ;
- le terme extérieur vaut $sum_(n >= 0) w_i (overline(z_i) z \/ R^2)^n$ et ne contient que la constante et les fréquences positives.

Si $Phi(t) = sum_m hat(c)_m e^(i m t)$, garder les fréquences négatives revient à garder les termes intérieurs :
$ C(z) = sum_(n >= 1) hat(c)_(-n) e^(-i n t) = sum_(i : z_i != 0) m_i / (z - z_i), quad hat(c)_(-n) = sum_i w_i (z_i / R)^n. $
Comme $Phi$ est réel, $hat(c)_n = overline(hat(c)_(-n))$ : la partie positive est la conjuguée de la partie négative, et on ne perd rien. On a $Phi = hat(c)_0 + 2 "Re" C$ sur le cercle.

== Ce qu'on lit sur $C$

- *Positions* : les pôles de $C$ sont les sources hors du centre.
- *Intensités* : le résidu en $z_i$ vaut $m_i = w_i z_i$, d'où $w_i = m_i \/ z_i$ et $I_i = w_i (R^2 - rho_i^2)$.
- *Contrôle gratuit* : $w_i > 0$, donc le résidu $m_i$ a le même argument que le pôle $z_i$. Un pôle qui ne vérifie pas cette relation est un artefact.
- *Source centrale* : elle donne $m = 0$ et n'apparaît pas dans $C$. On la retrouve grâce à $hat(c)_0 = sum_i w_i$ (toutes les sources) : $I_"centre" = R^2 (hat(c)_0 - sum_(z_i != 0) w_i)$.
- *Ambiguïté miroir* : une source extérieure en $z$ produirait sur le cercle les mêmes mesures qu'une source intérieure en $R^2 \/ overline(z)$. On lève l'ambiguïté en supposant les sources dans le disque.

= Combien de sources peut-on voir ?

Les coefficients $hat(c)_(-n)$ décroissent comme $(rho_max \/ R)^n$, alors que le bruit est le même pour tous les $n$. Seules les $L$ premières fréquences dépassent le bruit, avec à peu près
$ L approx ln("signal" \/ "bruit par coefficient") / ln(R \/ rho) . $
Chaque source hors du centre a deux inconnues complexes, $z_i$ et $m_i$, et l'on dispose de $L$ coefficients complexes utiles. Il faut donc
$ L >= 2N. $
*Aucune méthode ne peut voir plus de $L \/ 2$ sources hors du centre.* Diviser le bruit par un facteur $q$ (par moyennage ou avec plus de capteurs) ne fait gagner qu'environ $ln q \/ ln(R \/ rho)$ fréquences.

= L'algorithme AAA

== Le principe

On connaît $F_k = C(z_k)$ aux $K$ capteurs, et l'on cherche une fraction rationnelle $r$ telle que $r(z_k) approx F_k$. Comme $C = P \/ Q$ avec $Q(z) = product_i (z - z_i)$ de degré $N$ et $deg P <= N - 1$, $C$ est elle-même une fraction rationnelle. Si $r$ est bien trouvée, ses pôles donnent les sources.

Chercher directement les $z_i$ est un problème non linéaire, puisqu'ils sont au dénominateur. AAA contourne cette difficulté en écrivant $r$ sous forme barycentrique.

== La forme barycentrique

$ r(z) = n(z) / d(z), quad n(z) = sum_(j=1)^m (w_j f_j) / (z - t_j), quad d(z) = sum_(j=1)^m w_j / (z - t_j), $
où les $t_j$ sont des _points support_ choisis parmi les capteurs, $f_j = F(t_j)$, et les $w_j$ sont des poids complexes. Ici, $w_j$ désigne les poids de l'algorithme, à ne pas confondre avec les poids physiques $w_i$.

- C'est une fraction rationnelle : en multipliant par $product_j (z - t_j)$, numérateur et dénominateur deviennent des polynômes de degré au plus $m - 1$.
- Elle interpole aux points support : $r(t_j) = f_j$.
- Ses pôles sont les zéros de $d$, et non les $t_j$, qui se simplifient.
- Cette forme est stable numériquement, contrairement aux coefficients dans la base $1, z, z^2, dots$

*Exemple.* Avec deux points support, $d$ s'annule en $z = (w_1 t_2 + w_2 t_1) \/ (w_1 + w_2)$. Le pôle est un barycentre de $t_1$ et $t_2$ à poids complexes, donc il peut se trouver n'importe où dans le plan, en particulier dans le disque.

== Les itérations

On part de la constante égale à la moyenne des $F_k$, puis on répète :
+ *Choix du point.* On ajoute comme point support le capteur où l'erreur $abs(F_k - r(z_k))$ est maximale. Les points se placent ainsi là où la fonction est la plus difficile à approcher, c'est-à-dire près des sources proches du cercle.
+ *Choix des poids.* L'erreur vraie $F - n \/ d = (F d - n) \/ d$ est non linéaire en $w$. On minimise l'erreur _linéarisée_ $F d - n$ sur les capteurs qui ne sont pas des points support :
  $ F_k d(z_k) - n(z_k) = sum_(j=1)^m w_j (F_k - f_j) / (z_k - t_j) = (A w)_k. $
  $A$ est une _matrice de Loewner_. On minimise $norm(A w)$ sous la contrainte $norm(w) = 1$ : la solution est le vecteur singulier associé à la plus petite valeur singulière de $A$ (une SVD).
+ *Arrêt.* On s'arrête quand $max_k abs(F_k - r(z_k))$ passe sous la tolérance.

À la fin, les pôles sont les zéros de $d$, calculés comme valeurs propres généralisées d'une petite matrice de taille $(m+1) times (m+1)$. Les résidus se calculent ensuite, par formule directe ou par moindres carrés.

== Comportement sur notre problème

- *Sans bruit.* Avec $m = N + 1$ points support, $r$ peut représenter $C$ exactement. L'erreur tombe à la précision machine et l'algorithme s'arrête : il a trouvé $N$ tout seul.
- *Avec bruit.* Si la tolérance est sous le niveau de bruit, l'algorithme ajoute des pôles pour ajuster le bruit. Ces pôles parasites viennent avec un zéro presque au même endroit et un résidu minuscule : ce sont les _doublets de Froissart_. Il faut donc régler la tolérance au-dessus du bruit, puis filtrer les pôles.

== Points forts et points faibles

#table(
  columns: (1fr, 1fr),
  inset: 7pt,
  stroke: 0.5pt + luma(180),
  table.header([*Points forts*], [*Points faibles*]),
  [Pas besoin de connaître $N$ ni de fournir un point de départ.], [Interpole exactement aux points support, bruit compris.],
  [Stable numériquement grâce à la forme barycentrique.], [Critère linéarisé : ce n'est pas la vraie solution des moindres carrés, donc les pôles sont légèrement biaisés.],
  [Rapide : une SVD par itération.], [N'impose pas la structure physique (pôles dans le disque, $w_i > 0$) : il faut trier après.],
)

AAA sert donc à obtenir *combien* il y a de sources et *où elles sont à peu près*. Le résultat final vient des moindres carrés.

= Raffinement par moindres carrés

On fixe le nombre de sources trouvé (en ajoutant la source centrale) et l'on résout
$ min_(z_i, I_i) sum_(k=1)^K (Phi_k - sum_i I_i / abs(z_k - z_i)^2)^2 quad "avec" I_i >= 0, quad abs(z_i) < R, $
en partant du résultat d'AAA. C'est le vrai problème des moindres carrés sur les mesures brutes, et l'estimateur naturel pour un bruit blanc gaussien. Il corrige le biais d'AAA et celui de la coupure en fréquence. Le problème est non convexe, d'où l'importance d'un bon point de départ.



= Limites et pistes

- La limite principale est $N <= L \/ 2$, et $L$ ne croît que comme le logarithme du rapport signal sur bruit.
- Si le bruit est proportionnel au signal, la grosse source centrale noie les petites. Si le bruit est additif et indépendant du signal, elle ne gêne plus.
- Les moindres carrés peuvent s'arrêter dans un minimum local si AAA rate une source ou en ajoute une fausse.
- Ajouter des contraintes physiques connues (zone plus petite que le disque, nombre maximal de sources) aide dans les cas limites.
