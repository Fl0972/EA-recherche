#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(lang: "fr", size: 11pt)
#set par(justify: true)
#set heading(numbering: "1.")
#show heading.where(level: 1): set block(above: 1.6em, below: 0.8em)

#let encadre(corps) = block(fill: luma(242), inset: 10pt, radius: 4pt, width: 100%, corps)
#let enonce(nom, corps) = block(above: 1.1em)[*#nom.* #emph(corps)]

#align(center)[
  #text(17pt, weight: "bold")[Localisation de dépôts radioactifs par mesures neutroniques]\
  #v(2pt)
  #text(12pt)[État de l'art : reconstruction, super-résolution et apprentissage]
]

#v(1em)

#encadre[
  *En bref.* La localisation de sources de neutrons à partir de comptages est un problème inverse linéaire à bruit poissonnien, étudié sous trois angles qui se rejoignent. La tomographie d'émission a produit l'algorithme MLEM et ses variantes, aujourd'hui appliqués au démantèlement (Fukushima). Le traitement du signal et l'approximation rationnelle (ESPRIT, matrix pencil, AAA) extraient des sources ponctuelles sans grille. La théorie de la super-résolution (BLASSO) fournit les garanties : la récupération est stable dès que les sources sont assez séparées et assez intenses. L'apprentissage profond s'y greffe sous forme de réseaux déroulés. Le point faible commun à toute la littérature est la détection de sources faibles à côté de sources fortes, c'est-à-dire précisément notre difficulté.
]

= Cadre et notations

La pièce est discrétisée en cellules $j$ portant des intensités inconnues $q_j >= 0$. La source principale, d'intensité $q_0$, est au centre. Le détecteur $i$ compte, pendant un temps absorbé dans la matrice $A$,
$ y_i tilde cal(P)(lambda_i), quad lambda_i = sum_j A_(i j) q_j + A_(i 0) q_0 + b_i, $
où $A_(i j)$ est la probabilité qu'un neutron émis en $j$ soit détecté en $i$ et $b_i$ le bruit de fond. Dans le modèle simplifié sans atténuation, $A_(i j)$ est proportionnel à $1 \/ abs(d_i - x_j)^2$.

Lorsque les $K$ capteurs sont répartis sur un cercle de rayon $R$ et que les $N$ sources sont ponctuelles, en $z_i$ avec des intensités $I_i$, on pose $w_i = I_i \/ (R^2 - abs(z_i)^2)$ et $m_i = w_i z_i$. Les mesures se ramènent alors à la fonction rationnelle
$ C(z) = sum_(i=1)^N m_i / (z - z_i), $
dont les pôles sont les sources. Une source exactement au centre a $m_i = 0$ : elle disparaît de $C$.

Le problème a une solution unique, mais il est mal posé au sens de Hadamard : ni l'existence ni la stabilité ne sont garanties. Il n'est bien posé qu'au sens de Tikhonov, sur un ensemble compact de configurations (sources séparées d'au moins $delta$, intensités au-dessus de $I_min$, positions dans un disque de rayon $r < R$).

= Travaux fondateurs

== Maximum de vraisemblance et algorithme EM

Shepp et Vardi [1] introduisent en 1982, pour la tomographie par émission de positons, la reconstruction par maximum de vraisemblance sous modèle de Poisson. Ils obtiennent la mise à jour multiplicative
$ q_j^((k+1)) = q_j^((k)) / (sum_i A_(i j)) sum_i A_(i j) y_i / lambda_i^((k)), $
en introduisant des données complètes non observées : le nombre de coups reçus par le détecteur $i$ en provenance de la cellule $j$. L'algorithme préserve la positivité et fait croître la vraisemblance à chaque itération. Il présente une semi-convergence : les dernières itérations ajustent le bruit, d'où l'usage d'un arrêt précoce ou d'une pénalité. Lange et Carson [2] l'étendent à la transmission. Hudson et Larkin [3] l'accélèrent d'un ordre de grandeur avec les sous-ensembles ordonnés (OSEM), devenus le standard clinique. Le même algorithme existe en astronomie sous le nom de Richardson–Lucy [4, 5].

== Méthodes à sous-espace

Pour un signal de la forme $c_n = sum_i w_i u_i^n$, la matrice de Hankel $H_(k l) = c_(k + l)$ se factorise par une matrice de Vandermonde et est de rang $N$. MUSIC [6] exploite l'orthogonalité entre sous-espace signal et sous-espace bruit. ESPRIT [7] exploite l'invariance par décalage : les $u_i$ sont les valeurs propres d'une petite matrice obtenue par moindres carrés sur les vecteurs singuliers dominants. Le matrix pencil de Hua et Sarkar [8] en est une variante proche et simple à implémenter. Ces méthodes remplacent avantageusement la méthode de Prony, exacte sans bruit mais très instable, car la troncature de la SVD sépare le signal du bruit avant l'extraction des racines.

== Approximation rationnelle

Puisque les sources sont les pôles de $C$, on peut les obtenir par approximation rationnelle. L'algorithme AAA de Nakatsukasa, Sète et Trefethen [9] construit une approximation sous forme barycentrique en choisissant ses points d'appui de façon gloutonne. Il est robuste et ne demande pas de fixer le degré à l'avance. La théorie de Padé [10] apporte un outil de diagnostic : en présence de bruit, les pôles en excès apparaissent sous forme de doublets de Froissart, un pôle presque confondu avec un zéro et de résidu quasi nul. On peut ainsi rejeter les sources fictives et estimer $N$.

= Localisation de sources en démantèlement nucléaire

== MLEM et calcul adjoint

Le démantèlement de Fukushima Daiichi a suscité plusieurs travaux directement transposables. Une étude présentée à M&C 2017 [11] modélise les sources comme des points émetteurs de neutrons et estime leurs taux d'émission par MLEM et par pseudo-inverse de Moore–Penrose. La matrice $A$ y est calculée par *transport adjoint* : un seul calcul de flux adjoint par détecteur donne la probabilité de détection depuis toutes les cellules. C'est la méthode à retenir pour dépasser le modèle en $1 \/ r^2$ et intégrer murs, blindages et diffusion à coût raisonnable.

Pour la localisation sous eau des débris de combustible avec de petites chambres à fission [12], la localisation est aussi posée comme un problème inverse résolu par MLEM. Pour un flux thermique au détecteur de l'ordre de $10 thin "n" dot "cm"^(-2) dot "s"^(-1)$, la résolution obtenue dans le plan radial est de l'ordre de 10 à 100 cm².

== Approches bayésiennes et paramétriques

Hykes et Azmy [13] cartographient des sources de distribution spatiale arbitraire avec peu de détecteurs, par une approche bayésienne qui fournit aussi une estimation de la confiance dans la carte. Sur données expérimentales, les intensités estimées étaient justes à un facteur dix près, ce qui illustre la difficulté de la quantification.

Miller et Charlton [14] adoptent le point de vue paramétrique : ils minimisent l'écart quadratique entre mesures prédites et observées, avec une prédiction issue de l'équation de transport des neutrons en 3D, et déplacent la source par descente de gradient, le gradient étant obtenu par transport adjoint.

Pour la matière retenue dans les installations de procédé (le _holdup_, terme à utiliser pour la recherche bibliographique), une approche par multilatération fondée sur la loi en $1 \/ r^2$ [16] localise une source de neutrons à environ 18 cm près en simulation MCNP, et à environ 5 cm près expérimentalement.

== Le problème des sources faibles

Une étude récente par caméra Compton [15] localise plusieurs sources de césium 137 en 3D. Elle réussit pour les sources fortes, mais les sources faibles restent difficiles à cause du recouvrement des signaux et des fluctuations de comptage. On retrouve exactement la difficulté posée par la source principale.

= Mesure active et capteurs mobiles

Lorsque les mesures sont acquises par un robot, la trajectoire peut être choisie en fonction de l'information attendue. Lázna et Žalud [17] estiment en continu, par filtre particulaire régularisé, des sources dont le nombre est inconnu. Leur trajectoire guidée par l'information réduit d'environ 40 % le temps d'exploration, mais les sources de faible intensité restent mal localisées.

Pour l'inspection aérienne [18], chaque source est décrite par sa position et son intensité, et le modèle peut être enrichi de moments dipolaires et quadripolaires pour des distributions étendues. Dans la plupart des travaux de ce domaine, le nombre de sources est choisi par mélange de gaussiennes et critères d'information (AIC ou BIC).

Ces méthodes relèvent de la planification d'expériences : la mesure suivante est placée là où elle réduit le plus l'incertitude, mesurée par exemple par l'information de Fisher
$ cal(I) = sum_i (nabla lambda_i)(nabla lambda_i)^top / lambda_i. $
Le facteur $1 \/ lambda_i$ montre que les positions proches de la source principale sont peu informatives.

= Super-résolution sans grille

== Le BLASSO

Le BLASSO, introduit par De Castro et Gamboa [19], remplace la norme $ell^1$ du LASSO par la variation totale d'une mesure. Il évite ainsi toute grille de discrétisation :
$ min_(mu >= 0) quad 1/2 norm(Phi mu - y)^2 + lambda norm(mu)_("TV"). $
Les sources sont les masses de Dirac de la mesure solution. Pour des données poissonniennes, on peut remplacer l'attache quadratique par la divergence de Kullback–Leibler, ce qui relie directement le BLASSO à MLEM.

== Garanties de récupération

Candès et Fernandez-Granda [20] montrent que des sources séparées d'au moins quelques fois la limite de résolution sont récupérées exactement à partir de mesures de Fourier basse fréquence. Duval et Peyré [21] caractérisent la stabilité du support en présence de bruit. Pour des sources positives proches les unes des autres, la thèse de Denoyelle [22] montre que le support est récupéré exactement dans un régime de bruit faible dont l'étendue est contrôlée par la séparation minimale. Poon, Keriven et Peyré [24] mesurent cette séparation avec la distance géodésique de Fisher, invariante par reparamétrisation, ce qui est adapté à notre cas puisque la résolution se dégrade quand les sources approchent du cercle.

#encadre[
  *Lien avec notre analyse.* Les hypothèses de ces théorèmes (séparation minimale, intensité minimale, bruit faible) sont exactement celles de l'ensemble compact sur lequel notre problème est bien posé au sens de Tikhonov. Le BLASSO en donne une version quantitative et un algorithme de résolution.
]

== Algorithme : Sliding Frank–Wolfe

Denoyelle, Duval, Peyré et Soubies [23] résolvent le BLASSO par une variante de l'algorithme de Frank–Wolfe. Chaque itération alterne une étape convexe qui ajoute une source et une étape non convexe qui déplace continûment positions et intensités. L'algorithme termine en un nombre fini d'étapes sous une hypothèse de non-dégénérescence. Il réalise le schéma « initialiser, puis raffiner » que nous envisageons avec AAA suivi de moindres carrés.

== Densités et problème inverse de sources

Si l'on modélise les dépôts par des densités surfaciques, les mesures sur le bord ne voient que les intégrales de la densité contre des fonctions harmoniques. Toute densité de la forme $Delta phi$, avec $phi$ à support compact, est donc invisible, et un disque uniforme produit le même signal qu'un point de même masse. L'unicité est perdue sans a priori supplémentaire. Novikov [25] l'établit pour des densités uniformes sur des domaines étoilés par rapport à un point commun. La théorie des problèmes inverses de sources [26] et celle des domaines de quadrature [27] décrivent ces ambiguïtés. Golub, Milanfar et Varah [28], puis Elad, Milanfar et Golub [29], reconstruisent des polygones uniformes à partir de leurs moments complexes : après deux dérivations, les sommets deviennent des sources ponctuelles retrouvées par une méthode de type Prony.

= Apprentissage

== Réseaux déroulés

Les réseaux déroulés écrivent un nombre fixé d'itérations d'un algorithme classique et y insèrent des réseaux qui n'apprennent que les parties incertaines, typiquement l'a priori et la force de régularisation. En tomographie d'émission, problème mathématiquement identique au nôtre, Gong et al. [30] alternent reconstruction MLEM et a priori appris par un U-Net dans un schéma ADMM, et Mehranian et Reader [31] intègrent un réseau dans un schéma forward–backward de type EM (FBSEM).

Ce choix est motivé par les travaux d'Antun et al. [32], qui montrent que les réseaux de reconstruction purement appris peuvent être instables face à de petites perturbations. Le déroulé conserve la physique, c'est-à-dire la matrice $A$ et la vraisemblance de Poisson, et donc une part d'interprétabilité.

== Inférence par simulation

Le modèle direct étant connu et peu coûteux, on peut générer autant de couples (configuration, mesures) que nécessaire. L'inférence par simulation [34] apprend directement la loi a posteriori des paramètres, ce qui fournit des cartes de probabilité de présence utiles pour décider des zones à nettoyer. L'entraînement sur des simulations Monte-Carlo de transport permet en outre d'apprendre les corrections que le modèle simplifié ignore.

== Antécédent

Dès 1995, Wacholder, Elias et Merlis [33] utilisent un réseau de Hopfield à poids fixes pour résoudre le problème inverse de transport associé à la localisation de sources. Ils observent que la sensibilité au bruit dépend du nombre de détecteurs et de leur disposition, et proposent une procédure empirique pour choisir cette disposition.

= Synthèse et positionnement

#figure(
  table(
    columns: (auto, 1fr, 1fr, 1fr),
    align: left,
    inset: 6pt,
    stroke: 0.5pt + luma(160),
    table.header([*Famille*], [*Modèle et bruit*], [*Atouts*], [*Limites*]),
    [MLEM, OSEM], [Grille, Poisson exact], [Positivité, géométrie quelconque, simplicité], [Résolution limitée par la grille, semi-convergence],
    [ESPRIT, AAA], [Points, capteurs sur un cercle], [Sans grille, très rapide, donne $N$], [Géométrie rigide, bruit mal modélisé],
    [Bayésien, filtres particulaires], [Paramétrique ou grille], [Incertitudes, mesure active], [Coût de calcul, sources faibles],
    [BLASSO], [Mesures positives], [Garanties théoriques, sans grille], [Hypothèses de séparation, algorithme non trivial],
    [Réseaux déroulés], [Grille, physique imposée], [A priori appris, rapidité à l'usage], [Données d'entraînement, robustesse hors distribution],
  ),
  caption: [Principales familles de méthodes.],
)

#encadre[
  *Ce que nous retenons.*
  + *Le calcul adjoint* est la méthode standard pour construire la matrice $A$ dans une géométrie réaliste.
  + *Le BLASSO* unifie nos résultats : unicité, séparation minimale de Tikhonov, régularisation $ell^1$ et passage aux densités.
  + *Les sources faibles à côté de sources fortes* restent le point faible de toute la littérature. Notre formulation sur le cercle fait disparaître exactement une source centrale de la fonction $C$, et le bruit qu'elle apporte ne dégrade le nombre de coefficients exploitables que de façon logarithmique en $q_0$. C'est une contribution à mettre en avant.
]

= Références

#set text(size: 9.5pt)
#set enum(numbering: "[1]")
#set par(justify: false)

+ L. A. Shepp, Y. Vardi. Maximum likelihood reconstruction for emission tomography. _IEEE Trans. Medical Imaging_, 1(2):113–122, 1982.
+ K. Lange, R. Carson. EM reconstruction algorithms for emission and transmission tomography. _J. Comput. Assist. Tomogr._, 8(2):306–316, 1984.
+ H. M. Hudson, R. S. Larkin. Accelerated image reconstruction using ordered subsets of projection data. _IEEE Trans. Medical Imaging_, 13(4):601–609, 1994.
+ W. H. Richardson. Bayesian-based iterative method of image restoration. _J. Opt. Soc. Am._, 62(1):55–59, 1972.
+ L. B. Lucy. An iterative technique for the rectification of observed distributions. _Astron. J._, 79(6):745–754, 1974.
+ R. O. Schmidt. Multiple emitter location and signal parameter estimation. _IEEE Trans. Antennas Propag._, 34(3):276–280, 1986.
+ R. Roy, T. Kailath. ESPRIT – Estimation of signal parameters via rotational invariance techniques. _IEEE Trans. ASSP_, 37(7):984–995, 1989.
+ Y. Hua, T. K. Sarkar. Matrix pencil method for estimating parameters of exponentially damped/undamped sinusoids in noise. _IEEE Trans. ASSP_, 38(5):814–824, 1990.
+ Y. Nakatsukasa, O. Sète, L. N. Trefethen. The AAA algorithm for rational approximation. _SIAM J. Sci. Comput._, 40(3):A1494–A1522, 2018.
+ G. A. Baker, P. Graves-Morris. _Padé Approximants_, 2#super[e] éd. Cambridge University Press, 1996.
+ S. Sugaya et al. Inverse estimation of unknown radioactive source using detection probability and adjoint calculation. _M&C 2017_, Jeju, 2017.
+ Inverse problem approach for the underwater localization of Fukushima Daiichi fuel debris with fission chambers. #link("https://hal.archives-ouvertes.fr/hal-03489692")[HAL hal-03489692].
+ J. M. Hykes, Y. Y. Azmy. Radiation source mapping with Bayesian inverse methods. _Nucl. Sci. Eng._, 179(4):364–380, 2015.
+ K. A. Miller, W. S. Charlton. An inverse method for locating a radioactive source using a distributed array of detectors. _Trans. ANS_, 2010.
+ Y. Sato. Three-dimensional localization and radioactivity quantification of radiation sources through inverse estimation based on Compton camera measurements. _Radiat. Prot. Dosim._, 201(7), 2025.
+ B. Sarawichitr. _Radioactive source localization using true-range multilateration methods._ M.S. Thesis, Texas A&M University, 2022.
+ T. Lázna, L. Žalud. Localizing multiple radiation sources actively with a particle filter. Vol. 57, n° 2, 2025.
+ Robust localization of an arbitrary distribution of radioactive sources for aerial inspection. #link("https://arxiv.org/abs/1710.01701")[arXiv:1710.01701].
+ Y. De Castro, F. Gamboa. Exact reconstruction using Beurling minimal extrapolation. _J. Math. Anal. Appl._, 395(1):336–354, 2012.
+ E. J. Candès, C. Fernandez-Granda. Towards a mathematical theory of super-resolution. _Comm. Pure Appl. Math._, 67(6):906–956, 2014.
+ V. Duval, G. Peyré. Exact support recovery for sparse spikes deconvolution. _Found. Comput. Math._, 15(5):1315–1355, 2015.
+ Q. Denoyelle. _Analyse théorique et numérique de la super-résolution sans grille._ Thèse de doctorat, Université Paris Sciences et Lettres, 2018.
+ Q. Denoyelle, V. Duval, G. Peyré, E. Soubies. The sliding Frank–Wolfe algorithm and its application to super-resolution microscopy. _Inverse Problems_, 36(1):014001, 2020.
+ C. Poon, N. Keriven, G. Peyré. The geometry of off-the-grid compressed sensing. #link("https://arxiv.org/abs/1802.08464")[arXiv:1802.08464].
+ P. S. Novikov. Sur le problème inverse du potentiel. _Dokl. Akad. Nauk SSSR_, 18:165–168, 1938.
+ V. Isakov. _Inverse Source Problems._ American Mathematical Society, 1990.
+ B. Gustafsson, H. S. Shapiro. What is a quadrature domain? In _Quadrature Domains and Their Applications_, Birkhäuser, 2005.
+ G. H. Golub, P. Milanfar, J. Varah. A stable numerical method for inverting shape from moments. _SIAM J. Sci. Comput._, 21(4):1222–1243, 1999.
+ M. Elad, P. Milanfar, G. H. Golub. Shape from moments – an estimation theory perspective. _IEEE Trans. Signal Process._, 52(7):1814–1829, 2004.
+ K. Gong et al. Iterative PET image reconstruction using convolutional neural network representation. _IEEE Trans. Medical Imaging_, 38(3):675–685, 2019.
+ A. Mehranian, A. J. Reader. Model-based deep learning PET image reconstruction using forward–backward splitting expectation–maximization. _IEEE Trans. Radiat. Plasma Med. Sci._, 5(1):54–64, 2021.
+ V. Antun et al. On instabilities of deep learning in image reconstruction and the potential costs of AI. _PNAS_, 117(48):30088–30095, 2020.
+ E. Wacholder, E. Elias, Y. Merlis. Artificial neural networks optimization method for radioactive source localization. _Nucl. Technol._, 110(2):228–237, 1995.
+ K. Cranmer, J. Brehmer, G. Louppe. The frontier of simulation-based inference. _PNAS_, 117(48):30055–30062, 2020.
