#set page(paper: "a4", margin: 2cm)
#set text(lang: "fr", size: 11pt)
#set par(justify: true)

#let lemme(nom, corps) = block(above: 1.2em)[*Lemme #nom.* #emph(corps)]
#let theoreme(corps) = block(above: 1.2em)[*Théorème.* #emph(corps)]
#let preuve(corps) = block[_Preuve._ #corps #h(1fr) $square$]
#let enonce(nom, corps) = block(above: 1.2em)[*#nom.* #emph(corps)]
#let preuve(corps) = block[_Preuve._ #corps #h(1fr) $square$]


= Problème bien posé (au sens d'Hadamard)

== Unicité de la solution du problème inverse (ok)

*Cadre.* On place le centre du cercle en $0$, on fixe $R > 0$ et on note $D = \{z in CC : abs(z) < R\}$. Une _configuration_ est la donnée de $N >= 1$, de points $z_1, dots, z_N in D$ deux à deux distincts et de réels $I_1, dots, I_N$ non nuls. Elle produit le signal
$ Phi(t) = sum_(i=1)^N I_i / abs(R e^(i t) - z_i)^2, quad t in [0, 2 pi]. $
On pose $rho_i = abs(z_i)$, $u_i = overline(z_i) \/ R$ et $w_i = I_i \/ (R^2 - rho_i^2)$. Ainsi $abs(u_i) < 1$ et $w_i != 0$.

#lemme("1")[Pour $z = rho e^(i theta) in D$ et $n >= 0$,
$ 1/(2 pi) integral_0^(2 pi) e^(-i n t) / abs(R e^(i t) - z)^2 dif t = 1/(R^2 - rho^2) (overline(z)/R)^n. $]

#preuve[Posons $q = rho/R e^(i(t - theta))$, de sorte que $abs(q) < 1$ et $abs(R e^(i t) - z) = abs(R - rho e^(i(t - theta))) = R abs(1 - q)$. Par les séries géométriques,
$ (R^2 - rho^2)/abs(R e^(i t) - z)^2 = (1 - abs(q)^2)/abs(1 - q)^2 = 1/(1 - q) + overline(q)/(1 - overline(q)) = sum_(n in ZZ) (rho/R)^(abs(n)) e^(i n (t - theta)). $
La convergence est normale, on intègre terme à terme, et l'orthogonalité des $e^(i n t)$ donne le coefficient $(rho/R)^n e^(-i n theta) \/ (R^2 - rho^2) = (overline(z)\/R)^n \/ (R^2 - rho^2)$.]

Par linéarité, les coefficients de Fourier du signal vérifient
$ c_n := hat(Phi)(n) = sum_(i=1)^N w_i u_i^n, quad n >= 0. $

#lemme("2 (Vandermonde)")[Si $v_1, dots, v_M in CC$ sont deux à deux distincts et $sum_(k=1)^M a_k v_k^n = 0$ pour $n = 0, dots, M - 1$, alors $a_1 = dots = a_M = 0$.]

#preuve[Par combinaison linéaire des $M$ égalités, $sum_k a_k P(v_k) = 0$ pour tout polynôme $P$ de degré $<= M - 1$. On l'applique à $P_(k_0) = product_(l != k_0) (X - v_l)/(v_(k_0) - v_l)$, qui vérifie $P_(k_0)(v_k) = delta_(k k_0)$ : on obtient $a_(k_0) = 0$.]

#theoreme[Si deux configurations $(z_i, I_i)_(i <= N)$ et $(z'_j, I'_j)_(j <= N')$ produisent le même signal sur $[0, 2 pi]$, alors $N = N'$ et, quitte à renuméroter, $z_i = z'_i$ et $I_i = I'_i$.]

#preuve[Les deux signaux ont les mêmes coefficients de Fourier, donc d'après le lemme 1
$ sum_(i=1)^N w_i u_i^n = sum_(j=1)^(N') w'_j u'_j^n quad "pour tout" n >= 0. $
L'application $z |-> overline(z)\/R$ est injective, donc les $u_i$ sont distincts, et de même les $u'_j$. Soient $v_1, dots, v_M$ ($M <= N + N'$) les valeurs distinctes de $\{u_i\} union \{u'_j\}$. On pose $a_k = alpha_k - beta_k$, où $alpha_k = w_i$ si $v_k = u_i$ et $0$ sinon, et $beta_k = w'_j$ si $v_k = u'_j$ et $0$ sinon. En regroupant les termes, $sum_k a_k v_k^n = 0$ pour tout $n >= 0$, donc $a = 0$ par le lemme 2.

Si $u_i = v_k$, alors $beta_k = alpha_k = w_i != 0$, donc $v_k = u'_j$ pour un $j$, avec $w'_j = w_i$. Ainsi $\{u_i\} subset \{u'_j\}$, et l'inclusion inverse s'obtient par symétrie. Les deux ensembles ont des éléments distincts, donc $N = N'$, $u_i = u'_i$ et $w_i = w'_i$ après renumérotation. On conclut avec $z_i = R overline(u_i)$ et $I_i = w_i (R^2 - abs(z_i)^2)$.]

*Remarques.*
- Seuls les indices $n <= M - 1 <= 2 N_max - 1$ ont servi : les coefficients $c_0, dots, c_(2 N_max - 1)$ suffisent si $N <= N_max$.
- L'hypothèse $z_i in D$ est nécessaire : pour $abs(zeta) = R$, on a $abs(zeta - R^2 \/ overline(z)) = R/abs(z) abs(zeta - z)$. Une source extérieure en $z$ d'intensité $I$ donne donc le même sign-al qu'une source en $R^2 \/ overline(z)$ d'intensité $I R^2 \/ abs(z)^2$.




\

== Existence et stabilité du problème inverse (non)

*Cadre.* On reprend les notations du document sur l'unicité : $D = \{z in CC : abs(z) < R\}$, une configuration $S = (z_i, I_i)_(i <= N)$ a des points $z_i in D$ distincts et des intensités $I_i != 0$, et l'on pose $u_i = overline(z_i) \/ R$, $w_i = I_i \/ (R^2 - abs(z_i)^2)$. On note $cal(A)$ l'ensemble des configurations, $cal(A)_N$ celles à $N$ sources, et
$ F : cal(A) -> C([0, 2 pi]), quad F(S) = Phi = sum_(i=1)^N I_i / abs(R e^(i t) - z_i)^2 $
l'application directe. L'espace des données est muni de la norme $norm(dot)_infinity$, et $cal(A)_N$ de la distance
$ d(S, S') = min_(sigma in frak(S)_N) max_(i <= N) (abs(z_i - z'_(sigma(i))) + abs(I_i - I'_(sigma(i)))). $

Le problème est _bien posé au sens de Hadamard_ s'il y a existence pour toute donnée, unicité, et dépendance continue de la solution par rapport aux données. L'unicité a été démontrée ; on montre que les deux autres conditions échouent.

== Existence

#enonce("Lemme 3 (décroissance géométrique)")[Pour toute configuration, avec $r = max_i abs(u_i) < 1$ et $C = sum_i abs(w_i)$, on a $abs(hat(Phi)(n)) <= C r^n$ pour tout $n >= 0$.]

#preuve[D'après le lemme 1, $hat(Phi)(n) = sum_i w_i u_i^n$, et l'inégalité triangulaire donne $abs(hat(Phi)(n)) <= sum_i abs(w_i) abs(u_i)^n <= C r^n$.]

#enonce("Proposition 1 (non-existence)")[Pour tout $Phi in F(cal(A))$ et tout $epsilon > 0$, il existe $Phi_epsilon in C([0, 2 pi])$ tel que $norm(Phi_epsilon - Phi)_infinity <= epsilon$ et $Phi_epsilon in.not F(cal(A))$. En particulier, le complémentaire de l'image de $F$ est dense : pour une donnée quelconque, il n'existe en général aucune solution.]

#preuve[Soit $g(t) = sum_(m >= 1) cos(m t) \/ m^2$. La série converge normalement, donc $g$ est continue, $norm(g)_infinity <= pi^2 \/ 6$ et $hat(g)(n) = 1 \/ (2 n^2)$ pour $n >= 1$. On pose $eta = 6 epsilon \/ pi^2$ et $Phi_epsilon = Phi + eta g$, de sorte que $norm(Phi_epsilon - Phi)_infinity <= epsilon$.

Supposons $Phi_epsilon = F(S')$. Le lemme 3 appliqué à $Phi$ et à $Phi_epsilon$ fournit des constantes $C, C'$ et des rayons $r, r' < 1$. Avec $s = max(r, r') < 1$, on obtient pour tout $n >= 1$
$ eta / (2 n^2) = abs(hat(Phi)_epsilon (n) - hat(Phi)(n)) <= C r^n + C' r'^n <= (C + C') s^n, $
donc $eta \/ 2 <= (C + C') n^2 s^n$, qui tend vers $0$ : contradiction.]

_Remarque._ La conclusion vaut aussi pour un nombre fini de données. Pour $N = 1$, la donnée $(c_0, c_1)$ admet une solution si et seulement si $c_0 in RR without \{0\}$ et $abs(c_1) < abs(c_0)$ ; par exemple $(c_0, c_1) = (1, 2)$ donnerait $u = 2$, hors du disque.

== Dépendance continue

#enonce("Proposition 2 (instabilité)")[Soit $z_0 in D without \{0\}$, et pour $epsilon in (0, 1\/2]$ soient $S_epsilon = \{(0, 1), (z_0, epsilon)\}$ et $S_0 = \{(0, 1)\}$.
+ $norm(F(S_epsilon) - F(S_0))_infinity -> 0$, alors que $S_epsilon$ a deux sources et $S_0$ une seule. L'application $F^(-1) : F(cal(A)) -> cal(A)$ n'est donc pas continue en $F(S_0)$.
+ Même à $N$ fixé, soit $z_1 in D without \{0, z_0\}$ et $S'_epsilon = \{(0, 1), (z_1, epsilon)\}$. Alors $norm(F(S_epsilon) - F(S'_epsilon))_infinity -> 0$, mais $d(S_epsilon, S'_epsilon) >= min(abs(z_0 - z_1), 1\/2)$. L'application $F^(-1)$ n'est donc pas uniformément continue sur $F(cal(A)_2)$.]

#preuve[Pour $abs(z) < R$ et tout $t$, on a $abs(R e^(i t) - z) >= R - abs(z)$. D'où
$ norm(F(S_epsilon) - F(S_0))_infinity = epsilon norm(1 / abs(R e^(i t) - z_0)^2)_infinity <= epsilon / (R - abs(z_0))^2 -> 0, $
et de même $norm(F(S_epsilon) - F(S'_epsilon))_infinity <= epsilon ((R - abs(z_0))^(-2) + (R - abs(z_1))^(-2)) -> 0$. Pour la distance, l'appariement identité coûte $abs(z_0 - z_1)$, et l'appariement croisé coûte au moins $abs(1 - epsilon) >= 1\/2$ sur les intensités.]

Le problème est donc *mal posé au sens de Hadamard* : l'existence et la stabilité échouent, seule l'unicité tient.

== Conclusion : le cadre de Tikhonov

#enonce("Définition (Tikhonov)")[Soit $M subset cal(A)$. Le problème $F(S) = Phi$ est bien posé au sens de Tikhonov sur $M$ si (i) la donnée exacte est supposée a priori dans $F(M)$, (ii) $F$ est injective sur $M$, et (iii) $F^(-1) : F(M) -> M$ est continue.]

#enonce("Théorème")[Soient $N >= 1$, $0 < r < R$, $delta > 0$ et $0 < I_min <= I_max$, et soit $M$ l'ensemble des configurations à $N$ sources telles que $abs(z_i) <= r$, $abs(z_i - z_j) >= delta$ pour $i != j$, et $I_min <= abs(I_i) <= I_max$. Le problème est bien posé au sens de Tikhonov sur $M$.]

#preuve[(i) est une hypothèse. (ii) découle du théorème d'unicité. Pour (iii), l'ensemble $K subset (CC times RR)^N$ des $N$-uplets vérifiant ces contraintes est fermé (inégalités larges) et borné, donc compact. $M$ est son image par la projection qui oublie l'ordre, qui est 1-lipschitzienne pour $d$, donc $M$ est compact. Comme $abs(R e^(i t) - z_i) >= R - r > 0$ sur $M$, l'application $F$ est lipschitzienne de $(M, d)$ dans $(C([0, 2 pi]), norm(dot)_infinity)$. Une bijection continue d'un compact sur un espace métrique est un homéomorphisme (l'image d'un fermé est compacte, donc fermée), donc $F^(-1)$ est continue sur $F(M)$.]

Les contre-exemples de la proposition 2 sortent de $M$ : l'intensité $epsilon -> 0$ finit par violer $abs(I_i) >= I_min$, et le nombre de sources change. *On est donc dans le cadre de Tikhonov* : le problème est mal posé au sens de Hadamard, mais bien posé conditionnellement, dès qu'on suppose la donnée exacte et qu'on restreint les solutions à un ensemble compact de configurations admissibles. Le module de continuité de $F^(-1)$ se dégrade quand $delta -> 0$, $I_min -> 0$ ou $r -> R$, ce qui justifie la régularisation en présence de bruit.
