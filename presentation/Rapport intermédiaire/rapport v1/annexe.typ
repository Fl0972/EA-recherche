// Annexe retirée du rapport intermédiaire (main.typ) le 11/12/2026 pour le raccourcir.
// Texte récupéré du commit b1cb439. Ce fichier n'est inclus nulle part ; il compile seul.
#import "template.typ": *

// ======================================================================
// ANNEXES
// ======================================================================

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

= Sources surfaciques : énoncés et preuves <annexe-surfacique>

On reprend le cadre de l'annexe A. Une _tache_ est une densité d'intensité $f >= 0$, intégrable et à support compact dans $D_R$, de masse $M = integral f dif A$, et de signal $Phi(t) = integral f(z) \/ abs(R e^(i t) - z)^2 dif A(z)$. Le lemme A.1 et le théorème de Fubini donnent, pour $n >= 0$,
$ c_n = integral f(z) / (R^2 - abs(z)^2) (overline(z) / R)^n dif A(z) . $
Une tache est _radiale_ de centre $a$ si $f(z) = h(abs(z - a))$, nulle hors du disque $B(a, rho)$, avec $abs(a) + rho < R$. On note $nu$ la loi (non normalisée, de masse $M$) de $q = abs(z - a)^2$ sous $f dif A$, $⟨q^k⟩ = M^(-1) integral q^k nu(dif q)$ ses moments, et $d_a (t)^2 = abs(R e^(i t) - a)^2$.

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

La quantité $E_R$ du score de transport (section 3.6 du rapport) admet la forme duale
$ E_R (mu, hat(mu)) = sup { integral f upright(d) (mu - hat(mu)) : abs(f) <= R, op("Lip")(f) <= 1 } , $
qui en fait la norme de Kantorovich–Rubinstein de $mu - hat(mu)$ @lellmann2014, un cas particulier du transport optimal non équilibré.

#bibliography("biblio.bib", title: "Références", style: "ieee")
