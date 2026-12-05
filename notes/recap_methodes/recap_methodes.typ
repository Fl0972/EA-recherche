#set document(title: "Récapitulatif : ajustements des méthodes")
#set page(paper: "a4", margin: (x: 2cm, y: 1.8cm), numbering: "1")
#set text(lang: "fr", size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")
#show heading.where(level: 1): set block(above: 1.3em, below: 0.7em)
#show table: set text(size: 9pt)
#set table(stroke: (x, y) => if y == 0 { (bottom: 0.6pt) } else { none }, inset: (x: 5pt, y: 3.5pt))
#let gain(x) = text(fill: rgb("#1b64be"), weight: "bold", x)

#align(center)[
  #text(size: 15pt, weight: "bold")[Ajustements des méthodes et gains obtenus]
  #v(0.2em)
  #text(size: 9.5pt, fill: luma(90))[Florian, 6 décembre 2026 · branche `seuil-prony-bruit`]
]

#v(0.6em)

*En bref.*
- *Prony :* le seuil de rang est maintenant fixé par le bruit des capteurs, et le calcul des intensités est stabilisé. Sans bruit, Prony est exact jusqu'à 6 sources. À 2 sources dans le cadre du projet, son score passe de #gain[0,84 à 0,42].
- *Bruit de comptage* (Poisson) ajouté en option. Avec ce bruit, ML + BIC et BLASSO font #gain[2 à 4 fois mieux] sur la grille. Prony n'est pas affecté.
- *Suite :* on se concentre sur 2 et 5 sources ; 10 sources devient une curiosité mathématique.

Partout, le *score* est l'erreur de transport $E_R \/ (R sum I)$ avec $R = 0","5$ : 0 = parfait, 1 = autant que ne rien annoncer. La *détection* est la part des vraies sources retrouvées à moins de 0,1. Chaque case porte sur 100 tirages, source centrale de 50 S. Le *cadre du projet* est $sigma = 10^(-3)$.

= Où trouver les changements

#table(
  columns: (auto, 1fr),
  [*Commit*], [*Contenu*],
  [`2419aaf`], [Seuil de Prony $max(5 sigma, 10^(-8))$ ; Prony relancé dans `comparaison.jsonl` et `deux_sources.jsonl` ; carte du bruit dans le Cadre du rapport.],
  [`0a4f279`], [Seuil fixé par le bruit, plancher $10^(-12)$, option `bruit="comptage"`, garantie de Prony précisée dans le rapport.],
  [`25e5396`], [Colonnes normalisées dans le calcul des intensités de Prony.],
)

*Fichiers de code touchés :* `localisation/prony.py`, `localisation/probleme.py`, `localisation/comparaison.py`. Nouveau fichier de résultats : `resultats/sources/comptage_grille.jsonl` (ML + BIC et BLASSO sur la grille avec le comptage).

*Attention :* les fichiers de résultats et les figures du rapport contiennent encore Prony avec $max(5 sigma, 10^(-8))$, pas la version finale. Tes résultats `une_source.jsonl` et « moyenne », qui ne sont que sur ta machine, utilisent encore l'ancien seuil de 0,5 %.

= Prony

== Ce qui a changé

+ *Seuil de rang fixé par le bruit.* Avant, on comptait les valeurs singulières de la matrice de Hankel au-dessus de 0,5 % de la plus grande. Maintenant :
  - on estime l'écart type de chaque capteur à partir de sa propre mesure ($sigma_k = sigma |y_k|$ en gaussien, $sqrt(y_k \/ a)$ en comptage) ;
  - on simule 200 fois le bruit seul, on forme sa matrice de Hankel et on garde le quantile 99 % de sa plus grande valeur singulière ;
  - une valeur singulière compte comme une source si elle dépasse ce niveau. L'inégalité de Weyl garantit que le bruit seul ne crée une fausse source qu'une fois sur 100.
  Dans le cadre du projet, ce seuil vaut environ *2,9 %* de la plus grande valeur singulière, soit 6 fois l'ancien 0,5 %. L'ancien seuil était trop bas parce que le bruit des capteurs du cercle vient de la source centrale ($sigma_k approx sigma I_c \/ R^2$), pas de $sigma$ seul. Il laissait passer en moyenne 2,6 sources fictives à 2 sources.
+ *Plancher de $10^(-12)$ sans bruit,* au lieu d'un seuil fixe. À 10 sources, la plus faible laisse une valeur singulière de l'ordre de $10^(-8)$ fois la plus grande : un plancher de $10^(-8)$ la coupait.
+ *Intensités : colonnes normalisées.* Avec 64 capteurs, les coefficients de Fourier contiennent un peu de repliement. Prony le représente par des pôles hors du disque ($|u| > 1$), qu'il faut garder pendant le calcul des intensités puis écarter. Leurs colonnes $u^n$ atteignent $10^(15)$ et écrasaient celles des vraies sources, dont les intensités tombaient à 0. On normalise chaque colonne avant les moindres carrés.

== Gains

#figure(image("fig_prony_seuils.png", width: 100%),
  caption: [Score de Prony selon le bruit, pour les trois seuils successifs (bruit gaussien, cercle).])

#table(
  columns: (auto, 1fr, 1fr, 1fr),
  align: (left, center, center, center),
  [*Cas (score / détection)*], [*Seuil fixe 0,5 %*], [*$max(5 sigma, 10^(-8))$*], [*Seuil fixé par le bruit*],
  [N = 2, sans bruit], [0,04 / 93 %], [0,00 / 100 %], [#gain[0,001 / 100 %]],
  [N = 4, sans bruit], [0,66 / 39 %], [0,00 / 100 %], [#gain[0,002 / 100 %]],
  [N = 6, sans bruit], [1,10 / 19 %], [0,00 / 100 %], [#gain[0,002 / 100 %]],
  [N = 2, $sigma = 10^(-4)$], [0,08 / 86 %], [0,22 / 68 %], [#gain[0,07 / 89 %]],
  [N = 2, $sigma = 10^(-3)$ (projet)], [0,84 / 29 %], [0,84 / 29 %], [#gain[0,42 / 44 %]],
  [N = 4, $sigma = 10^(-3)$ (projet)], [1,23 / 16 %], [1,23 / 16 %], [1,13 / 15 %],
  [N = 6, $sigma = 10^(-3)$ (projet)], [1,53 / 5 %], [1,53 / 5 %], [1,43 / 7 %],
)

*Lecture.*
- Sans bruit, Prony est désormais exact jusqu'à 6 sources. À 10 sources, il retrouve 99 % des sources (score 0,009, contre 1,47 avec le seuil fixe).
- À 2 sources, le nouveau seuil divise l'erreur par deux dans le cadre du projet.
- À partir de 4 sources avec bruit, aucun seuil ne sauve Prony : il n'y a plus de sources fictives, mais les sources annoncées sont mal placées. Avec peu de coefficients au-dessus du bruit, Prony fusionne plusieurs sources en une position intermédiaire.

= Bruit de comptage

*Modèle.* Le capteur compte des désintégrations : $n_k tilde "Poisson"(a y_k)$, puis il lit $y_k = n_k \/ a$. Le temps de comptage $a$ est fixé par $sigma$, pour que le bruit relatif vaille $sigma$ sur le cercle dans le cadre du projet. Les deux modèles coïncident donc sur le cercle, et Prony donne les mêmes résultats sous les deux bruits.

*Ce qui change sur la grille.* En gaussien, le bruit relatif vaut $sigma$ partout, donc le bruit absolu est proportionnel au champ. En comptage, il est proportionnel à la racine du champ. Le capteur de grille le plus proche de la source centrale voit 640 fois le champ du cercle : son bruit relatif y est divisé par $sqrt(640) approx 25$. Les capteurs proches du centre, noyés dans le modèle gaussien, redeviennent informatifs.

*Utilisation :* `situation(..., bruit="comptage")`, ou la clé `"bruit": "comptage"` dans une tâche. Le défaut reste `"relatif"`.

#figure(image("fig_comptage.png", width: 100%),
  caption: [ML + BIC et BLASSO sur la grille : bruit gaussien (tirets) et bruit de comptage (traits pleins). Mêmes tirages.])

#table(
  columns: (auto, 1fr, 1fr, 1fr, 1fr),
  align: (left, center, center, center, center),
  [*Score / détection*], [*ML + BIC gaussien*], [*ML + BIC comptage*], [*BLASSO gaussien*], [*BLASSO comptage*],
  [N = 2, $sigma = 10^(-3)$], [0,002 / 100 %], [#gain[0,001 / 100 %]], [0,007 / 98 %], [#gain[0,002 / 100 %]],
  [N = 4, $sigma = 10^(-3)$], [0,004 / 99 %], [#gain[0,001 / 99 %]], [0,019 / 96 %], [#gain[0,006 / 97 %]],
  [N = 6, $sigma = 10^(-3)$], [0,006 / 98 %], [#gain[0,002 / 100 %]], [0,037 / 93 %], [#gain[0,014 / 98 %]],
  [N = 2, $sigma = 10^(-2)$], [0,020 / 97 %], [#gain[0,006 / 99 %]], [0,054 / 92 %], [#gain[0,013 / 98 %]],
  [N = 4, $sigma = 10^(-2)$], [0,040 / 92 %], [#gain[0,011 / 97 %]], [0,129 / 78 %], [#gain[0,035 / 93 %]],
  [N = 6, $sigma = 10^(-2)$], [0,059 / 89 %], [#gain[0,017 / 96 %]], [0,212 / 68 %], [#gain[0,073 / 86 %]],
)

Le nombre de sources est aussi plus souvent juste : à 6 sources et $sigma = 10^(-2)$, ML + BIC le trouve dans 89 % des tirages au lieu de 71 %.

*À 10 sources,* 23 calculs ont dépassé la limite de 5 minutes avec le comptage : 22 pour ML + BIC (tous à $sigma <= 10^(-3)$), 1 pour BLASSO. Aucun n'avait dépassé en gaussien. Sur les autres tirages, ML + BIC fait mieux avec le comptage (0,004 contre 0,015 à $sigma = 10^(-3)$). Nous ne poursuivons pas : 10 sources n'est plus prioritaire.

*Quel modèle croire ?* Le comptage est le plancher physique. Un vrai détecteur ajoute souvent une erreur relative (étalonnage, dérive de gain), qui domine près de la source forte. Le modèle réaliste est $sigma_k^2 = y_k \/ a + (sigma_"rel" y_k)^2$ ; c'est l'industriel qui pourrait nous donner l'ordre de grandeur de $sigma_"rel"$.

= Où en est chaque méthode

Cadre du projet, bruit gaussien. Prony avec le code actuel ; ML + BIC et BLASSO tirés de `comparaison.jsonl`.

#table(
  columns: (auto, 1fr, 1fr, 1fr, 1fr),
  align: (left, center, center, center, center),
  [*Score / détection*], [*Cercle, N = 2*], [*Cercle, N = 6*], [*Grille, N = 2*], [*Grille, N = 6*],
  [Prony], [0,42 / 44 %], [1,43 / 7 %], [—], [—],
  [ML + BIC], [0,29 / 55 %], [1,15 / 14 %], [0,002 / 100 %], [0,006 / 98 %],
  [BLASSO], [0,66 / 33 %], [1,52 / 8 %], [0,007 / 98 %], [0,037 / 93 %],
)

Sur le cercle seul, toutes les méthodes échouent dès quelques sources. C'est une limite des mesures, pas des méthodes : la borne de Cramér–Rao donne une précision médiane de 0,13 sur le cercle (figure du Cadre). Sur la grille, ML + BIC est presque parfait.

= Pistes pour la suite (2 et 5 sources)

Objectif : tirer le meilleur de chaque méthode sans la complexifier.

- *Prony.*
  + Affiner sa sortie par quelques itérations de Gauss–Newton (code existant) : Prony donne le départ, la descente la précision. C'est le meilleur gain attendu.
  + Lancé sur tous les capteurs, ce raffinement donnerait une variante « Prony + grille », à présenter comme hybride.
  + Ne garder que les coefficients de Fourier au-dessus du niveau de bruit.
- *ML + BIC.* Presque rien à gagner sur la grille. Sur le cercle, on peut tester un départ par Prony, mais l'information y manque.
- *BLASSO.* Son défaut, ce sont de petites sources parasites : sur la grille à 6 sources, il n'annonce le bon nombre que dans 39 % des tirages. Remèdes simples : ajouter à la fin l'étape de retrait de ML + BIC, et calibrer $lambda$ (aujourd'hui $1","5 sqrt(M)$) sur du bruit seul. Les deux le rapprochent de ML + BIC ; son intérêt propre reste la formulation convexe et le certificat.
- *Calculs.* Relancer toutes les méthodes à 2 et 5 sources (les résultats actuels sont à 6), avec la version finale de Prony.

= Points d'attention dans le code

- `prony_circle(y, cercle, n_sources=None, rank_tol=1e-12, s_bruit=None)` : `s_bruit` (écarts types des capteurs) active le seuil fixé par le bruit ; `None` = pas de bruit. `seuil_rang` et `RANK_TOL` n'existent plus.
- `Situation` a un champ `bruit` ; `situation(..., bruit="relatif" | "comptage")`.
- `comparaison.cle()` contient maintenant le type de bruit. Les anciennes lignes, sans ce champ, sont lues comme `"relatif"` : les fichiers existants restent compatibles.
- Les 71 tests passent.
