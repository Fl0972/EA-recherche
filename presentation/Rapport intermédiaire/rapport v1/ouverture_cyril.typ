// Ancienne section Ouverture du rapport intermédiaire (rédigée par Cyril),
// retirée de main.typ le 2026-12-07 et conservée ici telle quelle.
// Fragment : non compilé seul (il renvoie à des labels de main.typ).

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



