# Compte rendu : résultats évalués par transport optimal

*3 décembre 2026. Travail fait pendant ton absence ; rien de l'ancienne partie Résultats n'a été supprimé.*

## Ce que j'ai fait

1. **Vérifié que les résultats enregistrés sont toujours bons.** J'ai relancé le code actuel (`localisation/`) sur 16 reconstructions tirées au hasard dans `resultats/sources/`. Elles couvrent les 5 méthodes, le cercle et la grille, plusieurs N, σ et I_c, et le cas à deux sources. Les 16 redonnent **exactement** les sources enregistrées (écart 0,0). Les résultats sont donc bien produits par le code actuel, et rien n'a eu besoin d'être recalculé.
2. **Implémenté ta métrique** (section « Méthodes de mesure ») : `transport()` dans `localisation/metrique.py`.
   - Elle calcule E_R = min_γ Σ γ|z − ẑ| + R(ΣI − Σγ) + R(ΣÎ − Σγ), rapporté à R ΣI.
   - Le calcul est un petit programme linéaire résolu exactement (`scipy.optimize.linprog`, HiGHS). La bibliothèque POT n'était pas installée, et ce n'était pas nécessaire.
   - La fonction renvoie aussi la décomposition : plutonium manqué, intensité en trop, déplacement.
   - Un test a été ajouté dans `tests/test_localisation.py`, et les 8 tests passent.
3. **Calculé la métrique sur les 37 800 reconstructions enregistrées**, sans relancer aucune méthode, avec le script `presentation/.../rapport v1/calcul_transport.py`. Le résultat est dans `resultats/etudes/transport/tirages.csv` (une ligne par reconstruction, pour R = 0,05, 0,25 et 1).
4. **Fait deux figures** (`figures_transport.py`) :
   - `images/fig_ot_deux_sources` : le cas à deux sources ;
   - `images/fig_ot_nsources` : le cas N plus grand, avec la décomposition du score, le bruit et la source centrale.
5. **Écrit une nouvelle partie** « Résultats évalués par transport optimal » dans `main.typ`, placée juste avant « Ouverture ». Elle garde la même forme que l'ancienne :
   - un encadré « Protocole commun » ;
   - « Deux sources » puis « Plus de deux sources », chacune avec un encadré « À retenir », une figure, un tableau et des paragraphes d'interprétation (pas de liste de résultats) ;
   - une **« Conclusion des résultats »** : quelle méthode est la meilleure, pourquoi, et des remarques.

   J'ai seulement ajouté le label `<sec:mesure>` au titre « Methodes de mesure », pour pouvoir y renvoyer. L'ancienne partie Résultats est intacte.

## Les résultats

On lit le score ainsi :
- **0** : reconstruction parfaite ;
- **1** : on n'a rien annoncé ;
- **plus de 1** : *pire que de ne rien annoncer*. L'intensité placée trop loin est comptée deux fois, comme plutonium manqué et comme nettoyage inutile.

### Deux sources (score moyen, R = 0,25)

| Méthode | sans bruit, x = 1 / 30 / 300 | avec bruit, cercle | avec bruit, grille |
|---|---|---|---|
| Descente (N connu) | 0,37 / 0,56 / 0,68 | 0,71 / 0,72 / 0,99 | 1,09 / 1,09 / 1,09 |
| Gauss–Newton (N connu) | 0,00 / 0,00 / 0,00 | 0,54 / 0,37 / 0,40 | 1,15 / 1,08 / 1,08 |
| **ML + BIC** | **0,00 / 0,00 / 0,00** | **0,55 / 0,32 / 0,16** | **0,00 / 0,00 / 0,00** |
| Frank–Wolfe | 0,00 / 0,00 / 0,00 | 1,09 / 0,53 / 0,16 | 0,01 / 0,01 / 0,01 |
| Prony | 0,06 / 0,06 / 0,04 | 1,19 / 0,81 / 0,68 | 1,19 / 0,81 / 0,68 |

- **La descente échoue même sans bruit.** À x = 300, c'est la source *forte* elle-même qui reste mal placée (à 0,1 en moyenne) : la descente s'arrête sur son budget d'itérations, à cause du conditionnement.
- **Pondérer par le bruit fait la différence.** Avec bruit et x = 300, Gauss–Newton (même modèle, mais non pondéré) place la source forte 2,5 fois moins précisément que ML + BIC (0,087 contre 0,037).
- **Avec la grille**, la descente et Gauss–Newton manquent 97 % du plutonium, alors que ML + BIC est exact.

### Plus de deux sources (cadre du projet, score moyen)

| Méthode | cercle N = 2 / 4 / 10 | grille N = 2 / 4 / 10 |
|---|---|---|
| **ML + BIC** | 0,47 / 1,04 / 1,60 | **0,00 / 0,01 / 0,02** |
| Frank–Wolfe | 0,97 / 1,42 / 1,83 | 0,01 / 0,03 / 0,13 |
| Prony (cercle) | 1,14 / 1,42 / 1,80 | — |

- **Sur le cercle, dès N = 4, toutes les méthodes font pire que rien.** Le plutonium manqué et l'intensité en trop sont presque égaux : les méthodes trouvent la bonne quantité totale, mais au mauvais endroit.
- **Avec la grille, ML + BIC est quasi parfait jusqu'à 10 sources.** Le Frank–Wolfe se dégrade avec N et avec le bruit (0,51 à σ = 10⁻² pour N = 10, contre 0,14 pour ML + BIC).
- **Sans source centrale**, ML + BIC retrouve 4 sources sur le cercle (score 0,26). Il suffit de I_c = 10 S pour le faire monter à 0,69.

### Conclusion
**ML + BIC est le meilleur partout.** Trois raisons :
- il pondère chaque capteur par son bruit ;
- le BIC choisit le nombre de sources sans réglage ;
- il place chaque source par une recherche avant de l'ajuster, ce qui évite les minima locaux.

**Le facteur limitant est la disposition des capteurs.**

## Ce que j'ai trouvé en plus

- **Ta remarque sur Prony s'explique, et je l'ai vérifiée.** Sans bruit, Prony devrait être exact, mais son **seuil de rang** (0,5 % de la plus grande valeur singulière, réglé pour résister au bruit) élimine la source faible.
  - À x = 300, la deuxième valeur singulière passe sous le seuil dans 75 % des tirages : Prony n'annonce plus qu'une source.
  - Avec un seuil de 10⁻⁸, il retrouve les deux sources à 0,1 près dans **100 %** des tirages testés (20 par valeur de x).
  - Ce test a été fait à part : la méthode du rapport n'est pas modifiée.

  Piste : rendre le seuil proportionnel au niveau de bruit.
- **La nouvelle mesure change le verdict sur Prony à deux sources.** Avec l'ancien critère (« les deux sources à 0,1 »), sa réussite tombait à 22 % à x = 300. Avec le transport, il est presque parfait (0,04), car il ne rate que la source faible, qui ne pèse que 0,3 % de l'intensité. Ce comportement est voulu pour un inventaire de plutonium. Mais une source faible manquée reste manquée : pour les compter, le taux de détection de l'ancienne partie reste utile.
- **Le classement des méthodes ne dépend pas de R.** Je l'ai vérifié pour R = 0,05, 0,25 et 1 : seule l'échelle des scores change.

## Ce que tu dois décider

1. **La valeur de R.** J'ai pris **R = 0,25** (tolérance 2R = 0,5, le rayon de détection utilisé jusqu'ici). Si vous avez un rayon de nettoyage physique, il suffit de changer `R_TRANSPORT` dans `localisation/metrique.py` et `R = "0.25"` dans `figures_transport.py`. Toutes les valeurs (0,05, 0,25 et 1) sont déjà calculées dans le CSV.
2. **Moyenne ou médiane.** J'ai pris la **moyenne** : le score est borné et représente une quantité de plutonium, donc la moyenne a un sens physique. La médiane est facile à ajouter si tu préfères.
3. **Garder ou retirer l'ancienne partie Résultats.** Les deux coexistent pour l'instant. La nouvelle renvoie encore à la figure du conditionnement de l'ancienne partie (`@fig:deux-sources c`) : si tu supprimes l'ancienne, il faudra déplacer cette figure.

## Fichiers

| Fichier | Contenu |
|---|---|
| `presentation/Rapport intermédiaire/rapport v1/main.typ` | nouvelle partie « Résultats évalués par transport optimal » (avant « Ouverture ») |
| `…/rapport v1/calcul_transport.py` | calcule la métrique sur tous les résultats enregistrés (~1 min 30) |
| `…/rapport v1/figures_transport.py` | produit les deux figures |
| `…/rapport v1/images/fig_ot_deux_sources.(png, pdf)`, `fig_ot_nsources.(png, pdf)` | figures |
| `localisation/metrique.py` | fonction `transport()` (hors de `presentation/` : non synchronisée, à commiter à part) |
| `tests/test_localisation.py` | test de la métrique |
| `resultats/etudes/transport/tirages.csv` | score et décomposition de chaque reconstruction (hors de `presentation/`) |
