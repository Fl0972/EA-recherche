#!/usr/bin/env bash
# Calculs de la partie 4.2 avec le bruit de comptage (localisation/probleme.py, bruit="comptage") :
# une source cherchée (I = S = 100) à côté de la source centrale connue, x fois plus intense.
# σ = bruit relatif d'un capteur du cercle dans le cadre du projet :
#   0 (sans bruit) ; 1,6·10⁻³ (cadre du projet, ~4·10⁵ coups par capteur du cercle) ;
#   1,6·10⁻² (temps de mesure 100 fois plus court).
# Lancer depuis la racine du dépôt :  bash resultats/calculs_poisson.sh   (~20 min, 3 processus)
# Résultats : resultats/tests/une_source_comptage/ (sources.jsonl, figure, tableaux), puis
# sources.jsonl est copié dans resultats/sources/une_source_comptage.jsonl (lu par figure_une_source.py).
set -e
export PYTHONIOENCODING=utf-8
nom=une_source_comptage
python main_test.py --nom $nom --processus 3 --bruit comptage \
    --methodes descente gauss_newton ml_bic blasso prony --N 1 \
    --ic 0 1 10 30 50 100 300 1000 --sigma 0 0.0016 0.016 \
    --capteurs cercle grille --tirages 100 > resultats/$nom.log 2>&1
cp resultats/tests/$nom/sources.jsonl resultats/sources/$nom.jsonl
echo "fini -> resultats/sources/$nom.jsonl"
