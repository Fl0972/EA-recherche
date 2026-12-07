#!/usr/bin/env bash
# Calculs de la partie Résultats, cas « 5 sources » : la source centrale connue + 4 sources cherchées
# (intensités tirées sur le simplexe, somme S = 100), bruit de comptage (localisation/probleme.py).
# Le cas « 2 sources » (source centrale + 1 source, rapport 100) est déjà dans
# resultats/sources/une_source_comptage.jsonl (resultats/calculs_poisson.sh, I_c = 100 S).
#
# Ici, I_c = 25 S : la source centrale est 100 fois plus forte qu'une source cherchée moyenne (S / 4).
#   - comparaison principale, 5 méthodes : sans bruit, cadre du projet (σ = 1,6·10⁻³), mesure cent
#     fois plus courte (σ = 1,6·10⁻²), comme pour le cas à 2 sources ;
#   - robustesse, 3 méthodes qui estiment N : σ de 1,6·10⁻⁴ à 1,6·10⁻², puis I_c / S de 0 à 1000.
# Lancer depuis la racine du dépôt :  bash resultats/calculs_resultats_comptage.sh
# Résultats : resultats/tests/quatre_sources_comptage/, puis sources.jsonl copié dans
# resultats/sources/quatre_sources_comptage.jsonl.
set -e
export PYTHONIOENCODING=utf-8
P=${PROCESSUS:-3}
nom=quatre_sources_comptage

lancer() {
    python main_test.py --nom $nom --processus $P --bruit comptage --capteurs cercle grille \
        --tirages 100 --N 4 "$@" >> resultats/$nom.log 2>&1
}

lancer --methodes descente gauss_newton ml_bic blasso prony --sigma 0 0.0016 0.016 --ic 25
lancer --methodes ml_bic blasso prony --sigma 0.00016 0.0005 0.005 --ic 25
lancer --methodes ml_bic blasso prony --sigma 0.0016 --ic 0 1 10 50 100 300 1000
cp resultats/tests/$nom/sources.jsonl resultats/sources/$nom.jsonl
echo "fini -> resultats/sources/$nom.jsonl"

# Cas « 2 sources » : niveaux de bruit intermédiaires (complète une_source_comptage, I_c = 100 S).
nom=deux_sources_bruit
python main_test.py --nom $nom --processus $P --bruit comptage --capteurs cercle grille --tirages 100 --N 1 \
    --methodes ml_bic blasso prony --sigma 0.00016 0.0005 0.005 --ic 100 >> resultats/$nom.log 2>&1
cp resultats/tests/$nom/sources.jsonl resultats/sources/$nom.jsonl
