"""
Nouvelle métrique (transport optimal non équilibré, section « Méthodes de mesure ») appliquée à
tous les résultats enregistrés. Aucune méthode n'est relancée : on relit les vraies sources et les
sources estimées de resultats/sources/*.jsonl.

Sortie : resultats/etudes/transport/tirages.csv, une ligne par reconstruction :
    fichier, capteurs, N, sigma, ic, x, tirage, methode, statut, temps,
    puis pour chaque R de R_LISTE : score, deplacement, manque, inutile, distance (suffixe _R).

    python calcul_transport.py          (depuis le dossier rapport v1 ; ~10 min)
"""

import csv
import json
import sys
from multiprocessing import Pool
from pathlib import Path

ICI = Path(__file__).resolve().parent
RACINE = ICI.parents[2]
sys.path.insert(0, str(RACINE))

R_LISTE = [0.05, 0.25, 0.5, 1.0, 5.0]   # tolérances 2R = 0,1 ; 0,5 ; 1 ; 2 ; 10
CHAMPS = ["score", "deplacement", "manque", "inutile", "distance"]


def une_ligne(arg):
    from localisation.metrique import transport
    fichier, r = arg
    out = {"fichier": fichier, "capteurs": r["capteurs"], "N": r["N"], "sigma": r["sigma"], "ic": r["ic"],
           "x": "" if r.get("x") is None else r["x"], "tirage": r["tirage"], "methode": r["methode"],
           "statut": r["statut"], "temps": r.get("temps")}
    for R in R_LISTE:
        t = transport(r["z_vrai"], r["I_vrai"], r["z_est"] or [], r["I_est"] or [], R)
        for c in CHAMPS:
            out[f"{c}_{R:g}"] = t[c]
    return out


if __name__ == "__main__":
    taches = []
    for fichier in ["comparaison", "deux_sources"]:
        derniere = {}
        with open(RACINE / "resultats" / "sources" / f"{fichier}.jsonl", encoding="utf-8") as f:
            for L in f:
                r = json.loads(L)
                cle = (r["capteurs"], r["N"], r["sigma"], r["ic"], r.get("x"), r["tirage"], r["methode"])
                derniere[cle] = r                    # la dernière ligne d'une tâche l'emporte
        taches += [(fichier, r) for r in derniere.values()]
    with Pool(6) as p:
        lignes = p.map(une_ligne, taches, chunksize=200)
    dossier = RACINE / "resultats" / "etudes" / "transport"
    dossier.mkdir(parents=True, exist_ok=True)
    with open(dossier / "tirages.csv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(lignes[0]))
        w.writeheader()
        w.writerows(lignes)
    print(len(lignes), "reconstructions ->", dossier / "tirages.csv")
