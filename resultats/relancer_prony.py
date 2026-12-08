"""
Relance Prony (version finale : seuil de rang fixé par le bruit simulé des capteurs, colonnes
normalisées) sur des fichiers de sources existants, et remplace les lignes de Prony en place.
Les autres méthodes ne sont pas touchées. Chaque situation est reconstruite à l'identique
(mêmes graines) à partir de (N, tirage, sigma, ic, capteurs, x, bruit).

    python resultats/relancer_prony.py comparaison deux_sources une_source     (depuis la racine)
"""

import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

RACINE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RACINE))


def relancer(r):
    import numpy as np
    from localisation import probleme as P, prony
    sit = P.situation(r["N"], r["tirage"], r["sigma"], r["ic"], r["capteurs"], x=r.get("x"),
                      bruit=r.get("bruit") or "relatif")
    t0 = time.perf_counter()
    o = prony.estimer(sit)
    return {**r, "statut": "ok", "temps": time.perf_counter() - t0,
            "z_est": np.round(o["z"], 10).tolist(), "I_est": np.round(o["I"], 10).tolist()}


if __name__ == "__main__":
    for nom in sys.argv[1:]:
        chemin = RACINE / "resultats" / "sources" / f"{nom}.jsonl"
        lignes = [json.loads(L) for L in open(chemin, encoding="utf-8")]
        idx = [i for i, r in enumerate(lignes) if r["methode"] == "prony"]
        with Pool(3) as p:
            nouv = p.map(relancer, [lignes[i] for i in idx], chunksize=50)
        for i, r in zip(idx, nouv):
            lignes[i] = r
        with open(chemin, "w", encoding="utf-8") as f:
            for r in lignes:
                f.write(json.dumps(r) + "\n")
        print(f"{nom} : {len(idx)} lignes de Prony recalculées")
