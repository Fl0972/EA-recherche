---
name: sync-presentation
description: Synchronise le dossier presentation/ (rapport Typst, figures, PDF) avec GitHub pour travailler à plusieurs en parallèle — pull, add, commit, push de presentation/ uniquement. À utiliser après chaque modification du rapport ou de la présentation, quand l'utilisateur demande de synchroniser / récupérer le travail des collaborateurs, et à chaque tour de `/loop 5m /sync-presentation`.
---

# Synchronisation du dossier presentation/

Lance le script, depuis la racine du dépôt :

```bash
bash .claude/skills/sync-presentation/sync.sh
```

Ce qu'il fait, dans l'ordre :
1. `git add -A presentation/` puis commit « presentation : synchronisation automatique (N fichier(s)) ». Rien d'autre que `presentation/` n'est commité.
2. `git pull --rebase --autostash origin main` pour récupérer le travail des collaborateurs.
3. `git push origin main` s'il y a des commits locaux.

Conflits :
- Conflit uniquement sur des `.pdf` (fichiers générés) : la version distante est gardée, la synchro continue. Recompiler le `.typ` concerné ensuite si besoin.
- Conflit sur un autre fichier (`.typ`, image...) : le rebase est annulé, rien n'est poussé, le commit local est conservé. **Prévenir l'utilisateur** avec la liste des fichiers en conflit et proposer de résoudre (`git pull --rebase origin main`, puis fusionner les deux versions à la main). Ne jamais forcer un push.

Le script refuse de tourner hors de la branche `main` ou pendant un rebase/merge en cours.

## Rapport à l'utilisateur

- Si le script dit « à jour » sans commit ni pull de nouveauté : ne rien dire de plus qu'une ligne (ou rien pendant une boucle `/loop`).
- S'il a récupéré des commits de collaborateurs : dire brièvement quels fichiers ont changé (`git log --stat -1` ou `git diff --stat ORIG_HEAD HEAD -- presentation`).
- En cas d'erreur (code de sortie 1) : relayer le message tel quel.

## Automatisation

- **Après chaque modification** : un hook `Stop` dans `.claude/settings.json` lance `sync.sh --if-changed` à la fin de chaque réponse de Claude ; il ne fait rien si `presentation/` n'a pas bougé.
- **Toutes les 5 minutes** : taper `/loop 5m /sync-presentation` dans la session. La boucle ne vit que tant que la session Claude Code est ouverte.
