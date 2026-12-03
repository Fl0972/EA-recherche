#!/usr/bin/env bash
# Synchronise le dossier presentation/ avec GitHub : add + commit, pull --rebase, push.
# Ne touche à aucun fichier hors de presentation/.
#
# Usage : sync.sh [--if-changed]
#   --if-changed : ne fait rien (pas même de pull) si presentation/ n'a aucune modification locale.
#                  Utilisé par le hook Stop pour rester silencieux et rapide.
#
# Codes de sortie : 0 = OK ou rien à faire, 1 = problème (conflit, push refusé, réseau...).

set -u
DIR="presentation"
REMOTE="origin"
BRANCH="main"

ROOT="$(git -C "${CLAUDE_PROJECT_DIR:-$(dirname "$0")/../../..}" rev-parse --show-toplevel 2>/dev/null)" || {
  echo "sync-presentation : dépôt git introuvable" >&2; exit 1; }
cd "$ROOT" || exit 1
# Chemins avec accents (« intermédiaire ») écrits tels quels, sans guillemets ni \303\251
export GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=core.quotePath GIT_CONFIG_VALUE_0=false

err() { echo "sync-presentation : $*" >&2; }

# Verrou : le hook Stop et la boucle /loop peuvent se déclencher en même temps.
LOCK=".git/sync-presentation.lock"
if ! mkdir "$LOCK" 2>/dev/null; then
  # verrou orphelin (> 10 min) : on le reprend
  if [ -n "$(find "$LOCK" -maxdepth 0 -mmin +10 2>/dev/null)" ]; then
    rmdir "$LOCK" 2>/dev/null; mkdir "$LOCK" 2>/dev/null || exit 0
  else
    echo "sync-presentation : une autre synchro est en cours, ignorée"; exit 0
  fi
fi
trap 'rmdir "$LOCK" 2>/dev/null' EXIT

current="$(git rev-parse --abbrev-ref HEAD)"
if [ "$current" != "$BRANCH" ]; then
  err "branche courante '$current' ≠ '$BRANCH', synchronisation ignorée"; exit 1
fi
if [ -d .git/rebase-merge ] || [ -d .git/rebase-apply ] || [ -f .git/MERGE_HEAD ]; then
  err "un rebase ou une fusion est déjà en cours, à terminer à la main"; exit 1
fi

changes="$(git status --porcelain -- "$DIR")"
if [ "${1:-}" = "--if-changed" ] && [ -z "$changes" ]; then
  exit 0
fi

# 0. Compilation des PDF, seulement lors d'une synchro lancée à la main (pas avec --if-changed,
#    utilisé par le hook Stop) : chaque main.typ dont le main.pdf existe et est plus ancien qu'un
#    .typ, .bib ou une image de son dossier (même si ces sources ont déjà été commitées par le hook).
#    Un dossier sans main.pdf n'est pas compilé (on ne crée pas de PDF qui n'existait pas).
if [ "${1:-}" != "--if-changed" ] && command -v typst >/dev/null 2>&1; then
  find "$DIR" -name main.typ -not -path '*/fonts/*' | while IFS= read -r f; do
      d="$(dirname "$f")"
      if [ -f "$d/main.pdf" ] && [ -n "$(find "$d" \( -name '*.typ' -o -name '*.bib' -o -name '*.png' \
           -o -name '*.svg' -o -name '*.jpg' \) -newer "$d/main.pdf" -print -quit)" ]; then echo "$d"; fi
    done | while IFS= read -r d; do
      fp=(); [ -d "$d/fonts" ] && fp=(--font-path "$d/fonts")
      if typst compile "${fp[@]}" "$d/main.typ" "$d/main.pdf" 2>/tmp/sync-presentation.typst; then
        echo "sync-presentation : PDF recompilé ($d)"
      else
        err "échec de compilation de $d/main.typ :"; grep -A6 '^error' /tmp/sync-presentation.typst >&2
      fi
    done
  changes="$(git status --porcelain -- "$DIR")"
fi

# 1. Commit des modifications locales de presentation/ uniquement
if [ -n "$changes" ]; then
  git add -A -- "$DIR"
  n="$(git diff --cached --name-only -- "$DIR" | wc -l | tr -d ' ')"
  if [ "$n" -gt 0 ]; then
    git commit -q -m "presentation : synchronisation automatique ($n fichier(s))" \
      -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>" -- "$DIR" || {
      err "échec du commit"; exit 1; }
    echo "sync-presentation : commit de $n fichier(s)"
  fi
fi

# 2. Récupération du travail des collaborateurs
if ! git pull -q --rebase --autostash "$REMOTE" "$BRANCH" 2>/tmp/sync-presentation.err; then
  if [ -d .git/rebase-merge ] || [ -d .git/rebase-apply ]; then
    conflits="$(git diff --name-only --diff-filter=U)"
    # Les PDF sont générés : en cas de conflit, on garde la version distante
    # (elle sera régénérée à la prochaine compilation). Tout autre conflit → abandon.
    autres="$(printf '%s\n' "$conflits" | grep -v -i '\.pdf$' | grep -v '^$')"
    if [ -z "$autres" ]; then
      while IFS= read -r f; do
        [ -n "$f" ] && git checkout --ours -- "$f" && git add -- "$f"
      done <<< "$conflits"
      if ! GIT_EDITOR=true git rebase --continue >/dev/null 2>&1; then
        git rebase --abort; err "conflit non résolu automatiquement, rebase annulé"; exit 1
      fi
      echo "sync-presentation : conflit sur PDF résolu (version distante gardée) : $conflits"
    else
      git rebase --abort
      err "CONFLIT avec le travail d'un collaborateur, rien n'a été poussé. Fichiers :"
      printf '%s\n' "$autres" >&2
      err "ton commit local est conservé ; résoudre avec : git pull --rebase origin main"
      exit 1
    fi
  else
    err "échec du pull :"; cat /tmp/sync-presentation.err >&2; exit 1
  fi
fi

# 3. Envoi
if [ -n "$(git log --oneline "$REMOTE/$BRANCH..HEAD")" ]; then
  if git push -q "$REMOTE" "$BRANCH" 2>/tmp/sync-presentation.err; then
    echo "sync-presentation : poussé sur $REMOTE/$BRANCH"
  else
    err "échec du push :"; cat /tmp/sync-presentation.err >&2; exit 1
  fi
else
  echo "sync-presentation : à jour"
fi
exit 0
