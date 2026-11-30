#!/usr/bin/env bash
# Verify that the checkout, the environment and the remote all agree.
#
# This exists because three separate problems kept surfacing and each one was
# diagnosed from scratch every time:
#
#   1. the environment's editable install pointed at a different directory than
#      the one being tested, so `import easyepi` and the test run could load
#      different trees;
#   2. the installed dist-info version was stale, so `easyepi --version` and the
#      version recorded in provenance disagreed with pyproject.toml;
#   3. the branch history diverged from the remote, so `git push` failed with a
#      non-fast-forward and the cause was not obvious.
#
# Run it before starting work and before pushing. Exit status is non-zero when
# anything disagrees, and every failing line says what to do about it.
#
#   ./scripts/verify_unified.sh
set -uo pipefail

fail=0
note() { printf '  %-22s %s\n' "$1" "$2"; }
bad() { printf '  %-22s %s\n' "$1" "$2"; fail=$((fail + 1)); }

repo=$(git rev-parse --show-toplevel 2>/dev/null)
[ -n "$repo" ] || { echo "not inside a git repository"; exit 2; }
cd "$repo"

# The interpreter is taken from the execution context, not guessed here.
# Pick an interpreter that can actually import the package. `python3` on PATH is
# often the system 3.6, which cannot; the package lives in a conda env whose
# interpreter the caller knows about.
if [ -n "${EASYEPI_PYTHON:-}" ]; then
  PY=$EASYEPI_PYTHON
else
  PY=
  # Candidates in order: whatever imports this checkout, then any env python.
  for pth in $(command -v python3 2>/dev/null) \
             $(command -v python 2>/dev/null) \
             /data1/GaoLab/houoweibo/soft/micromamba/root/envs/*/bin/python; do
    [ -x "$pth" ] || continue
    if "$pth" -c "import easyepi" >/dev/null 2>&1; then PY=$pth; break; fi
  done
fi
[ -n "$PY" ] || { echo "no interpreter can import easyepi; set EASYEPI_PYTHON"; exit 2; }

echo "repository: $repo"
echo "interpreter: $PY"
echo

echo "== git state =="
branch=$(git rev-parse --abbrev-ref HEAD)
head=$(git rev-parse HEAD)
note "branch" "$branch"
note "HEAD" "$(git rev-parse --short HEAD)"

git rev-parse --verify -q origin/main >/dev/null || {
  bad "origin/main" "missing; run: git fetch origin"
  git rev-parse --verify -q origin/main >/dev/null || { echo; echo "$fail problem(s)"; exit 1; }
}
remote=$(git rev-parse origin/main)
note "origin/main" "$(git rev-parse --short origin/main)"

[ "$head" = "$remote" ] && note "in sync" "yes" \
  || bad "in sync" "no; run: git fetch origin && git status"

dirty=$(git status --porcelain --untracked-files=no | wc -l)
[ "$dirty" -eq 0 ] && note "tracked clean" "yes" \
  || bad "tracked clean" "no; $dirty file(s) modified"

upstream=$(git rev-parse --abbrev-ref --symbolic-full-name '@{u}' 2>/dev/null || echo none)
[ "$upstream" = "origin/main" ] && note "upstream" "origin/main" \
  || bad "upstream" "$upstream (expected origin/main)"

if git merge-base --is-ancestor origin/main HEAD 2>/dev/null ||
   git merge-base --is-ancestor HEAD origin/main 2>/dev/null; then
  note "history" "shares the remote line"
else
  bad "history" "diverged from origin/main (unrelated or rebased)"
fi
echo

echo "== installed package =="
# The editable install registers a meta path finder, so `import easyepi` can
# resolve to a different checkout than the one we are standing in. Compare the
# resolved file against this repository.
resolved=$("$PY" -c 'import easyepi,os;print(os.path.realpath(easyepi.__file__))' 2>/dev/null || true)
if [ -z "$resolved" ]; then
  bad "import easyepi" "failed; run: $PY -m pip install --no-deps --no-build-isolation -e ."
else
  case "$resolved" in
    "$repo"/*) note "imports from" "this checkout" ;;
    *) bad "imports from" "$resolved (not this checkout)" ;;
  esac
fi

installed=$("$PY" -c 'import importlib.metadata as m;print(m.version("easyepi"))' 2>/dev/null || echo "?")
declared=$(sed -n 's/^version *= *"\(.*\)"/\1/p' pyproject.toml | head -1)
note "pyproject" "$declared"
note "dist-info" "$installed"
[ "$installed" = "$declared" ] && note "version" "agrees" \
  || bad "version" "dist-info $installed != pyproject $declared; run: $PY -m pip install --no-deps --no-build-isolation -e ."

cli=$("$PY" -m easyepi.cli --version 2>/dev/null | head -1 || true)
case "$cli" in
  *"$declared"*) note "--version" "$cli" ;;
  *) bad "--version" "${cli:-no output} (expected $declared)" ;;
esac
echo

echo "== local trees that must stay out of git =="
for path in data _envs; do
  if [ -e "$path" ]; then
    if git check-ignore -q "$path"; then note "$path/" "present, ignored"
    else bad "$path/" "present but NOT ignored; add it to .gitignore"; fi
  else
    note "$path/" "absent"
  fi
done
# benchmark data directories are named one by one in .gitignore on purpose, so
# check the ones that exist rather than assuming a wildcard covers them.
if [ -d benchmark ]; then
  stray=$(git status --porcelain --untracked-files=all benchmark 2>/dev/null | wc -l)
  [ "$stray" -eq 0 ] && note "benchmark/" "no untracked files" \
    || bad "benchmark/" "$stray untracked file(s); add the directory to .gitignore"
fi
echo

if [ "$fail" -eq 0 ]; then
  echo "all checks passed"
  exit 0
fi
echo "$fail problem(s)"
exit 1
