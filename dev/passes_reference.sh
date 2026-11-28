#!/usr/bin/env bash
# Two passes of dev/test_installed.R on installed copies: R-devel and R 4.6.2, both with the reference LAPACK.
# Copies the tracked tree, installs it in a private library under each R of ~/R-prive (R-<v>-ref, with testthat
# and Rcpp from ~/R-prive/lib-R-<v>), then runs the suite; outputs test_installed-archive-3.0.0-R-<v>-ref.txt in <dir>.
# Usage, under the machine lock (about 6 min for both):
#   bash ~/.claude/skills/gate-lock-r/scripts/heavy.sh --classe legere --duree 8m -- \
#     "bash dev/passes_reference.sh <package root> <scratch dir, forward slashes> > <dir>/passes.log 2>&1"
# VERSIONS="devel" (or "4.6.2") restricts the passes. A failed install is reported, not a test failure.
set -u
WT="$1"; T="$2"
COPY="$T/copie/WH"
rm -rf "$T/copie"; mkdir -p "$COPY"
( cd "$WT" && git ls-files -co --exclude-standard | tar -cf - -T - ) | tar -xf - -C "$COPY" || { echo "COPY FAILED"; exit 1; }
status=0
for v in ${VERSIONS:-devel 4.6.2}; do
  R="$HOME/R-prive/R-$v-ref"
  LIB="$T/lib-WH-$v"
  OUT="$T/test_installed-archive-3.0.0-R-$v-ref.txt"
  rm -rf "$LIB" "$OUT"; mkdir -p "$LIB"
  if ! R_LIBS="$LIB;$(cygpath -m "$HOME")/R-prive/lib-R-$v" "$R/bin/R.exe" CMD INSTALL --no-multiarch --library="$LIB" "$COPY" > "$T/install-$v.log" 2>&1; then
    echo "INSTALL FAILED R-$v-ref"; tail -20 "$T/install-$v.log"; status=1; continue
  fi
  ( cd "$COPY" && R_LIBS="$LIB;$(cygpath -m "$HOME")/R-prive/lib-R-$v" "$R/bin/Rscript.exe" dev/test_installed.R > "$OUT" 2>&1 )
  rc=$?
  echo "R-$v-ref rc=$rc: $(grep '^TOTAL' "$OUT")"
  [ $rc -ne 0 ] && status=1
done
echo "PASSES DONE status=$status"
exit $status
