#!/usr/bin/env bash
# Installs the three versions of WH compared by dev/bench-versions/banc.py, each in its own private
# library <lib>/WH-<version>, never over the user library. Run from the package root, on the commit
# whose 3.0.0 is to be measured :
#   bash dev/bench-versions/installer.sh "<lib root>" "<R.exe>"
# 1.1.2 (last 1.x) comes from the CRAN archive, 2.0.0 from CRAN (current release on 2026-11-29),
# 3.0.0 is built from this tree. Each R CMD INSTALL is a separate gate-lock-r job of class
# exclusive, detached : this script only queues them ; their logs are <lib>/install-<version>.log.
set -euo pipefail
LIB="$1"; RBIN="$2"
H="$HOME/.claude/skills/gate-lock-r/scripts/heavy.sh"
mkdir -p "$LIB/src" "$LIB/WH-1.1.2" "$LIB/WH-2.0.0" "$LIB/WH-3.0.0"
curl -sfL -o "$LIB/src/WH_1.1.2.tar.gz" https://cran.r-project.org/src/contrib/Archive/WH/WH_1.1.2.tar.gz
curl -sfL -o "$LIB/src/WH_2.0.0.tar.gz" https://cran.r-project.org/src/contrib/WH_2.0.0.tar.gz \
  || curl -sfL -o "$LIB/src/WH_2.0.0.tar.gz" https://cran.r-project.org/src/contrib/Archive/WH/WH_2.0.0.tar.gz
echo "b72d0adf2a11b7b5c16649ecd58d9648  $LIB/src/WH_1.1.2.tar.gz" | md5sum -c -
echo "719ee0d5ec07b4f2b2a9a7e4e7a18872  $LIB/src/WH_2.0.0.tar.gz" | md5sum -c -
WT="$(pwd)"; ( cd "$LIB/src" && "$RBIN" CMD build --no-build-vignettes --no-manual "$WT" > build-3.0.0.log 2>&1 )
grep -q "^Version: 3.0.0" DESCRIPTION || { echo "the tree is not 3.0.0"; exit 1; }
for v in 1.1.2 2.0.0 3.0.0; do
  rm -rf "${LIB:?}/WH-$v/WH"
  bash "$H" --classe exclusive --detache --duree 2m --raison "WH $v en bibliotheque privee (comparatif)" -- \
    "\"$RBIN\" CMD INSTALL --no-test-load --library=\"$LIB/WH-$v\" \"$LIB/src/WH_$v.tar.gz\" > \"$LIB/install-$v.log\" 2>&1"
done
echo "queued ; done when $LIB/WH-<v>/WH/DESCRIPTION exist for the three versions"
