#!/usr/bin/env bash
# Precise timing campaign of 2026-12-06 under the reference BLAS R, on a reserved machine, from the package root :
#   bash ~/.claude/skills/gate-lock-r/scripts/heavy.sh --reserver --accord --classe lourde --duree 45m \
#     --raison "..." -- 'bash dev/bench-versions/campagne_precise.sh <label> <Rscript> <lib> <hmd> <travail>'
# 1. calibration of the instrument (calibrer_chrono.R) ;
# 2. every trial of <reference> under one second, timed by bench::mark, 3 rounds (banc_precis.py) ;
# 3. decomposition of the 2.0.0 / 3.0.0 gaps (decomposer.R), one process per version ;
# 4. WH 1.1.2 at fixed lambda on the HMD table, likelihood and regression, never timed under the reference
#    BLAS before (banc.py, protocol of the trials above one second, one round, label ref-<date of label>).
set -euo pipefail
ETQ="$1"; RS="$2"; LIB="$3"; HMD="$4"; TRAV="$5"
OUT="dev/bench-versions/resultats/$ETQ"
mkdir -p "$OUT/decomposition"
echo "CAMPAGNE debut $(date '+%F %T')"
"$RS" dev/bench-versions/calibrer_chrono.R "$OUT/calibration.tsv"
echo "CALIBRATION finie $(date '+%F %T')"
python dev/bench-versions/banc_precis.py --etiquette "$ETQ" --reference ref-final-2026-11-30 --tours 3 \
  --rscript "$RS" --lib "$LIB" --hmd "$HMD" --travail "$TRAV"
for v in 2.0.0 3.0.0; do
  "$RS" dev/bench-versions/decomposer.R version=$v lib="$LIB" valeurs="$TRAV/valeurs-$ETQ" racine="$(pwd)" \
    sortie="$OUT/decomposition"
done
echo "DECOMPOSITION finie $(date '+%F %T')"
python dev/bench-versions/banc.py --etiquette "ref-${ETQ#precis-}" --cas hmd2d --versions 1.1.2 --taches fix rfix \
  --tours 1 --rscript "$RS" --lib "$LIB" --hmd "$HMD" --travail "$TRAV"
echo "CAMPAGNE FINIE $(date '+%F %T')"
