#!/usr/bin/env bash
# Alternates dev/audit/bench_predict.R between WH 2.0.0 (user library) and 3.0.0 (private library), same R, same job.
# Usage, under heavy.sh: bash dev/audit/bench_predict_alt.sh <package root> <dir holding lib-WH-4.6.2> <Rscript.exe>
# (the private library is the one dev/passes_reference.sh installs; same minor version of R as the production one)
WT="$1"; T="$2"; RS="$3"
cd "$WT" || exit 1
for i in 1 2 3; do
  "$RS" dev/audit/bench_predict.R "$T/snap-200-$i.rds" 2>&1 | grep "^WH"
  R_LIBS="$T/lib-WH-4.6.2" "$RS" dev/audit/bench_predict.R "$T/snap-300-$i.rds" 2>&1 | grep "^WH"
done
echo "BENCH DONE"
