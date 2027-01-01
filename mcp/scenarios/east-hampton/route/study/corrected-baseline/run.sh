#!/bin/sh
# The combined study again, against the corrected baseline (../../baseline-volpe.json): same problems, seeds and
# settings as ../*.json. From the repository root: run.sh [the niceops_route to run]. The stored runs are kept.
S=mcp/scenarios/east-hampton/route/study
R=${1:-build/niceops_route}
O=$S/runs/corrected-baseline
mkdir -p $O
{ git rev-parse HEAD; shasum -a 256 "$R" databases/S-76D_fixed_load_factor.nod databases/S-76D.json $S/../baseline-volpe.json; } > $O/versions.txt
for v in A-straight B-late C-curved-late; do
  /usr/bin/time -p nice "$R" $S/corrected-baseline/$v.json -o $O/$v -l $O/$v.log -- \
    -d databases/S-76D_fixed_load_factor.nod -v databases/S-76D.json -j 6 > $O/$v.out 2> $O/$v.stderr
  echo "$v exit $?"
done
