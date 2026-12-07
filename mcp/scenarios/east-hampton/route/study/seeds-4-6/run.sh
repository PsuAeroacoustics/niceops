#!/bin/sh
# The study's A and C with seeds 4-6, side by side at
# 4 threads each. From the repository root.
S=mcp/scenarios/east-hampton/route/study
for v in A-straight C-curved-late; do
  build/niceops_route $S/seeds-4-6/$v.json -o $S/runs/seeds-4-6/$v -l $S/runs/seeds-4-6/$v.log -- \
    -d databases/S-76D_fixed_load_factor.nod -v databases/S-76D.json -j 4 > $S/runs/seeds-4-6/$v.out 2> $S/runs/seeds-4-6/$v.stderr &
done
wait
