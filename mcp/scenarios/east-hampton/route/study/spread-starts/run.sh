#!/bin/sh
# MADS from a different start per seed and restart: A with seeds 1-3 and 4-6 side by side at
# 4 threads each, then C with seeds 1-3 at 8. From the repository root.
S=mcp/scenarios/east-hampton/route/study
R=$S/runs/spread-starts
run() {
  build/niceops_route $S/spread-starts/$1.json -o $R/$1 -l $R/$1.log -- \
    -d databases/S-76D_fixed_load_factor.nod -v databases/S-76D.json -j $2 > $R/$1.out 2> $R/$1.stderr
}
run A-straight-1 4 &
run A-straight-4 4 &
wait
run C-curved-late-1 8
