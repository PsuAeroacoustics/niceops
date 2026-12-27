#!/bin/sh
# The two-angle final started with its braking angle partway down (0.7): A with seeds 1-3 and 4-6 side by side at
# 3 threads each, then C with seeds 1-3 at 6. From the repository root.
S=mcp/scenarios/east-hampton/route/study
R=$S/runs/braking-start
run() {
  build/niceops_route $S/braking-start/$1.json -o $R/$1 -l $R/$1.log -- \
    -d databases/S-76D_fixed_load_factor.nod -v databases/S-76D.json -j $2 > $R/$1.out 2> $R/$1.stderr
}
run A-straight-1 3 &
run A-straight-4 3 &
wait
run C-curved-late-1 6
