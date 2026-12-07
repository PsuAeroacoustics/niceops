#!/bin/sh
# Brief 1, combined study: three weather days, MADS, three seeds each. From the repository root.
S=mcp/scenarios/east-hampton/route/study
for v in A-straight B-late C-curved-late; do
  /usr/bin/time -p build/niceops_route $S/$v.json -o $S/runs/$v -l $S/runs/$v.log -- \
    -d databases/S-76D_fixed_load_factor.nod -v databases/S-76D.json -j 6 > $S/runs/$v.out 2> $S/runs/$v.stderr
  echo "$v exit $?"
done
