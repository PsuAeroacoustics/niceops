from h import *
from arr import arr
obs=obsfile()
tr={}
for a in [6,8]:
    tr[a]=fly(f"arr{a}",arr(a),end_at=PAD)
base=["--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
conds={"grass_h60":["--humidity","60"],"grass_h40":["--humidity","40"],"grass_h85":["--humidity","85"],
       "hard_h60":["--humidity","60","--flow_resistance","20000"],"hard_h40":["--humidity","40","--flow_resistance","20000"]}
res={}
for cn,co in conds.items():
    for a in tr:
        d,c,_=run(f"x_{cn}_{a}",[tr[a]],base+co,observers=obs,quiet=True)
        res[(cn,a)]=places_levels(d)
print(f"{'place':28s}"+"".join(f"{cn:>12s}" for cn in conds))
for k in PLACES:
    print(f"{k:28s}"+"".join(f"{res[(cn,8)][k]-res[(cn,6)][k]:12.2f}" for cn in conds), "   abs6:", " ".join(f"{res[(cn,6)][k]:.1f}" for cn in conds))
