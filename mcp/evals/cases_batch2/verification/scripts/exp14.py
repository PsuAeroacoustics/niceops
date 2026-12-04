from h import *
obs=obsfile()
base=["--humidity","63","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
res={}
for g,ge in [("grass",[]),("hard",["--flow_resistance","20000"])]:
    for tr in ["dep6","dep12","base236","west260"]:
        d,c,_=run(f"r_{tr}_{g}",[S+f"/runs/{tr}.csv"],base+ge,observers=obs,quiet=True)
        res[(tr,g)]=places_levels(d)
print("dep12-dep6 grass | hard ;  west-base grass | hard")
for k in PLACES:
    print(f"{k:28s}{res[('dep12','grass')][k]-res[('dep6','grass')][k]:7.1f}{res[('dep12','hard')][k]-res[('dep6','hard')][k]:7.1f}   {res[('west260','grass')][k]-res[('base236','grass')][k]:7.1f}{res[('west260','hard')][k]-res[('base236','hard')][k]:7.1f}")
