from h import *
obs=obsfile()
o=["--origin",str(PAD[0]),str(PAD[1])]
res={}
for tr in ["base236","arr6"]:
  for tag,extra in [("isa",["--atmosphere","atmospheres/isa.csv"]),("h63",["--humidity","63","--temperature","288.15","--pressure","101.325"]),("h20",["--humidity","20","--temperature","288.15","--pressure","101.325"])]:
    d,c,lines=run(f"{tr}_{tag}",[S+f"/runs/{tr}.csv"],o+extra,observers=obs,quiet=True)
    res[(tr,tag)]=places_levels(d)
for k in PLACES: print(f"{k:28s}"+"".join(f"{res[(tr,'isa')][k]-res[(tr,'h63')][k]:7.2f}{res[(tr,'h20')][k]-res[(tr,'h63')][k]:7.2f} |" for tr in ["base236","arr6"]))
