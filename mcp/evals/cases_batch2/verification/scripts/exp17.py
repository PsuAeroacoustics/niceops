from h import *
import numpy as np
obs=obsfile()
base=["--humidity","63","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
for a in [6,15]:
    d,c,lines=run(f"st{a}",[S+f"/runs/arrS{a}.csv"],base+["-S",S+f"/runs/st{a}/state.csv","--provenance_file",S+f"/runs/st{a}/prov.csv"],observers=obs)
    s=np.genfromtxt(S+f"/runs/st{a}/state.csv",delimiter=",",names=True)
    fe=s["fpa_e"]; print(a,"fpa_e min %.1f max %.1f; states below -13.9: %d of %d; fpa min %.1f"%(np.nanmin(fe),np.nanmax(fe),(fe< -13.9).sum(),fe.size,np.nanmin(s["fpa"])))
    print(open(S+f"/runs/st{a}/prov.csv").read().splitlines()[0])
    print(open(S+f"/runs/st{a}/prov.csv").read().splitlines()[3])
    for l in lines:
        if "Source origin" in l: print(l)
