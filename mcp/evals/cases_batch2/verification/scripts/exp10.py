from h import *
import math
obs=obsfile()
base=["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
open(S+"/runs/idle.csv","w").write("duration,x,y,z,heading\n300,0,0,5,236\n")
for db,veh in [("B407","databases/B407.json"),("AS350",S+"/as350.json")]:
    d,c,lines=run(f"idle_{db}",[S+"/runs/idle.csv"],base,db=f"databases/{db}_fixed_load_factor.nod",veh=veh,observers=obs)
    for l in lines:
        if "Source origin" in l: print("  ",l)
    L=places_levels(d); print({k:round(v,1) for k,v in L.items()})
    for gt in ["hard"]:
        d,c,lines=run(f"idle_{db}_hard",[S+"/runs/idle.csv"],base+["--flow_resistance","20000"],db=f"databases/{db}_fixed_load_factor.nod",veh=veh,observers=obs,quiet=True)
        L=places_levels(d); print(" hard:",{k:round(v,1) for k,v in L.items()})
