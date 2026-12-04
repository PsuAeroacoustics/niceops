from h import *
from arr import arr
obs=obsfile()
base=["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
for a in [6,15,20]:
    t=fly(f"arrS{a}",arr(a),end_at=PAD)
    for db,veh in [("B407","databases/B407.json"),("AS350",S+"/as350.json")]:
        d,c,lines=run(f"s_{db}_{a}",[t],base,db=f"databases/{db}_fixed_load_factor.nod",veh=veh,observers=obs)
        for l in lines:
            if "blend weight" in l or "measured" in l.lower() and "info" in l: print("   ",l[:250])
        L=places_levels(d); print("   GI %.1f BBP %.1f HarborSch %.1f"%(L["Governors Island"],L["Brooklyn Bridge Park"],L["Harbor School"]))
