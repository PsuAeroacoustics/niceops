from h import *
import csv
obs=obsfile()
base=["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
rows=list(csv.DictReader(open(S+"/runs/arr6.csv")))
def write(name, step, q_alt, q_ll, vel=False):
    out=S+f"/runs/{name}.csv"
    with open(out,"w") as f:
        f.write("time,lat,lon,alt\n")
        k=int(round(step/0.2))
        sel=rows[::k]
        if sel[-1] is not rows[-1]: sel.append(rows[-1])
        for r in sel:
            a=float(r["alt_ft"]); a=round(a/q_alt)*q_alt if q_alt else a
            la=float(r["lat"]); lo=float(r["lon"])
            if q_ll: la=round(la,q_ll); lo=round(lo,q_ll)
            f.write(f"{float(r['time']):.1f},{la},{lo},{a}\n")
    return out
res={}
for name,args in [("adsb1",(1,25,5)),("adsb5",(5,25,5)),("adsb5_noq",(5,0,0))]:
    t=write(name,*args)
    d,c,lines=run(name,[t],base,observers=obs)
    for l in lines:
        if "load factor" in l.lower() and "[info]" in l: print("   ",l[:250])
    res[name]=places_levels(d)
d,c,_=run("arr6ref",[S+"/runs/arr6.csv"],base,observers=obs); res["ref"]=places_levels(d)
for k in PLACES: print(f"{k:28s}"+"".join(f"{res[n][k]:8.1f}" for n in res))
