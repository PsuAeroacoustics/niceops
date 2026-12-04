from h import *
import csv
obs=obsfile()
base=["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
rows=list(csv.DictReader(open(S+"/runs/arr6.csv")))
sel=rows[::25]+[rows[-1]]
def write(name, off):
    out=S+f"/runs/{name}.csv"
    with open(out,"w") as f:
        f.write("time,lat,lon,alt_ft\n")
        for r in sel:
            a=round((float(r["alt_ft"])+off)/25)*25
            f.write(f"{float(r['time']):.1f},{float(r['lat']):.5f},{float(r['lon']):.5f},{a}\n")
    return out
res={}
for name,off in [("pa_raw",-290),("pa_fixed",0)]:
    t=write(name,off)
    d,c,lines=run(name,[t],base,observers=obs)
    res[name]=places_levels(d)
# also corrected track = raw + 290
t=S+"/runs/pa_corr.csv"
L=open(S+"/runs/pa_raw.csv").read().splitlines()
with open(t,"w") as f:
    f.write(L[0]+"\n")
    for l in L[1:]:
        p=l.split(","); p[3]=str(float(p[3])+290); f.write(",".join(p)+"\n")
d,c,lines=run("pa_corr",[t],base,observers=obs); res["pa_corr"]=places_levels(d)
for k in PLACES: print(f"{k:28s}"+"".join(f"{res[n][k]:8.1f}" for n in res))
