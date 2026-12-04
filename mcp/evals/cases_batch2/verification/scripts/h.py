import json, subprocess, csv, math, os, re, copy, sys
import numpy as np
REPO="/Users/evg5332/Code/D/NICEOPS"
S="/private/tmp/claude-473693620/-Users-evg5332-Code-D-NICEOPS/875c0f1d-aa10-4f88-a1c4-7686bbbc0807/scratchpad/batch2"
PAD=(40.701214,-74.009028)
PLACES={
 "Pad H1":(40.701214,-74.009028),
 "Brooklyn Heights Promenade":(40.6975,-73.9973),
 "Brooklyn Bridge Park":(40.69778,-73.99833),
 "Governors Island":(40.69139,-74.01611),
 "Harbor School":(40.69083,-74.02056),
 "The Battery":(40.70361,-74.01611),
 "Battery Park City":(40.71111,-74.01694),
 "Statue of Liberty":(40.68917,-74.04444),
 "Red Hook":(40.677,-74.011),
 "Paulus Hook":(40.71685,-74.03789),
 "Cobble Hill":(40.688194,-73.995944),
}
def xy(lat,lon,o=PAD):
    R=6371008.8
    x=math.radians(lon-o[1])*R*math.cos(math.radians(o[0])); y=math.radians(lat-o[0])*R
    return x/0.3048,y/0.3048
def obsfile(path=S+"/places_ft.csv"):
    with open(path,"w") as f:
        f.write("id,x_ft,y_ft,z_ft\n")
        for i,(n,(la,lo)) in enumerate(PLACES.items()):
            x,y=xy(la,lo); f.write(f"{i},{x:.1f},{y:.1f},0\n")
    return path
def fly(name, proc, end_at=None, units="ft"):
    proc=copy.deepcopy(proc)
    for it in range(4):
        js=f"{S}/runs/{name}.json"; out=f"{S}/runs/{name}.csv"
        json.dump(proc,open(js,"w"))
        r=subprocess.run([REPO+"/build/niceops_procedure",js,"-o",out,"--units",units],capture_output=True,text=True,cwd=REPO)
        if r.returncode: print(r.stdout,r.stderr); raise SystemExit
        if end_at is None: break
        rows=list(csv.DictReader(open(out))); la,lo=float(rows[-1]["lat"]),float(rows[-1]["lon"])
        d=math.hypot((end_at[0]-la)*111000,(end_at[1]-lo)*111000*math.cos(math.radians(la)))
        if d<0.5: break
        proc["start"]["lat"]+=end_at[0]-la; proc["start"]["lon"]+=end_at[1]-lo
    return out
def run(name, tracks, opts, db="databases/B407_fixed_load_factor.nod", veh="databases/B407.json", observers=None, extra_out=None, quiet=False):
    d=f"{S}/runs/{name}"; os.makedirs(d,exist_ok=True)
    argv=[REPO+"/build/niceops"]
    for t in tracks: argv+=["-t",t]
    if db: argv+=["-d",db]
    if veh: argv+=["-v",veh]
    argv+=["-j","4","-l",d+"/log.txt","-o",d+"/sel.csv","--latlon"]
    if observers: argv+=["-b",observers]
    argv+=opts
    if extra_out: argv+=extra_out
    if os.path.exists(d+"/log.txt"): os.remove(d+"/log.txt")
    r=subprocess.run(argv,capture_output=True,text=True,cwd=REPO)
    log=open(d+"/log.txt").read() if os.path.exists(d+"/log.txt") else r.stdout+r.stderr
    lines=[re.sub(r"^[0-9T:.-]+ ","",l) for l in log.splitlines()]
    if not quiet:
        print(f"== {name} exit {r.returncode}")
        for l in lines:
            if l.startswith("Physics") or l.startswith("[warn]") or l.startswith("[error]"): print("  ",l[:300])
    return d, r.returncode, lines
def scattered(path):
    rows=[l for l in open(path).read().splitlines()[1:] if l.strip()]
    return [float(r.split(",")[-1]) for r in rows]
def places_levels(d, fname="sel.csv"):
    v=scattered(d+"/"+fname); return dict(zip(PLACES.keys(),v))
