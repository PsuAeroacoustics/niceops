from h import *
import json
obs=obsfile()
air=["--humidity","70","--temperature","298.15","--pressure","101.3","--flow_resistance","20000","--origin",str(PAD[0]),str(PAD[1])]
d,c,_=run("fine_pts",[S+"/runs/base236.csv"],air,observers=obs)
print({k:round(v,1) for k,v in places_levels(d).items()})
for tag,grid in [("g20k",["--grid","-20000","20000","-20000","20000","--gridstep","200"]),("g30k",["--grid","-30000","30000","-30000","30000","--gridstep","200"]),("default",[])]:
    dd=S+f"/runs/fine_{tag}"; os.makedirs(dd,exist_ok=True)
    d,c,_=run(f"fine_{tag}",[S+"/runs/base236.csv"],air+grid+["--contour_file",dd+"/c.geojson","--cmin","55","--cmax","85","--cstep","5"],quiet=True)
    g=json.load(open(dd+"/c.geojson"))
    print(tag,[(f["properties"]["level_db"],round(f["properties"]["area_km2"],3)) for f in g["features"]])
