from h import *
import json
n=29651/365
ops=S+"/runs/ops_day.csv"
base=["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
for tag,grid in [("default",[]),("wide",["--grid","-15000","15000","-15000","15000","--gridstep","150"])]:
    d=S+f"/runs/g_{tag}"; os.makedirs(d,exist_ok=True)
    if os.path.exists(d+"/summary.csv"): os.remove(d+"/summary.csv")
    dd,c,lines=run(f"g_{tag}",[],base+grid+["--operations",ops,"-D",d+"/dnl.csv","-m",d+"/summary.csv","--contour_file",d+"/c.geojson","--contour_metric","dnl","--cmin","45","--cmax","75","--cstep","5"],quiet=True)
    print(tag,c)
    print(open(d+"/summary.csv").read())
    g=json.load(open(d+"/c.geojson"))
    for f in g["features"]: print("  DNL",f["properties"]["level_db"],"km2",round(f["properties"]["area_km2"],4))
    # SEL contour of arrival separately
