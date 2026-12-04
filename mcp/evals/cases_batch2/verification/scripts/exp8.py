from h import *
obs=obsfile()
def dep(course, climb=6):
    segs=[{"type":"hover","duration_s":10},
          {"type":"speed","to_speed_kt":60,"rate_kt_per_s":2,"angle_deg":climb},
          {"type":"climb","angle_deg":climb,"until_alt_ft":1000},
          {"type":"speed","to_speed_kt":90,"rate_kt_per_s":1},
          {"type":"level","duration_s":60}]
    return {"start":{"lat":PAD[0],"lon":PAD[1],"alt_ft":7,"speed_kt":0,"course_deg":course,"ground_alt_ft":0},"segments":segs,"step_s":0.2}
base=["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
res={}
for c in [237,250]:
    t=fly(f"depc{c}",dep(c)); d,_,_=run(f"depc{c}",[t],base,observers=obs,quiet=True); res[c]=places_levels(d)
for k in PLACES: print(f"{k:28s}{res[237][k]:8.1f}{res[250][k]:8.1f}{res[250][k]-res[237][k]:8.1f}")
import csv
for c in [237,250]:
    rows=list(csv.DictReader(open(S+f"/runs/depc{c}.csv")))
    # closest approach to Statue and Battery
    import math
    for nm in ["Statue of Liberty","The Battery","Governors Island"]:
        la,lo=PLACES[nm]
        dmin=min(math.hypot((float(r['lat'])-la)*111000,(float(r['lon'])-lo)*111000*math.cos(math.radians(la))) for r in rows)
        print(c,nm,"closest m",round(dmin))
