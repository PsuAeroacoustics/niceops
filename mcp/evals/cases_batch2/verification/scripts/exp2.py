from h import *
obs=obsfile()
def dep(course, turns=(), climb=6):
    segs=[{"type":"hover","duration_s":10},
          {"type":"speed","to_speed_kt":60,"rate_kt_per_s":2,"angle_deg":climb},
          {"type":"climb","angle_deg":climb,"until_alt_ft":1000},
          {"type":"speed","to_speed_kt":90,"rate_kt_per_s":1}]
    segs+=list(turns)
    segs+=[{"type":"level","duration_s":60}]
    return {"start":{"lat":PAD[0],"lon":PAD[1],"alt_ft":7,"speed_kt":0,"course_deg":course,"ground_alt_ft":0},"segments":segs,"step_s":0.2}
res={}
V=[("base236",dep(236)),
   ("west260",dep(262,[{"type":"turn","bank_deg":-20,"turn_deg":30}])),
   ("buttermilk",dep(165,[{"type":"level","duration_s":20},{"type":"turn","bank_deg":20,"turn_deg":60}])),
]
for name,p in V:
    t=fly(name,p)
    d,c,_=run(name,[t],["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])],observers=obs)
    res[name]=places_levels(d)
print(" "*28+"".join(f"{n:>11s}" for n in res))
for k in PLACES: print(f"{k:28s}"+"".join(f"{res[n][k]:11.1f}" for n in res))
