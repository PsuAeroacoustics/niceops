from h import *
obs=obsfile()
def dep(climb_deg, v1=60, course=236, turn=None):
    segs=[{"type":"hover","duration_s":10},
          {"type":"speed","to_speed_kt":v1,"rate_kt_per_s":2,"angle_deg":climb_deg},
          {"type":"climb","angle_deg":climb_deg,"until_alt_ft":1000},
          {"type":"speed","to_speed_kt":90,"rate_kt_per_s":1},
          {"type":"level","duration_s":60}]
    return {"start":{"lat":PAD[0],"lon":PAD[1],"alt_ft":7,"speed_kt":0,"course_deg":course,"ground_alt_ft":0},"segments":segs,"step_s":0.2}
res={}
for name,p in [("dep6",dep(6)),("dep12",dep(12,50)),("dep3",dep(3,70))]:
    t=fly(name,p)
    d,c,_=run(name,[t],["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])],observers=obs)
    res[name]=places_levels(d)
for k in PLACES: print(f"{k:28s}"+"".join(f"{res[n][k]:8.1f}" for n in res))
