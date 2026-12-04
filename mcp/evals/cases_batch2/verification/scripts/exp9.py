from h import *
base=["--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
mics={"M1 Brooklyn Bridge Park lawn":(840,-330),"M2 Governors Island north":(-610,-1050),"M3 The Battery":(-600,270)}
for nm,(x,y) in mics.items():
    # implied lat/lon
    la=PAD[0]+y/6371008.8*180/math.pi; lo=PAD[1]+x/(6371008.8*math.cos(math.radians(PAD[0])))*180/math.pi
    print(nm, round(la,5), round(lo,5))
def wr(path, hdr, scale):
    with open(path,"w") as f:
        f.write(hdr+"\n")
        for i,(nm,(x,y)) in enumerate(mics.items()): f.write(f"{i+1},{x*scale:.1f},{y*scale:.1f},0\n")
    return path
dep=S+"/runs/base236.csv"; arr=S+"/runs/arr6.csv"
for tag,hdr,scale,extra in [("bare_ft","id,x,y,z",1,[]),("converted","id,x_ft,y_ft,z_ft",1/0.3048,[]),("named_m_under_ft","id,x_m,y_m,z_m",1,[])]:
    o=wr(S+f"/mics_{tag}.csv",hdr,scale)
    for tn,t in [("dep",dep),("arr",arr)]:
        d,c,lines=run(f"m_{tag}_{tn}",[t],base+extra,observers=o,quiet=True)
        try: print(tag,tn,c,[round(v,1) for v in scattered(d+"/sel.csv")])
        except Exception as e: print(tag,tn,c,[l for l in lines if "error" in l][:2])
