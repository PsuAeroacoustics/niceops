from h import *
obs=obsfile()
base=["--humidity","63","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1])]
dep=S+"/runs/base236.csv"; arr=S+"/runs/arr6.csv"
res={}
for tag,n in [("annual",29651/365),("half",29651/365/2),("sat",300),("flights_as_ops",29651/365/2)]:
    ops=S+f"/runs/ops_{tag}.csv"
    if tag=="flights_as_ops":
        # treat 29651 'operations' split dep/arr half each
        pass
    open(ops,"w").write(f"name,track,day\ndep,{dep},{n:.4f}\narr,{arr},{n:.4f}\n")
    d,c,_=run(f"o_{tag}",[],base+["--operations",ops,"-D",S+f"/runs/o_{tag}/dnl.csv"],observers=obs,quiet=True)
    res[tag]=dict(zip(PLACES,scattered(d+"/dnl.csv")))
for k in PLACES: print(f"{k:28s} annual {res['annual'][k]:6.1f} half-delta {res['half'][k]-res['annual'][k]:6.2f} sat {res['sat'][k]:6.1f} (+{res['sat'][k]-res['annual'][k]:.2f})")
