from h import *
import math
obs=obsfile()
dep=S+"/runs/base236.csv"; arr=S+"/runs/arr6.csv"
n=29651/365
ops=S+"/runs/ops_day.csv"
open(ops,"w").write(f"name,track,count,local_time\ndep,{dep},{n:.4f},12:00\narr,{arr},{n:.4f},12:30\n")
d,c,lines=run("dnl_day",[],["--operations",ops,"--humidity","60","--temperature","288.15","--pressure","101.325","--origin",str(PAD[0]),str(PAD[1]),"-D",S+"/runs/dnl_day/dnl.csv"],observers=obs)
dnl=scattered(d+"/dnl.csv")
sd=scattered(d+"/dep_LAE.csv"); sa=scattered(d+"/arr_LAE.csv")
for k,v,a,b in zip(PLACES,dnl,sd,sa):
    chk=10*math.log10(n*(10**(a/10)+10**(b/10)))-49.37
    print(f"{k:28s} DNL {v:6.1f}  check {chk:6.1f}  SELdep {a:6.1f} SELarr {b:6.1f}")
