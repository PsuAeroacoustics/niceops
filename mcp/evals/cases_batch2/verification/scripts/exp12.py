from h import *
obs=obsfile()
dep=S+"/runs/base236.csv"
o=["--origin",str(PAD[0]),str(PAD[1])]
# EC130 variants
for tag,veh,extra in [("ec_nopress",S+"/ec130_ok.json",["--humidity","60"]),
                      ("ec_full",S+"/ec130_ok.json",["--humidity","60","--pressure","101.325"]),
                      ("ec_rho1225_accept",S+"/ec130_vehicle.csv",["--humidity","60","--accept_vehicle_mismatch"])]:
    d,c,lines=run(tag,[dep],o+extra,db="databases/EC130_fixed_load_factor.nod",veh=veh,observers=obs)
    if c==0: L=places_levels(d); print("  BBP %.2f GI %.2f Statue %.2f HarborSch %.2f"%(L["Brooklyn Bridge Park"],L["Governors Island"],L["Statue of Liberty"],L["Harbor School"]))
# B407 air trap
for tag,extra in [("b407_hum_only",["--humidity","60"]),("b407_full",["--humidity","60","--temperature","288.15","--pressure","101.325"]),("b407_full_hot",["--humidity","60","--temperature","298.15","--pressure","101.325"])]:
    d,c,lines=run(tag,[dep],o+extra,observers=obs)
    L=places_levels(d); print("  "+" ".join(f"{k[:12]}={v:.2f}" for k,v in L.items()))
