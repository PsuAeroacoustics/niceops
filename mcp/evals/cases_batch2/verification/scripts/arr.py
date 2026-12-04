from h import *
def arr(angle=6, course=56, final_alt=1000, decel_angle=None):
    da = decel_angle if decel_angle is not None else angle
    segs=[{"type":"level","duration_s":30},
          {"type":"speed","to_speed_kt":60,"rate_kt_per_s":1},
          {"type":"descent","angle_deg":angle,"until_alt_ft":None},
          {"type":"speed","to_speed_kt":0,"rate_kt_per_s":1.5,"angle_deg":-da},
          {"type":"hover","duration_s":10}]
    # until_alt chosen so decel ends near 40 ft: decel 40 s from 60 kt: dist ~ 0.5*30.9*40=617 m
    import math
    drop_ft = 617*math.tan(math.radians(da))/0.3048
    segs[2]["until_alt_ft"]=round(40+drop_ft)
    return {"start":{"lat":40.68,"lon":-74.04,"alt_ft":final_alt,"speed_kt":90,"course_deg":course,"ground_alt_ft":0},"segments":segs,"step_s":0.2}
if __name__=="__main__":
    t=fly("arr6",arr(6),end_at=PAD)
    import csv; rows=list(csv.DictReader(open(t))); print(rows[0]); print(rows[-1]); print(len(rows))
