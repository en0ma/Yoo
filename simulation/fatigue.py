import itertools,csv,math
from pathlib import Path
rows=[]
for bg,head,interval,d,u,capacity,loss in itertools.product([0,.1,1,10],[3,10,100],[.1,1,10],[.1,1,43.133],[10,100,400],[1,10,100],[1e-8,1e-6,1e-4]):
    work=d*1e-6*u
    harvest=(head*.01+bg*(interval-.01))/300*.02*.19*.5
    stored=capacity*work; successes=0
    for i in range(1000):
        cap=capacity*work*math.exp(-loss*successes)
        stored=min(cap,stored+harvest)
        if stored>=work*(1-1e-12):
            stored=max(0,stored-work);successes+=1
    retention=math.exp(-loss*1e6)
    rows.append([bg,head,interval,d,u,capacity,loss,harvest/work,successes,retention,successes==1000,successes==1000 and retention>=.9])
Path("results").mkdir(exist_ok=True)
with open("results/fatigue.csv","w") as f:
    w=csv.writer(f);w.writerow(['background_lux','pulse_lux','period_s','thickness_um','loss_J_m3','reservoir_cycles','fatigue_per_switch','harvest_work_ratio','successful_pulses','retention_at_million_switches','energy_pass','joint_proxy_pass']);w.writerows(rows)
print("FATIGUE",len(rows),sum(r[-2] for r in rows),sum(r[-1] for r in rows))
