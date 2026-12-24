import csv, math, statistics as st, sys
from collections import defaultdict
from pathlib import Path
root=Path(sys.argv[1] if len(sys.argv)>1 else "rerun")
known={10**12:37607912018,10**13:346065536839,10**14:3204941750802}
rows=[]
for group in ["prefix","ranges","holdout","alpha","recheck"]:
    data=defaultdict(lambda: defaultdict(list))
    check=defaultdict(set)
    with (root/(group+".csv")).open() as f:
        for r in csv.DictReader(f):
            x,w,t,n=map(int,(r["x"],r["width"],r["threads"],r["round"]))
            key=x,w,t
            check[key].add(int(r["count"]))
            if n:
                data[key][r["method"]].append(float(r["wall_ms"]))
    assert len(data)==dict(prefix=6,ranges=15,holdout=12,alpha=3,recheck=18)[group]
    totals=[0]*4
    hits=0
    print(group)
    for key,methods in data.items():
        x,w,t=key
        assert len(check[key])==1
        count=next(iter(check[key]))
        if not w: assert count==known[x]
        stats={}
        expect=7 if group!="prefix" else {10**12:9,10**13:7,10**14:5}[x]
        if w: assert set(methods)=={"sieve","gourdon"}
        elif group=="alpha": assert set(methods)=={"lmo","a1","a1.5","a2","a3","a5","a8"}
        else: assert set(methods)==({"lmo","dr","gourdon"}|({"meissel","lehmer"} if x<10**14 else set()))
        for name,times in sorted(methods.items()):
            assert len(times)==expect
            lo,med,hi=st.quantiles(times,n=4,method="inclusive")
            stats[name]=med
            rows.append([group,x,w,t,count,name,expect,lo,med,hi])
        result=" ".join(f"{m}={v:.2f}" for m,v in stats.items())
        if w:
            pick="sieve" if w*w<=10000*x else "gourdon"
            best=min(stats,key=stats.get)
            hits+=int(pick==best)
            totals=[a+b for a,b in zip(totals,[stats['sieve'],stats['gourdon'],stats[pick],stats[best]])]
            result+=f"  pick={pick[0]} extra={100*(stats[pick]/stats[best]-1):.1f}%"
        else:
            if group=="prefix": result+=f" ratio={stats['lmo']/stats['gourdon']:.3f}"
        print(x,w,t,count,result)
    if hits:
        print("hits",hits,len(data),"sum ms (sieve,gourdon,rule,best)",*[round(i,2) for i in totals])
with (root/"summary.csv").open("w",newline="") as f:
    out=csv.writer(f)
    out.writerow("group x width threads count method n q1_ms median_ms q3_ms".split())
    out.writerows(rows)
