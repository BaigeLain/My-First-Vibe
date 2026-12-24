"""Compare the original Windows LMO scale to fixed values in temporary builds.
Run on Windows with a trusted copy of prime_experiment_plus.py as argument.
No changes to the original file. CSV goes to stdout, summary goes to stderr.
"""
import argparse, csv, importlib.util, random, statistics, sys, time
from pathlib import Path
MARK="int scale=n<10000000000000L?5:(n<300000000000000L?8:12);"
KNOWN={10**12:37607912018,10**13:346065536839,10**14:3204941750802}
def source(cs,variant):
    if cs.count(MARK)!=1: raise ValueError("Unexpected BatchCount scale rule")
    if variant=="original": return cs
    if variant not in (2,3,5,8): raise ValueError(variant)
    return cs.replace(MARK,"int scale="+str(variant)+";")
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("script",type=Path)
    ap.add_argument("--threads",type=int,default=4,choices=range(1,65))
    ap.add_argument("--rounds",type=int,default=7,choices=range(1,101))
    cfg=ap.parse_args()
    spec=importlib.util.spec_from_file_location("lab_original",cfg.script.resolve())
    old=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    original=old.CS
    engines={}
    quiet=lambda *args:None
    try:
        for v in ["original",2,3,5,8]:
            old.CS=source(original,v)
            engine=engines[v]=old.Engine()
            engine.prepare(old.LMO,1,10**12,quiet)
        old.CS=original
        order=list(engines)
        rng=random.Random(20261224)
        writer=csv.writer(sys.stdout,lineterminator="\n")
        writer.writerow(["x","workers","round","variant","pi","elapsed_ms"])
        for x,ref in KNOWN.items():
            records={v:[] for v in engines}
            for rep in range(cfg.rounds+1):
                rng.shuffle(order)
                for v in order:
                    start=time.perf_counter_ns()
                    count=engines[v].count(old.LMO,1,x,cfg.threads,quiet)
                    ms=(time.perf_counter_ns()-start)/1e6
                    if count!=ref: raise ArithmeticError((x,v,ref,count))
                    writer.writerow([x,cfg.threads,rep,v,count,ms])
                    if rep: records[v].append(ms)
            print(x,{v:round(statistics.median(times),3) for v,times in records.items()},file=sys.stderr)
    finally:
        old.CS=original
        for engine in engines.values(): engine.cleanup()
if __name__=="__main__": main()
