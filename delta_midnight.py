#!/usr/bin/env python3
"""Δ-Lab midnight experiment: exact finite synchronous binary radius-1 rings.
Python 3 + NumPy. No network, no external data. Run: python delta_midnight.py
Outputs midnight_results.json next to the script.
"""
import itertools, json, math, os, random
from pathlib import Path
import numpy as np

def rulefn(rule, n, x):
    m=(1<<n)-1
    l=((x<<1)|(x>>(n-1)))&m
    r=(x>>1)|((x&1)<<(n-1))
    # 57: flip unless left=0,right=1; 50: dead cell born if >=1 live neighbor
    if rule==57:
        return (x^(l|(~r&m)))&m
    if rule==50:
        return (~x&(l|r))&m
    y=x&0
    for p in range(8):
        if rule>>p&1:
            y=y|((l if p&4 else ~l)&(x if p&2 else ~x)&(r if p&1 else ~r))
    return y&m

def checker(n):
    assert n%2==0
    a=sum(1<<i for i in range(0,n,2))
    return a, ((1<<n)-1)^a

def basin(rule,n):
    """Exact reverse iteration from the two-phase checkerboard attractor."""
    a,b=checker(n)
    assert rulefn(rule,n,a)==b and rulefn(rule,n,b)==a
    states=np.arange(1<<n,dtype=np.uint32)
    dest=rulefn(rule,n,states)
    d=np.full(1<<n,-1,dtype=np.int16)
    d[[a,b]]=0
    t=0
    while True:
        new=(d==-1)&(d[dest]>=0)
        if not new.any(): break
        t+=1; d[new]=t
    return d

def exact_damage(n, d, k):
    a,b=checker(n); total=good=0; worst=-1; fail=None
    for pos in itertools.combinations(range(n),k):
        mask=sum(1<<i for i in pos)
        for s in (a,b):
            t=int(d[s^mask]); total+=1
            if t>=0: good+=1; worst=max(worst,t)
            elif fail is None: fail={"phase":format(s,f"0{n}b"),"flips_lsb_zero":list(pos),"damaged":format(s^mask,f"0{n}b")}
    return {"recovered":good,"total":total,"max_steps_success":worst,"first_failure":fail}

def scan(n):
    """Blind cycle search: no pattern, period or phase preselected.
    Exclude cycles containing an all-0/all-1 state. For each remaining cycle,
    test whether every one-bit flip in every phase enters that SAME cycle.
    Count nontrivial robust cycles, and bounded candidates (every phase has
    >= n/2 consecutive zeros on cyclic ring). Rank by exact basin size.
    """
    N=1<<n; x=np.arange(N,dtype=np.uint32); rules=[]; counts={"robust_cycles":0,"bounded_cycles":0}
    for rule in range(256):
        # independent bitwise truth-table for all 256 including 50/57
        l=((x<<1)|(x>>(n-1)))&(N-1); r=(x>>1)|((x&1)<<(n-1))
        t=np.zeros(N,dtype=np.uint32)
        for p in range(8):
            if rule>>p&1:t|=((l if p&4 else ~l)&(x if p&2 else ~x)&(r if p&1 else ~r))&(N-1)
        assert np.array_equal(t,rulefn(rule,n,x)), (rule, n, np.flatnonzero(t!=rulefn(rule,n,x))[:10])
        succ=t.tolist()
        labels=[-1]*N; cycles=[]; counts_by_id=[]
        for start in range(N):
            if labels[start]>=0: continue
            path=[]; visited={}; q=start
            while labels[q]<0 and q not in visited:
                visited[q]=len(path);path.append(q);q=succ[q]
            if labels[q]>=0: cid=labels[q]
            else:
                cid=len(cycles);cycles.append(path[visited[q]:]);counts_by_id.append(0)
            for q in path: labels[q]=cid
            counts_by_id[cid]+=len(path)
        good=[]
        for cid,cyc in enumerate(cycles):
            if 0 in cyc or N-1 in cyc:continue
            if any(labels[s^(1<<i)]!=cid for s in cyc for i in range(n)):continue
            bounded=all("0"*(n//2) in format(s,f"0{n}b")*2 for s in cyc)
            counts["robust_cycles"]+=1; counts["bounded_cycles"]+=bounded
            good.append(dict(rule=rule,period=len(cyc),basin=counts_by_id[cid],cycle=[format(s,f"0{n}b") for s in cyc],bounded=bounded))
        if good:rules.append(dict(rule=rule,robust_cycles=len(good),best=max(good,key=lambda z:z["basin"])))
    return dict(n=n,initial_states=N,qualifying_rules=len(rules),**counts,ranking=sorted(rules,key=lambda z:-z["best"]["basin"]))

def repeated(rule,n,interval,seed=20261222,trials=400,pulses=200):
    """Start in same checkerboard phase; paired random sites by seed.
    Flip one bit, then run exactly interval steps; record each pre-next-pulse
    checkerboard membership and whether all 200 checkpoint tests succeeded.
    No claim of permanent recovery under continuous disturbance.
    """
    a,b=checker(n); rng=random.Random(seed); checkpoints=all_good=0
    for _ in range(trials):
        s=a; ok=True
        for _ in range(pulses):
            s^=1<<rng.randrange(n)
            for _ in range(interval):s=rulefn(rule,n,s)
            hit=s in (a,b);checkpoints+=hit;ok&=hit
        all_good+=ok
    return dict(interval=interval,seed=seed,trials=trials,pulses=pulses,checkpoints=checkpoints,checkpoint_total=trials*pulses,all_good_trajectories=all_good)

def trace(rule,n,positions,steps=24):
    a,b=checker(n); s=a^sum(1<<i for i in positions)
    out=[]
    for t in range(steps+1):
        out.append(format(s,f"0{n}b"));s=rulefn(rule,n,s)
    return out

def main():
    result={"method":"All 256 ECA, periodic ring, synchronous updates; exact finite enumeration; blind filtering over nonuniform cycles; subsequent checkerboard-focused checks.","scan":[],"exact":[],"persistent":[]}
    for n in (8,10,12,14,16):
        v=scan(n);result["scan"].append(v)
        print(n,"blind rules:",v["qualifying_rules"],"cycles:",v["robust_cycles"],"bounded:",v["bounded_cycles"],"top:",[(q["rule"],q["best"]["basin"]) for q in v["ranking"][:2]],flush=True)
    for n in (8,10,12,14,16,18,20,22):
        for rule in (50,57):
            d=basin(rule,n); vals={"n":n,"rule":rule,"basin":int((d>=0).sum()),"total":len(d),"max_basin_steps":int(d.max()),"damage":{str(k):exact_damage(n,d,k) for k in (1,2,3)}}
            result["exact"].append(vals)
            print(n,rule,vals["basin"],"/",len(d),[(k,z["recovered"],z["total"],z["max_steps_success"]) for k,z in vals["damage"].items()],flush=True)
    for rule in (50,57):
        for interval in (1,2,4,8,16):
            z=repeated(rule,16,interval);result["persistent"].append(dict(rule=rule,n=16,**z));print("persistent",rule,interval,z["checkpoints"],z["all_good_trajectories"],flush=True)
    result["traces"]={str(rule):trace(rule,16,[6,7],24) for rule in (50,57)}
    dest=Path(__file__).with_name("midnight_results.json");dest.write_text(json.dumps(result,indent=2),encoding="utf-8")
    print("Wrote",dest.name,flush=True)
if __name__=="__main__":main()
