"""Evaluate every two-cluster receiver on the reduced 51 chart/order targets.

Arguments: quotient polynomial table from elliptic_two_ports.cpp, unit_receivers.cpp
output, and receiver_cycles.py output, in that order.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path
import sys

from elliptic_receivers import TARGET, onto, wins


@cache
def quotient(mask):
    sites = (0,1)+tuple(i+2 for i in range(9) if mask & (1<<i))
    def reachable(reverse):
        seen = {0}
        for _ in sites:
            seen |= {j for j in sites if any(wins(j,i) if reverse else wins(i,j) for i in seen)}
        return len(seen)==len(sites)
    tri = [set(t) for t in combinations(sites,3) if all(sum(wins(i,j) for j in t)==1 for i in t)]
    small_cuts = [pair for size in [1,2] for pair in combinations(sites,size)
                  if all(not t.isdisjoint(pair) for t in tri)]
    return reachable(False) and reachable(True), small_cuts


def run(table_path,profile_path,candidate_path):
    table = {}
    for line in Path(table_path).read_text().splitlines():
        r,mask,*poly = map(int,line.split())
        table[r,mask]=list(zip(poly[::3],poly[1::3],poly[2::3]))
    profiles = {}
    for line in Path(profile_path).read_text().splitlines():
        v = line.split()
        if v[0]=='profile':
            data=list(map(int,v[1:]))
            profiles[tuple(data[:4])] = data[4:10],data[10:]
    cases=defaultdict(list)
    for line in Path(candidate_path).read_text().splitlines():
        data=line.split()
        if data[0]=='open':
            key = tuple(map(int,data[1:5]))
            n, sign, residue, modulus = (int(data[i]) for i in (5,6,10,12))
            cases[n].append((key,sign,residue,modulus))
    by_case=Counter()
    joint=Counter()
    joint_best={}
    tests=Counter()
    best = {}
    nearest_gain = {}
    selected = {}
    for n,choices in cases.items():
        for mask in range(1,512):
            strong,cuts=quotient(mask)
            if not strong: continue
            for a in range(1,n-mask.bit_count()):
                b=n-mask.bit_count()-a
                if any(sum(a if i==0 else b if i==1 else 1 for i in pair)<=2 for pair in cuts):
                    continue
                # Entrance slots at digits 0 and 1 are independently filled by surjections.
                u=[onto(a,j) for j in range(16)]
                v=[onto(b,j) for j in range(16)]
                def evaluate(r):
                    return sum(c*u[i]*v[j] for i,j,c in table[r,mask])
                cycles=evaluate(0)
                admissible=[case for case in choices if cycles%case[3]==case[2]]
                tests['strong feedback']+=len(choices)
                tests['cycle residue']+=len(admissible)
                if not admissible:continue
                fs=tuple(evaluate(r) for r in range(1,7))
                if gcd(*fs)>1: continue
                for key,sign,res,mod in admissible:
                    by_case[key,n,sign,res,mod]+=1
                    tests['all necessary conditions tested']+=1
                    lower,upper=(sum(x*c for x,c in zip(fs,row)) for row in profiles[key])
                    radius=max(abs(lower-TARGET+sign),abs(upper-TARGET-sign))
                    result=(radius,key,n,sign,res,mod,a,b,mask,cycles,lower,upper)
                    chart = (key,n,sign)
                    if chart not in selected or result < selected[chart]:
                        selected[chart] = result
                    forced=bool(res)
                    if (lower+sign-TARGET)%16 == (upper-sign-TARGET)%16 == 0:
                        joint[chart]+=1
                        if forced not in joint_best or result < joint_best[forced]:
                            joint_best[forced]=result
                    if forced not in best or result < best[forced]:best[forced]=result
                    gain_record=(abs(upper-lower-2*sign),result)
                    if forced not in nearest_gain or gain_record<nearest_gain[forced]:
                        nearest_gain[forced]=gain_record
                    tests['target hits']+=int(radius==0)
    for forced in [True,False]:
        vals=[by_case[key,n,sg,res,mod] for n,choices in cases.items()
              for key,sg,res,mod in choices if bool(res)==forced]
        print('forced',forced,'served',sum(v>0 for v in vals),'of',len(vals),'range',min(vals),max(vals))
        print('nearest by endpoint radius',best[forced])
        extra=[joint[key,n,sg] for n,choices in cases.items() for key,sg,res,mod in choices if bool(res)==forced]
        print('matching joint endpoint mod16',sum(u>0 for u in extra),'cases',sum(extra),'total',joint_best.get(forced))
        print('nearest signed gain',nearest_gain[forced])
    print('tests:',dict(tests))
    for chart,record in sorted(selected.items()):
        radius,key,n,sign,res,mod,a,b,mask,cycles,first,second = record
        print('selected',*key,n,sign,res,mod,'widths',a,b,'mask',mask,'cycles',cycles,'radius',radius)
    assert len(selected)==51 and tests['target hits']==0


if __name__ == '__main__':
    run(*sys.argv[1:])
