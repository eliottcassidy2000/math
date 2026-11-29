"""Receiver H and spanning-cycle congruences from the original profile/case tapes."""
from collections import defaultdict
from math import comb, gcd
from pathlib import Path
import sys


def coefficients(row,n):
    e=[sum(row[r-1]*(-1)**(r-q)*comb(r,q) for r in range(q,7)) for q in range(1,7)]
    alpha=sum(v*pow(q,n,16) for q,v in enumerate(e,1) if q%2)
    beta=sum(v*(2*q if n%2 else 2*q*q) for q,v in enumerate(e,1) if q%2==0)
    return alpha%16,beta%16


def run(profiles_file,candidates_file):
    profiles={}
    for l in Path(profiles_file).read_text().splitlines():
        f=l.split()
        if f and f[0]=='profile':
            v=list(map(int,f[1:]))
            profiles[tuple(v[:4])]=v[4:10],v[10:]
    outcomes=defaultdict(set)
    counts=[0,0]
    for l in Path(candidates_file).read_text().splitlines():
        f=l.split()
        if not f or f[0]!='open':
            continue
        key=tuple(map(int,f[1:5]))
        n,sign,res,mod=(int(f[i]) for i in [5,6,10,12])
        eqs=[coefficients(r,n) for r in profiles[key]]
        # The signed target residues are (-sign,sign), since E61 is a multiple of 16.
        sol=[(h,c) for h in range(1,16,2) for c in range(16)
             if (n%2==0 or (c-res)%gcd(16,mod)==0)
             and all((a*h+b*c-t)%16==0 for (a,b),t in zip(eqs,[-sign,sign]))]
        hs=tuple(sorted({h for h,c in sol}))
        assert len(hs)==1 if n%2 else hs==(7,15)
        counts[n%2]+=1
        outcomes[key,n%4].add(hs)
    for key,hs in sorted(outcomes.items()):
        print(key,sorted(hs))
    assert counts==[3,48]
    print('even and odd orders',counts)


if __name__=='__main__':
    run(*sys.argv[1:])
