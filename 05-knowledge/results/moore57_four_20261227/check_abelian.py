"""Generate all singular abelian four-branch charts. Requires Python 3 and C++17."""
from collections import Counter
from itertools import permutations, product
from math import gcd
from pathlib import Path
import os
import subprocess
import tempfile

def mul(a,b):  # a+bi, i^2=-1
    return ((a[0]*b[0]-a[1]*b[1])%71,(a[1]*b[0]+a[0]*b[1])%71)

roots = [(1,0)]
for _ in range(55):
    roots.append(mul(roots[-1],(4,4)))
assert len(set(roots))==56 and mul(roots[-1],(4,4))==(1,0)
cosines = [tuple((x+y)%71 for x,y in zip(roots[i],roots[-i])) for i in range(56)]

def loops(x,y,z):
    return tuple(v%56 for v in (x,y,z,x+z-y,x+z,y-z,y-x))

def singular(x,y,z):
    a,b,c,d,e,f,g=[cosines[i] for i in loops(x,y,z)]
    return all((2110*(1-i)-7*(a[i]+b[i]+c[i]+d[i])-e[i]-f[i]-g[i])%71==0
               for i in range(2))

def relabel(t,p):
    a,b,c=t
    edges=[[0,0,0,0],[0,0,a,b],[0,-a,0,c],[0,-b,-c,0]]
    i=p[0]
    return tuple((edges[i][j]+edges[j][k]+edges[k][i])%56
                 for j,k in [(p[1],p[2]),(p[1],p[3]),(p[2],p[3])])

def order(u):
    return 56//gcd(56,*u)

def subgroup(gens):
    elements=[(0,0,0)]
    for v in gens:
        elements=[tuple((x+c*y)%56 for x,y in zip(u,v))
                  for u in elements for c in range(order(v))]
    return frozenset(elements)

def extensions(u):
    yield (u,)
    if order(u)==8:
        for v in product(range(0,56,8),repeat=3):
            if any(v):
                yield (tuple((x+y)%56 for x,y in zip(u,v)),)
    if order(u)==28:
        for v in product((0,28),repeat=3):
            if any(v):
                yield (u,v)
        for v in product((0,28),repeat=3):
            yield (tuple(x//2+y for x,y in zip(u,v)),)

def main():
    bad={t for t in product(range(56),repeat=3) if singular(*t)}
    census=Counter(order(t) for t in bad)
    assert census=={8:12,28:96,56:48}
    print("Singular character triples by order",sorted(census.items()))
    seen=set()
    records=[]
    for u in sorted(bad):
        for gens in extensions(u):
            S=subgroup(gens)
            if S in seen or not all(any(v) for v in zip(*(loops(*x) for x in S))):
                continue
            assert len(S) in (28,56)
            for p in permutations(range(4)):
                R=frozenset(relabel(x,p) for x in S)
                assert len(R&bad)==len(S&bad)
                seen.add(R)
            records.append((len(S),len(S&bad),len(gens),*gens[0],*(gens[1] if len(gens)==2 else (0,0,0))))
    records.sort(reverse=True)
    profile=Counter(row[:2] for row in records)
    assert profile=={(56,2):10,(56,4):11,(56,6):2,(28,4):2}
    counts=Counter(map(len,seen))
    assert counts=={56:366,28:24}
    print("Subgroups by size",sorted(counts.items()))
    print("Representatives by (component size, nullity)",sorted(profile.items()),flush=True)
    data=''.join(' '.join(map(str,row))+'\n' for row in records)
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'abelian'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                        str(Path(__file__).with_name('abelian.cpp')),'-o',str(exe)],check=True)
        subprocess.run([str(exe)],input=data,text=True,check=True)

if __name__=='__main__':
    main()
