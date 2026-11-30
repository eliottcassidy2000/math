from collections import Counter
from itertools import combinations,product
from math import isqrt,gcd

C=(2,3,5,7,11,13)
E=(29,41,59,71)
P=C+E
B=((2,7),(3,13),(5,11),(29,71),(41,59))
D=((7,29),(5,59))
def edge(x,y):return tuple(sorted((x,y)))
def project(p,m):
    a,b=p-29,p-71
    g=gcd(a,b)
    a,b=a//g,b//g
    if gcd(b,m)==1:return ('z',a*pow(b,-1,m)%m)
    return ('w',b*pow(a,-1,m)%m)
def val(n,p):
    s=0
    while n%p==0:
        n//=p
        s+=1
    return s
def main():
    inner=[p for p in P if p not in (29,71)]
    t={p:6*pow(p-71,-1,49)%49 for p in inner}
    assert {t[p]%7 for p in C}==set(range(1,7))
    assert {frozenset((p,q)) for p,q in combinations(inner,2) if val(p-q,7)==1} == {frozenset((3,59)),frozenset((13,41))}
    for q,sizes in [(7,[1,1,8]),(49,[1,1,1,1,1,1,2,2]),(343,[1]*10)]:
        assert sorted(Counter(project(p,q) for p in P).values())==sizes
        print('Farey reduction',q,[project(p,q) for p in P])
    for x,y in B:
        assert (x+y)%7==2
    raw={edge(p,q) for p,q in combinations(P,2) if isqrt(p+q)**2==p+q}
    assert raw=={edge(*e) for e in B+D}
    assert [(u,v) for v in range(2,22) for u in range(1,v) if gcd(u,v)==1 and v*v-u*u==7]==[(3,4)]
    assert [(u,v) for v in range(2,22) for u in range(1,v) if gcd(u,v)==1 and v*v-u*u==21]==[(2,5),(10,11)]
    fs=[]
    counts=Counter()
    for A in range(3):
        for X in range(3,5):
            Y=7-X
            left=[i for i in range(3) if i!=A]
            cycle={(i,j) for i,j in product(left,(X,Y))}
            match=[(i,j) for i,j in product(range(3),range(3,5)) if (i,j)!=(A,X)]
            for bits in product(range(2),repeat=5):
                T=dict(zip(match,bits))
                if sum(T[p] for p in cycle)%2!=1:continue
                S={edge(u,v) for u,v in product(B[A],B[X])}
                for (i,j),s in T.items():
                    S|={edge(B[i][b],B[j][b^s]) for b in range(2)}
                if not set(D)<=S:continue
                assert len(S)==14 and len(S^raw)==17
                fs.append(frozenset(S))
                counts[(A,X)]+=1
    assert len(set(fs))==len(fs)==32
    print('Fixed fold, retaining both cross edges:',len(fs),sorted(counts.items()))
if __name__=='__main__':
    main()
