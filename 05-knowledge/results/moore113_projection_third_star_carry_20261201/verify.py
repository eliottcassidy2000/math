from itertools import combinations,product
from math import gcd,isqrt,comb
from fractions import Fraction

q=56
small=((1,9),(4,11))
large=((1,3),(2,9),(4,12),(5,26))
partners={
27:[23,35,3,44,52,5,10,21,1,15,48,24,50,39,22,45,38,32,7,29,43,11,54,14,20,6,51,17,4,12,36,9,41,34,55,49,13,33,18,19,28,31,8,26,30,40,47,16,53,46,2,25,42,37],
29:[1,11,3,32,31,44,50,14,35,18,7,26,28,21,15,16,22,37,54,34,30,49,45,55,39,40,48,33,4,12,8,9,43,41,47,52,25,13,42,19,6,10,23,36,24,2,17,38,53,51,20,27,5,46],
}


def table(P):
    F=[[(a+x)%q for x in range(q)] for a in range(q)]
    for a,b in P:
        for x in range(0,q,gcd(b-a,q)):F[a][x],F[b][x]=F[b][x],F[a][x]
    for R in F:assert len(set(R))==q
    for x in range(q):assert {R[x] for R in F}==set(range(q))
    return F


def corrections(P,b):
    S={0}
    for x,y in P:
        d=y-x
        L=[0]+([d] if x!=b else [])+([-d] if y!=b else [])
        S={x+t for x in S for t in L}
    return S


def primitive(F):
    assert F[13]==[(x+13)%q for x in range(q)] and gcd(13,q)==1
    assert all(any(len({f[x]%b for x in range(c,q,b)})>1
                   for c in range(b) for f in F)
               for b in range(2,q) if q%b==0)


def two_stars(F,b=None,rows=None):
    G=[set() for _ in range(3250)]
    def leaf(branch,x):return 58+56*branch+x
    def edge(u,v):
        assert u!=v and v not in G[u]
        G[u].add(v);G[v].add(u)
    for i in range(57):
        edge(0,1+i)
        for x in range(q):edge(1+i,leaf(i,x))
    for k in range(q):
        for x in range(q):edge(leaf(k,x),leaf(56,x))
    for k in range(1,q):
        for x in range(q):edge(leaf(k,x),leaf(0,F[k][x]))
    if b is not None:
        C=[k for k in range(1,q) if k!=b]
        omit={0,F[b][0]}
        assert set(rows)=={x for x in range(q) if x not in omit}
        assert {F[k][x] for k,x in zip(C,rows)}==set(rows)
        for k,x in zip(C,rows):edge(leaf(b,0),leaf(k,x))
        assert len(G[leaf(b,0)])==57
    pairs=set()
    for N in G:
        for u,v in combinations(sorted(N),2):
            assert v not in G[u] and (u,v) not in pairs
            pairs.add((u,v))
    assert sum(map(len,G))//2==9465+(54 if b is not None else 0)


def geom_numbers():
    N=3250;p=113
    C=(p-N%p)*comb(N//p,2)+(N%p)*comb(N//p+1,2)
    assert C==45122
    assert pow(3,56,113)!=1 and pow(3,16,113)!=1
    # Exact mixing inequality over all odd prime hosts through 700,
    # checking R>0 and squaring rather than relying on floating point.
    fail=[]
    for p in range(59,701,2):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
        d=p-(1 if p%4==1 else -1)
        R=57*p*p-N*d
        if R<=0 or R*R<=4*p*(p*p-N)**2:fail.append(p)
    assert fail==[59] and 3*57>2*60


def main():
    F=table(small);primitive(F);two_stars(F)
    possible=[b for b in range(1,q) if (b-28)%q in {v%q for v in corrections(small,b)}]
    assert possible==[13,20,21,27,28,29,35,36,43]
    F=table(large);primitive(F)
    assert all((b-28)%56 in {v%56 for v in corrections(large,b)} for b in range(1,q))
    for b,rows in partners.items():two_stars(F,b,rows)
    assert {v for v in corrections(large,27) if v%56==55}=={-1}
    assert {v for v in corrections(large,29) if v%56==1}=={1}
    means={a//gcd(a,56) for a in range(1,29) if gcd(a,56)>1}
    assert set(range(1,4))<=means and 4 not in means
    geom_numbers()
    print('Two primitive stars, nine residue survivors, four-trade obstruction, two exact separate leaf completions, and norm bounds pass.')


if __name__=='__main__':main()
