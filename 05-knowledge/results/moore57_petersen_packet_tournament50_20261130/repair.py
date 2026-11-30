from itertools import combinations
from collections import Counter
from math import gcd
def norm(d):
    r=d%65
    return min(r,65-r)


def bit(d):
    return 1<<(norm(d)-1)


def mask(S):
    b=0
    for i,j in combinations(S,2):
        x=bit(i-j)
        assert not (b&x)
        b|=x
    return b


def mult(a,m):
    return sum(bit(a*d) for d in range(1,33) if m>>(d-1)&1)




def seed_orbits(S):
    X=mask(S)
    N=[i for i in range(1,65) if bit(i)&X]
    classes=[(0,*T) for T in combinations(N,4) if all(bit(i-j)&X for i,j in combinations(T,2))]
    sites=lambda A: {tuple(sorted((i+a)%65 for i in A)) for a in range(65)}
    plus,minus=sites(S),sites([-x for x in S])
    assert len(plus)==len(minus)==65 and not plus&minus
    assert {A for A in plus|minus if 0 in A}==set(classes)
    holders={}
    for A in plus|minus:
        for e in combinations(A,2): holders.setdefault(e,[]).append(A)
    assert all(len(L)==2 and sum(A in plus for A in L)==1 for L in holders.values())
    adj={A:set() for A in plus|minus}
    for A,B in holders.values(): adj[A].add(B);adj[B].add(A)
    reached,todo=set(),[next(iter(plus))]
    while todo:
        A=todo.pop()
        if A in reached:continue
        reached.add(A);todo.extend(adj[A]-reached)
    assert len(reached)==130

def automorphisms(S):
    # Color refinement of two copies followed by branching on a smallest cell.
    G={u:[v for v in range(65) if v!=u and bit(v-u)&mask(S)] for u in range(65)}
    def search(a,b):
        while True:
            def sig(u,c):return (c[u],tuple(sorted(Counter(c[v] for v in G[u]).items())))
            s,t=[sig(u,a) for u in G],[sig(u,b) for u in G]
            if Counter(s)!=Counter(t):return
            alphabet={x:i for i,x in enumerate(sorted(set(s)))}
            A,B=[alphabet[x] for x in s],[alphabet[x] for x in t]
            if len(set(A))==len(set(a)):break
            a,b=A,B
        sizes=Counter(A)
        if len(sizes)==65:
            out={c:u for u,c in enumerate(B)}
            f=tuple(out[c] for c in A)
            assert all({f[v] for v in G[u]}==set(G[f[u]]) for u in G)
            yield f
            return
        c=min((c for c in sizes if sizes[c]>1),key=lambda c:sizes[c])
        index=A.index(c)
        for j in range(65):
            if B[j]==c:
                aa,bb=A[:],B[:];aa[index]=bb[j]=65
                yield from search(aa,bb)
    yield from search([1]+[0]*64,[1]+[0]*64)

def certificates():
    cases=[
        [(0,2,5,42,61),(0,8,20,38,49),(0,1,15,22,32)],
        [(0,1,3,31,45),(0,4,10,19,57),(0,5,16,41,48)],
    ]
    for case in cases:
      for T in case:
        for S in case:
          assert any(mult(a,mask(S))==mask(T) and a%5 in (1,4) for a in range(1,33) if gcd(a,65)==1)
    for S in sum(cases,[]):
        seed_orbits(S)
        ways=list(automorphisms(S))
        assert len(ways)==8
        assert all(all(f[i]==i*f[1]%65 for i in range(65)) and f[1]%5 in (1,4) for f in ways)
        print(S, 'two exact clique covers; eight origin-fixed automorphisms, all preserve the pentagon steps')

if __name__=='__main__':certificates()
