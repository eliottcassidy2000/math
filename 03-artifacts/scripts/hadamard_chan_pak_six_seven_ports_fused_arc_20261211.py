"""Finite compression proof for six and seven genuine +2 ports."""
from itertools import permutations
from collections import Counter
from functools import lru_cache

B=[{3,5,6,8}, {0,4,5,6,8}, {0,1,3,6}, {1,4},
   {0,2,5,6,7,8}, {2,3,6}, {3}, {0,1,2,3,5,6}, {2,3,5,6,7}]

P=[7,5,2,6]
S=[0,1,3,4,8]
def add(out):
    n=len(B)
    B.append(set(P) | set(out))
    for x in S:
        if x not in out:
            B[x].add(n)
    P.insert(0,n)

def table(rev, fused):
    E=-2
    fix=[x for x in S if not fused or x>1]+([E] if fused else [])
    subsets=[tuple(P[i] for i in range(len(P)) if j>>i&1)
             for j in range(1<<len(P))]
    zero=(0,)*len(P)
    def arc(a,b):
        if a==-1 or b==-1:
            return True
        if a==E:
            a=1 if rev else 0
        if b==E:
            b=0 if rev else 1
        yes=b in B[a]
        if not fused and rev and a+b==1:
            yes=not yes
        return yes
    @lru_cache(None)
    def allowed(a,b):
        return [tuple(int(x in s) for x in P) for s in subsets
                if ((arc(a,s[0]) and arc(s[-1],b)) if s else arc(a,b))]
    out=Counter()
    for w in permutations(fix):
        u=(-1,)+w+(-1,)
        D={zero:1}
        for a,b in zip(u,u[1:]):
            C=Counter()
            for key,value in D.items():
                for f in allowed(a,b):
                    C[tuple(x+y for x,y in zip(key,f))]+=value
            D=C
        for k,v in D.items():
            if all(k):
                out[k]+=v
    return out

add({3})
for out,lo,num,ret in [({0,1,3},8909,1440,486),({3},39295,7680,1458)]:
    add(out)
    one=(1,)*len(P)
    A,C=table(False,True),table(True,True)
    assert len(A)==len(C)==ret
    assert C-A=={one:2} and not (A-C)
    L,U=table(False,False),table(True,False)
    assert len(L)==len(U)==num and L[one]==lo and U[one]==lo+2
    assert U-L=={one:2} and not (L-U)
    print(P,lo,lo+2,num,ret)
