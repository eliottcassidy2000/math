from itertools import permutations, combinations
from collections import Counter
from math import prod
import sympy as sy

def edge(i,j):return tuple(sorted((i,j)))
def cyc(p):return frozenset(edge(p[i],p[(i+1)%5]) for i in range(5))
V=tuple(range(5))
E=frozenset(combinations(V,2))
sheets={frozenset((C,E-C)) for p in permutations(V) for C in [cyc(p)]}
assert len(sheets)==6
def act(S,g):return frozenset(frozenset(edge(g[i],g[j]) for i,j in C) for C in S)
def shape(g):
    left=set(range(len(g)));out=[]
    while left:
        i=next(iter(left)); n=0
        while i in left:
            left.remove(i);i=g[i];n+=1
        out.append(n)
    return tuple(sorted(out,reverse=True))
lookup={}
sheets=list(sheets)
for g in permutations(V):
    c=shape(g)
    d=shape([sheets.index(act(S,g)) for S in sheets])
    assert lookup.setdefault(c,d)==d
assert lookup=={
 (1,1,1,1,1):(1,1,1,1,1,1), (2,1,1,1):(2,2,2), (2,2,1):(2,2,1,1),
 (3,1,1):(3,3), (3,2):(6,), (4,1):(4,1,1), (5,):(5,1)}
def fits(t,p,proj=False):
    return all(m<=sum(int(sy.mobius(d))*p**(f//d) for d in sy.divisors(f))//f+(proj and f==1)
               for f,m in Counter(t).items())
for p in (2,3,5,7,11):
    for a,b in lookup.items():
        assert (fits(a,p)!=fits(b,p)) == (p==5 and a==(1,)*5)
assert not fits((1,)*6,5) and fits((1,)*6,5,True)

# Relabeling orbit of the regular carousel has an unmarked sheet
# and a two-bit orientation of its two pentagons.
orient=frozenset((i,(i+d)%5) for i in V for d in (1,2))
orbit={frozenset((g[i],g[j]) for i,j in orient) for g in permutations(V)}
owners=Counter(act(frozenset((cyc(V),E-cyc(V))),g) for g in permutations(V))
assert len(orbit)==24 and owners=={S:20 for S in sheets}
a=[0,1,3,8,19]
reads=[(sum(a[i]*a[j] for i,j in C)-sum(a[i]*a[j] for i,j in D))**2 for C,D in sheets]
vd=lambda x:prod(j-i for i,j in combinations(x,2))
assert vd(reads)!=0 and vd(reads)%vd(a)**3==0
x=sy.Symbol('x'); f=x**5-x-5
assert sy.Poly(f,x,modulus=3).is_irreducible
assert sy.Poly(f-(x*x+x+1)*(x**3+x*x+1),x,modulus=2).is_zero
assert all(sy.Poly(g,x,modulus=2).is_irreducible for g in [x*x+x+1,x**3+x*x+1])
assert sy.discriminant(f,x)==239*8171 and sy.isprime(239) and sy.isprime(8171)
assert all(f.subs(x,i)%5==0 for i in range(5))
print("120 permutation controls, local capacities, 24 labels and the quintic example passed.")
