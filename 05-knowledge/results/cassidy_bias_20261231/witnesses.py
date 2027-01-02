"""Exact auxiliary Latin-square and angular collision certificates."""
from itertools import permutations, product
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb, isqrt, perm, ceil

# Words of gains at a fixed six-set of losses. Slot zero is the missing label.
words = list(permutations(range(6)))
def disjoint(a,b):
    return all(x!=y for x,y in zip(a,b))
def compatible(a,b):
    return a==b or sum(a[i]==b[i] for i in range(1,6)) <= 1
def search(taken,pool):
    if len(taken)==6:
        yield tuple(taken)
        return
    for idx,row in enumerate(pool):
        if row[0]!=len(taken):
            continue
        rem=[w for w in pool[idx+1:] if disjoint(w,row)]
        yield from search(taken+[row],rem)
def orbit(square):
    for row in square:
        for tail in permutations(range(1,6)):
            order=(0,)+tail
            pal={row[j]:i for i,j in enumerate(order)}
            yield tuple(sorted(tuple(pal[w[j]] for j in order) for w in square))
def clique(ns,graph):
    if not ns:
        return 0
    return max(1+clique([q for q in ns[i+1:] if q in graph[w]],graph)
               for i,w in enumerate(ns))
first=words[0]
reduced=set(search([first],[w for w in words if disjoint(w,first)]))
seen=set()
counts=Counter()
runs=0
for square in sorted(reduced):
    if square in seen:
        continue
    part=set(orbit(square))
    assert part<=reduced and not seen.intersection(part)
    seen.update(part)
    pool=[w for w in words if all(compatible(w,r) for r in square)]
    group=list(search([],pool))
    edges={s:{t for t in group if t!=s and
             all(compatible(r,w) for r in s for w in t)} for s in group}
    k=clique(group,edges)
    counts[k]+=len(part)
    runs+=1
assert seen==reduced and max(counts)==4
print("Reduced Latin squares, orbits",len(reduced),runs)
print("Maximal family sizes and frequencies",sorted(counts.items()))

# If the sixth loss is unspecified, four trades sharing it contribute
# at least 4*5-6=14 distinct partial words. Each costs six pair slots.
for k in range(1,5):
    assert 6*(5*k-comb(k,2))>=21*k

# Exact squared probabilities for two copies with a,b shared losses,gains.
shells=Counter(i*i+j*j+k*k for i,j,k in product(range(-8,9),repeat=3)
               if 0<i*i+j*j+k*k<=80)
n=sum(shells.values())
charts=3250*comb(57,4)
def vector(a,b,u,w):
    return (a,b,u,a+u-b,w,a+w-b)
states=[v for idx in product(range(7),repeat=4) if min(v:=vector(*idx))>=0
        and max(v[0]+v[2],v[0]+v[4])<=6]
trans=defaultdict(list)
for end in states:
    for nxt in states:
        if any(a<b for a,b in zip(end,nxt)):
            continue
        prev=tuple(a-b for a,b in zip(end,nxt))
        k=1
        for a,b in zip(end,nxt):
            k*=comb(a,b)
        trans[end].append((prev,k,sum(nxt)))
dp={(0,)*6:1}
for m in shells.values():
    powers=[m**i for i in range(25)]
    dp={v:sum(dp.get(prev,0)*k*powers[i] for prev,k,i in edges)
        for v,edges in trans.items()}
print("Histogram states and transitions",len(states),sum(map(len,trans.values())))

def upper(d,g):
    q=F(3,2)
    terms=[F(dp[v],n**sum(v))*q**(2*(a-b)) for a in range(d-g+1)
           for b in range(d+1) for v in [vector(a,b,d-a,d-a)]]
    scale=10**16
    return F(1+isqrt(int(max(terms)*scale**2)),scale)
def cost(g):
    if g==6:
        return 4*upper(6,g)
    if g==5:
        return max(i*upper(5,g)+j*upper(6,g)
                   for i in range(5) for j in range(10) if 50*i+21*j<=200)
    if g>=3:
        return max(i*upper(5,g)+j*upper(6,g) for i in range(5) for j in range(21) if 20*comb(g,2)*i + g*comb(g-1,2)*j <=80*comb(g,2))
    col=min(g,2)
    return (530,52,4)[col]*upper(5,g)+(1768,210,20)[col]*upper(6,g)
A=[cost(g) for g in range(7)]
print("Local cost in trillionths",[ceil(v*10**12) for v in A])
def event(c,k,b):
    T=[1]+[0]*b
    for _ in range(k):
        T=[sum(comb(j,i)*T[j-i]*A[c-i] for i in range(j+1)) for j in range(b+1)]
    R=sum(comb(c,j)*T[j] for j in range(b+1))
    R*=charts*n*{5:530,6:1768}[c]*comb(52-c,k)
    R*=F(n**(12*k),perm(n,12*k))
    print("Center, misses, faults, upper in millionths",c,k,b,ceil(R*10**6))
    return R
def branch(m,k):
    caps={5:F(387,10**9),6:F(4417,10**11)}
    charges={5:1609,6:4760}
    attenuation={}
    for d in (5,6):
       c=caps[d]; w=charges[d]
       for a in range(d+1):
           for b in range(d+1):
               v=vector(a,b,d-a,d-a)
               assert F(dp[v],n**sum(v))**d <= c**(2*d)*w**(a+b),(d,a,b)
       score=next(s for s in range(1,10**6) if s**(m-1)>=w**(k-1)*10**(4*(m-1)))
       attenuation[d]=F(score,10**4)
       assert attenuation[d]**(m-1)>=w**(k-1)
    value=2652*max(caps[5]*attenuation[5]/5+3*caps[6]*attenuation[6]/6,
                   4*caps[6]*attenuation[6]/6)
    marginal=charts*53*value**k*F(comb(56,k),comb(m,k))*F(n**(12*k),perm(n,12*k))
    print('Branch threshold, selected, upper in millionths',m,k,ceil(marginal*10**6))
    return marginal
failure=F(1111,10**12)+F(919819,10**6)+event(5,4,0)+event(6,5,6)
e0=event(6,3,0)
groups=[event(6,4,i) for i in range(6)]

failure+=branch(18,7)
excess=e0+sum(groups[:5])/5
print("Hard-event upper in millionths",ceil(failure*10**6))
print("Expected excess upper in millionths",ceil(excess*10**6))
assert failure+excess/68<1
print("Complete failure upper in millionths",ceil((failure+excess/68)*10**6))
assert 5*46*234>18*n+5*68
assert 619*28>17192+6*7
print("Visible pairs, changed readings overall, per branch",46-3-4,n-233,56-27-17)
