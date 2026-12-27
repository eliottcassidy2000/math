"""Exact checks of NORMS.md. No external packages."""
from math import gcd, isqrt
from itertools import combinations


def E(u,v):
    return u*u-u*v+v*v


def G(u,v):
    return u*u+v*v


def kids(u,v):
    return ((2*u-v,u),(2*u+v,u),(u+2*v,v))


def prime(p):
    return p>1 and all(p%k for k in range(2,isqrt(p)+1))


def orbit(p):
    x=4%p
    pos={}
    while x not in pos:
        pos[x]=len(pos)
        x=(x*x-2)%p
    return pos[x],len(pos)-pos[x]


def pell_order(p):
    a,b=1,0
    for j in range(1,p+2):
        a,b=(2*a+3*b)%p,(a+2*b)%p
        if (a,b)==(1,0):
            return j
    raise AssertionError(p)


K,H=[1],[0]
for n in range(2401):
    K.append(2*K[-1]+3*H[-1])
    H.append(K[-2]+2*H[-1])
C=[k+3*h for k,h in zip(K,H)]

for n in range(1,401):
    k,h,c=K[n],H[n],C[n]
    u=(c+1)//2
    q=E(u,u-1)
    assert k*k-3*h*h==1
    assert C[n]==K[n+1]-K[n]==H[n+1]+H[n]
    assert 2*q==K[n]*K[n+1] and 2*G(u,u-1)==K[2*n+1]
    assert E(u+k,u+k-1)==3*q
    assert (k%2==0 and u%2==0)==(n%4==3)
    if n%4==3:
        assert E(u,1)==q and E(u+k,1)==3*q
        assert u%3==0 and (u+k)%4==2
    assert (24*q%200==168)==(n%3==1)
    assert (24*(3*q-2)%600==456)==(n%3==1)
    assert C[3*n+1]==c*(2*c*c+3)
    assert (C[n]%71==0)==((2*n+1)%7==0)
    assert (C[n]%191861==0)==((2*n+1)%19==0)
    assert (h*h==4*H[n+1]+1)==(n==3)
    assert K[2*n]==2*K[n]**2-1
    assert all(c%(2**(2**i)+1) for i in range(2,9))
print('Pell, norm, residue and phase identities through index 400 passed')

# Independent descendant search in the full ternary tree with a finite start box.
limit=100
starts=nodes=0
found=[]
for u in range(2,limit+1):
    for v in range(1,u):
        if gcd(u,v)>1 or (u-v)%2==0:
            continue
        starts+=1
        target=3*E(u,v)
        todo=[(u,v,'')]
        while todo:
            a,b,w=todo.pop()
            nodes+=1
            if E(a,b)==target:
                found.append((u,v,w[0],len(w),a,b))
                assert w==w[0]*len(w)
            if E(a,b)<target:
                for c,(a1,b1) in zip('LMR',kids(a,b)):
                    todo.append((a1,b1,w+c))
expect=[]
for n in range(1,len(K)):
    u=(C[n]+1)//2
    if u>limit:
        break
    k=K[n]
    expect.append((u,u-1,'L',k,u+k,u+k-1))
    if n%4==3:
        expect.append((u,1,'R',k//2,u+k,1))
assert sorted(found)==sorted(expect)
print('start pairs, visited nodes',starts,nodes)
print('all tripling descendants',sorted(found))

for p,m,shape in [(5,3,(0,1)),(71,7,(0,3)),(191861,19,(0,9)),
                  (24697,252,(2,6)),(1597,1596,(2,18))]:
    assert prime(p) and pell_order(p)==m and orbit(p)==shape
    print('prime, order of Pell unit, critical-map preperiod/period',p,m,shape)
for ell in (7,19):
    hits=[m for m in range(1,24*ell+1) if m%8==7 and m%(3*ell)==0]
    print('prime index, period, compatible residues',ell,24*ell,hits)
    assert hits==([63] if ell==7 else [399])
assert [m for m in range(3192) if m%168==63 and m%456==399]==[399]

# Vortex conjugacy and the 57-branch phase system.
a,b,c,d=1,0,0,1
for _ in range(5):
    a,b,c,d=[x*pow(8,-1,71)%71 for x in
             (17*a-b,-225*a+17*b,17*c-d,-225*c+17*d)]
assert (a,b,c,d)==(2,6,36,2)
assert pow(4,5,71)==pow(48,4,71)==30
assert (40*40-3)==1597 and 42*42-4*42+1==1597
f,g=0,1
for _ in range(17):
    f,g=g,f+g
assert f==1597 and K[399]%1597==0
tests=[pow(42,1596//q,1597) for q in (2,3,7,19)]
assert 1 not in tests
print('42 to the four proper maximal divisor powers mod 1597',tests)


def arrow(t):
    j=t%57
    s=t%56
    d=s+1 if s<28 else -(s-27)
    return ((j-d)%57,(j+d)%57)


assert len({arrow(t) for t in range(3192)})==3192
assert all(arrow(t+1596)==arrow(t)[::-1] for t in range(3192))
assert {tuple(sorted(arrow(t))) for t in range(1596)}==set(combinations(range(57),2))
assert all(set(arrow(t)).isdisjoint(arrow(t+798)) for t in range(1596))
edges={pow(42,t,1597):set(arrow(t)) for t in range(1596)}
assert len(edges)==1596
print('3192 directed edges, 1596 unoriented edges, antipodes disjoint')

# All possible changed-site counts under a budget of 1596 removed edges.
from collections import Counter
from math import comb


def high_count(s,m):
    """Upper bound on the number of rows hitting at least s changed leaves."""
    if m>=s*s:
        return m
    t=min(m,(s-1)*m//(s*s-m))
    while t*s-comb(t,2)>m:
        t-=1
    return t


def support_screen(distance):
    killed=Counter()
    survivors=[]
    for m in range(1,min(3192,2*distance)+1):
        B=min(2*distance,isqrt(m*m*(m-1)))
        if m>B:
            killed['total']+=1
            continue
        f=3192-m
        k=min(high_count(56,m),3192-(3136*f+f+54)//(55+f))
        if k<4*m-3*B:
            killed['full']+=1
            continue
        n=min(m,28*k,k+(B-m)*(18+k)//361)
        lower=m+(m-n)+sum(max(0,m-n-comb(high_count(57-q,m),2)) for q in range(2,56))
        if lower>B:
            killed['layers']+=1
            continue
        if 4*(m-high_count(54,m))-2*n>B:
            killed['low degrees']+=1
            continue
        survivors.append((m,B,k,n))
    print('trade budget, exclusions, remaining (m,B,k,n)',distance,dict(killed),survivors)
    return survivors


assert support_screen(1596)==[(3192,3192,3192,3192)]
