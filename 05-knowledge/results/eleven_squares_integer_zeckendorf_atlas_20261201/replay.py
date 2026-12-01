"""Exact finite checks for the accompanying proofs (SymPy for the octic)."""
from math import gcd
from itertools import combinations
import sympy as s

H={1,3,4,5,9}
def chi(a):
    return 0 if a%11==0 else 1 if a%11 in H else -1
def vp(a,p):
    r=0
    while a%p==0:
        a//=p
        r+=1
    return r
F=[0,1]
for _ in range(100):
    F.append(F[-1]+F[-2])
assert [chi(x) for x in F[:10]]==[0,1,1,-1,1,1,-1,-1,-1,1]
for j in range(90):
    assert chi(F[j+5]+F[j])==1
    assert chi(F[j+5]-F[j])==(-1)**j
for m in range(1,11):
    assert vp(F[10*m],11)==1+vp(m,11)
    assert F[10*m]//11%11==5*m%11
assert [F[j] for j in (2,4,8,10)]==[1,3,21,55]
assert 1+3-21+55==F[9]+F[4]+F[2]==38
assert 1+3+21+55==80

for k in range(1,5):
    q=11**k
    roots=[4,8]
    mod=11
    while mod<q:
        roots=[next(z for i in range(11)
                    if ((z:=r+i*mod)**2-z-1)%(11*mod)==0)
               for r in roots]
        mod*=11
    for a,d in zip(roots,(5,10)):
        order=d*11**(k-1)
        assert pow(a,order,q)==1
        assert all(pow(a,order//p,q)!=1 for p in (2,5,11) if order%p==0)
    if k<=2:
        transports={(a,b) for a in range(q) if a%11 in H for b in range(q)}
        orbit={frozenset((b,(a+b)%q)) for a,b in transports}
        assert len(orbit)==len(transports)
    for b in (1,11,121):
        if not 0<b<q: continue
        def mate(a,j):
            return q if j==a else a if j==q else (2*a-j)%q
        left=set(range(q+1)); sizes=[]
        while left:
            reached={left.pop()}; stack=list(reached)
            while stack:
                j=stack.pop()
                for a in (0,b):
                    t=mate(a,j)
                    if t not in reached:
                        reached.add(t);left.remove(t);stack.append(t)
            sizes.append(len(reached))
        g=gcd(b,q)
        L=q//g
        assert sorted(sizes)==sorted([L+1]+[2*L]*((g-1)//2))

def hpaths(vertices, flip=None):
    p=len(vertices)
    paths=[[0]*p for _ in range(1<<p)]
    for i in range(p):
        paths[1<<i][i]=1
    for m,v in enumerate(paths):
        for i in range(p):
            if v[i]==0: continue
            for j in range(p):
                if m>>j&1: continue
                edge=(vertices[j]-vertices[i])%11 in H
                if flip is not None and {vertices[i],vertices[j]}==set(flip):
                    edge=not edge
                if edge: paths[m|1<<j][j]+=v[i]
    return sum(paths[-1])
assert hpaths(range(11))==55*1729==95095
assert hpaths(range(11),(0,1))==89357
assert hpaths(range(1,11))==15745
assert hpaths(range(2,11))==2879
assert 89357-95095+17290==11552

x=s.symbols('x')
f=x**8-20*x**7+178*x**6-842*x**5+1923*x**4-496*x**3-6754*x**2+12420*x-6865
D=-5*31*104053
assert all(s.isprime(p) for p in (31,104053))
assert s.discriminant(f,x)==D*(2**4*367*614321)**2
assert [(s.degree(g),e) for g,e in s.factor_list(f,modulus=11)[1]]==[(1,1),(3,1),(4,1)]
assert D%4==1 and D%11==7 and chi(D)==-1
assert 11*D*D==2861312509948475
assert 143**2+24**2==145**2 and (143,24,145)==(12**2-1,2*12,12**2+1)
print('Verified Fibonacci sign phases, lifted pair actions, exact Paley counts and octic discriminant.')

def mask_paths(n, mask):
    a=[[False]*n for _ in range(n)]
    for i,(x,y) in enumerate(combinations(range(n),2)):
        if mask>>i&1:
            a[y][x]=True
        else:
            a[x][y]=True
    d=[[0]*n for _ in range(1<<n)]
    for i in range(n):
        d[1<<i][i]=1
    for b in range(1<<n):
        for i in range(n):
            for j in range(n):
                if a[i][j] and not b>>j&1:
                    d[b|1<<j][j]+=d[b][i]
    return sum(d[-1])
for n,first,second,p,q in [(5,4,260,5,9),(6,20,28,19,23)]:
    delta=first^second
    assert delta and delta&(delta-1)==0
    assert (mask_paths(n,first),mask_paths(n,second))==(p,q)
print('Verified literal one-arc jumps over both Chan–Pak holes.')

A=s.Matrix(11,11,lambda i,j:int((j-i)%11 in H))
assert A*A+A+3*s.eye(11)==3*s.ones(11,11)
cols=[]
for i in range(5):
    v=s.eye(11)[:,i]-s.eye(11)[:,i+1]
    cols.extend((v,A*v))
P=s.Matrix.hstack(*cols)
assert P[:10,:].det()==1
M=s.Matrix([[0,-3],[1,-1]])
assert A*P==P*s.diag(M,M,M,M,M)

dd=[[0]*11 for _ in range(1<<11)]
dd[1][0]=1
for mask in range(1,1<<11):
    for i in range(11):
        if dd[mask][i]:
            for j in range(11):
                if not (mask>>j&1) and A[i,j]:
                    dd[mask|1<<j][j]+=dd[mask][i]
assert {dd[-1][j] for j in H}=={628}
assert {dd[-1][j] for j in set(range(1,11))-H}=={1101}
print('Verified the five integral Hecke blocks and the marked endpoint counts.')
from fractions import Fraction as R
def root_sign(d):
    v=vp(abs(d),11)
    return -(1 if d>0 else -1) if v%2 else chi(abs(d)//11**v)
assert [root_sign(d) for d in (1,-3,21,-55)]==[1,1,-1,1]
assert [root_sign(d) for d in (1,3,21,55)]==[1,1,-1,-1]
a,b=0,1
counts=[0,0,0]
for n in range(1,50001):
    a,b=b,a+b
    signs=[root_sign(d) for d in (a,-a,n*(n+1)//2)]
    for i,t in enumerate(signs):
        counts[i]+=t==-1
    if n%10==0:
        m=n//10
        j=vp(m,11)
        assert vp(a,11)==j+1 and a//11**(j+1)%11==5*(m//11**j)%11
        assert -1 in (signs[0],signs[2])
assert counts==[24791,20207,26893]
assert R(4,10)+R(1,10)*(R(11,12)+R(1,24))==R(119,240)
assert R(4,10)+R(1,10)*R(1,24)==R(97,240)
assert R(4,11)+2*(R(1,12)+R(1,264))==R(71,132)
assert R(23,24)+R(71,132)-1==R(131,264)
print('Verified the sign atlas through 50,000 Fibonacci and triangular indices.')
