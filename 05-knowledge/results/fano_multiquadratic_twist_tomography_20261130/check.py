from fractions import Fraction as F
from math import gcd,isqrt
def mul(a,b): return a*b//gcd(a,b)**2
def prime(p): return p>1 and all(p%d for d in range(2,isqrt(p)+1))
def chi(a,p):
    t=pow(a%p,(p-1)//2,p)
    return -1 if t==p-1 else t
g=(7,65,30,22)
C=[1]
for a in g: C += [mul(a,b) for b in C]
assert len(set(C))==16
P={7:[(25,120)],65:[(-25,300),(-16,252)],455:[(-441,2352)]}
for d,m,n in [(30,3,2),(210,5,2),(78,26,1),(546,7,6),(22,50,49),
              (154,9,2),(1430,128,117),(10010,22,13),(165,16,11),
              (1155,11,4),(429,12,1),(3003,52,25)]:
    area=m*n*(m*m-n*n)
    s=isqrt(area//d)
    assert area==d*s*s and gcd(m,n)==1 and (m-n)%2==1
    P[d]=[(F(d*m,n),F(d*d*s,n*n))]
assert set(P)==set(C[1:])
for d,pts in P.items():
    for x,y in pts:
        x,y=F(x),F(y)
        assert y*y==x**3-d*d*x and y
        X2=((3*x*x-d*d)/(2*y))**2-2*x
        assert any(t.denominator!=1 for t in [x,y,X2,64*d**6/(y*y)])
print("16 nontorsion witnesses on 15 characters; 65-pair independence from prior Kummer check")
for m in (3,4):
    N=(1<<m)-1; idx=range(1,N+1)
    h=[0]+[len(P[d]) for d in C[1:N+1]]
    b=[sum(h[x] for x in idx if (x&y).bit_count()%2==0) for y in idx]
    s,t=(1<<(m-1))-1,(1<<(m-2))-1
    R=sum(b)//s
    assert R==sum(h)
    assert all(sum(b[y-1] for y in idx if (x&y).bit_count()%2==0)-t*R==(s-t)*h[x] for x in idx)
    print("Certified hyperplane dimensions; m, list, total:",m,b,R)
trace=lambda d,p:-sum(chi(x**3-d*d*x,p) for x in range(p))
probes={}
for p in range(5,2000,4):
    if not prime(p) or any(a%p==0 for a in g): continue
    word=sum((chi(a,p)<0)<<i for i,a in enumerate(g))
    if word in probes: continue
    t=trace(1,p)
    assert t and all(trace(d,p)==t*(-1)**((i&word).bit_count()%2) for i,d in enumerate(C))
    probes[word]=(p,t)
assert len(probes)==16
print("Walsh trace probes:",[probes[i] for i in range(16)])
A=2*3*5*7*11
used=[]; fresh=[]
for q in range(13,200):
    if not prime(q) or A%q==0 or any(d%q==0 for d in used): continue
    B=1+A*((A+q-1)*pow(A,-1,q*q)%(q*q))+A*q*q
    d=B**4-A**4
    x,y=F(d*B*B,A*A),F(d*d*B,A**3)
    assert d%q==0 and d%(q*q)!=0 and d%16==1
    assert y*y==x**3-d*d*x and x.denominator!=1
    assert all(chi(d,p)==1 for p in [3,5,7,11])
    used.append(d);fresh.append(q)
    if len(used)==4: break
assert len(used)==4
print("4 independent locally invisible squareclasses; fresh primes:",fresh)
