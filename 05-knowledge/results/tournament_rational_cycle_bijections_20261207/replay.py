from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import isqrt

def orbit(x, step):
    a=[]
    while x not in a:
        a.append(x)
        x=step(x)
    assert x==a[0]
    return a

Q={1,2,4}
for j in Q:
    assert {k for k in Q-{j} if (k-j)%7 in Q}=={2*j%7}
    d=pow(j,-1,7)
    t=(pow(24,d,29)+pow(24,-d,29))%29
    x=(14-t)%29
    y=pow(24,3*j,29)
    assert (2*x*x+18*x+2)%29==y
    assert ((x*x+20)%29)==(14-pow(24,4*d,29)-pow(24,-4*d,29))%29
    assert y*y%29==pow(24,6*j,29)

def cyc(c,x):
    return orbit(x,lambda z:z*z+c)
assert cyc(-F(29,16),-F(7,4))==[-F(7,4),F(5,4),-F(1,4)]
# Multiplication in Q(sqrt(33)), numerators over 12.
six=orbit((-12,1),lambda z:((z[0]**2+33*z[1]**2-213)//12,z[0]*z[1]//6))
assert six==[(-12,1),(-3,-2),(-6,1),(-12,-1),(-3,2),(-6,-1)]
for k,(a,b) in enumerate(six):
    assert (a*a+33*b*b-213,2*a*b)==tuple(12*t for t in six[(k+1)%6])
    assert six[(k+3)%6]==(a,-b)

def count_apex(bits):
    arrows={(0,1),(1,2),(2,0)}
    for i,b in enumerate(bits): arrows.add((3,i) if b else (i,3))
    return sum(all((a,b) in arrows for a,b in zip(p,p[1:])) for p in permutations(range(4)))
move=lambda x:(1-x[2],x[0],x[1])
long=orbit((0,0,0),move)
short=orbit((0,1,0),move)
assert len(long)==6 and len(short)==2
assert list(map(count_apex,long))==[3,5,5,3,5,5]
assert list(map(count_apex,short))==[5,5]

def repair_at(n):
    move=lambda x:2*x%n
    unseen=set(range(n)); vc=Counter()
    while unseen:
        a=orbit(min(unseen),move); vc[len(a)]+=1
        unseen.difference_update(a)
    def pair(x,y):
        return tuple(sorted((x,y)))
    arrows={}
    obstructions=Counter()
    for x,y in combinations(range(n),2):
        if (x,y) in arrows: continue
        old=(x,y)
        if x%7!=y%7 and (y-x)%7 not in Q: x,y=y,x
        while (u:=pair(x,y)) not in arrows:
            arrows[u]=x<y
            x,y=move(x),move(y)
        if (x<y)!=arrows[old]:
            obstructions[len(orbit(old,lambda a:pair(*map(move,a))))]+=1
    distances=[]
    for k in range(1,7):
        ans=0
        for (x,y),sign in arrows.items():
            a,b=(pow(2,k,n)*x%n,pow(2,k,n)*y%n)
            ans+= arrows[pair(a,b)]!=(sign==(a<b))
        distances.append(ans)
    return vc,obstructions,distances

for n,cycles,minflip in [(7,{1:1,3:2},0),(21,{1:1,2:1,3:2,6:2},3),
                         (63,{1:1,2:1,3:2,6:9},10),(189,{1:1,2:1,3:2,6:9,18:7},17)]:
    vc,o,d=repair_at(n)
    assert dict(vc)==cycles and sum(o.values())==d[0]==minflip
    print(n,dict(vc),dict(o),d)
assert repair_at(63)[2]==[10,18,28,18,10,0]

def prime(p): return p>1 and all(p%d for d in range(2,isqrt(p)+1))
def leg(a,p):
    t=a.numerator*pow(a.denominator,-1,p)%p
    assert t
    return 1 if pow(t,(p-1)//2,p)==1 else -1
def rail(t):
    a,b,d=t,-(t+1)/t,-1/(t+1)
    return [(a+d-b)/2,(a+b-d)/2,(b+d-a)/2]
for t in map(F,[1,49,1681]):
    a,b,d=rail(t)
    c=b-a*a
    assert cyc(c,a)==[a,b,d]
    for p in range(3,500,4):
        if not prime(p): continue
        dd=[b-a,d-b,a-d]
        if any(x.numerator%p==0 or x.denominator%p==0 for x in [a,b,d,c]+dd): continue
        signs=[leg(x,p) for x in dd]
        assert (len(set(signs))==1)==(p%8==3)
print("29 conjugacy, rational six-cycle, and 4-vertex contact cube passed")

for n,expected in [(7,{3:1}),(9,{1:1,3:1}),(63,{1:1,3:2,6:4}),
                   (65,{2:1,6:5})]:
    remaining=set(range(1,(n+1)//2))
    trace_orbits=Counter()
    while remaining:
        cyc_=orbit(min(remaining),lambda j:min(2*j%n,(-2*j)%n))
        remaining.difference_update(cyc_)
        trace_orbits[len(cyc_)]+=1
        if len(cyc_)==6:
            j=cyc_[0]; assert (64*j%n==j)==(n==63)
    assert dict(trace_orbits)==expected
    print("trace orbits away from 2:",n,dict(trace_orbits))
