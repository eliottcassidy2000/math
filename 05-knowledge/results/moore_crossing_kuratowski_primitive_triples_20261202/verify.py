from math import comb
from fractions import Fraction
from itertools import combinations

# Fixed maximum-cross-contact test. Conditions are necessary for girth five.
def board_cap(a,b):
    rows=[]
    masks=[]
    for m in range(1<<b):
        pos=[j for j in range(b) if (m>>j)&1]
        if all(y-x>=4 for x,y in zip(pos,pos[1:])):
            masks.append((m,len(pos)))
    masks.sort(key=lambda x:-x[1])
    best=0
    def dfs(i,t):
        nonlocal best
        if i==a:
            best=max(best,t)
            return
        cap=masks[0][1]
        for m,w in masks:
            if t+w+(a-i-1)*cap<=best: break
            if any(m&x for x in rows[-3:]): continue
            if rows and (m&((rows[-1]<<1)|(rows[-1]>>1))): continue
            if any((m&x).bit_count()>1 for x in rows): continue
            rows.append(m)
            dfs(i+1,t+w)
            rows.pop()
    dfs(0,0)
    return best
assert [board_cap(a,b) for a,b in [(8,8),(8,4),(8,2),(4,4),(4,2)]]==[13,7,4,4,2]
assert max((Fraction(comb(t,2)-2*max(0,t-8),t) for t in range(1,14)))==Fraction(68,13)

def data(s):
    T=2*(812-s)
    K=64*3250*(3250-T)
    assert 3185*2*T*T>9*K
    a=max(j for j in range(0,T//3+1,2) if 3185*j*(T-j)<=K)
    return 2*((1+a//2-s)//2)
assert max(data(s) for s in range(200))==34

E=92625-2826
D=comb(E,2)-848*comb(56,2)-2402*comb(55,2)
P=sum(k*sum(a*b for a,b in combinations(ds,2))
      for k,ds in [(389,[56,56]+[55]*6),(34,[56,56,55,55]),(1,[56,56])])
Q=(68*E)//13
p=Fraction(495518730,3983004378)
beta=Fraction(211,846)
assert int(p*(D-P+Q)+beta*(P-2*Q)+Fraction(Q,2))==505287673

n,m=3250,92625
T=comb(n,2)-m
L=n*(comb(57,4)+57**2*28*27//2+56*comb(57,2))
H=1738937382000
def F(V,a,b):
    q=2*a//(V*b)
    return 113*a-V*q*(q-1)*b-2*q*(2*a-V*q*b)
def slack(c):
    A=F(n-2,2*c,m)
    return A+F(n-1,A-2*c,T)+2*(L-H)
assert (slack(145372611),slack(145372612))==(-11226,10808)
