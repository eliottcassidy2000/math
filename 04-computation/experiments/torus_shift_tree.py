"""Exact support and scalar checks. No third-party modules required."""
from math import comb, gcd


def check(q):
    if not q:
        raise ValueError("failed check")


def carry(Z):
    return [1,Z[1]//2+Z[2]]+Z[3:]


def cyclic(m):
    return [m*comb(m-j,j)//(m-j) for j in range(m//2+1)]


def value(Z,r):
    n=0
    for a in reversed(Z):
        n=r*n+a
    return n


def three_tree(u,v):
    return ((2*u-v,u),(2*u+v,u),(u+2*v,v))


def descent(u,v):
    if u>3*v:
        return u-2*v,v
    if u>2*v:
        return v,u-2*v
    return v,2*v-u


for u in range(2,161):
    for v in range(1,u):
        if gcd(u,v)>1 or (u-v)%2==0:
            continue
        for w in three_tree(u,v):
            check(descent(*w)==(u,v))
        if (u,v)!=(2,1):
            check((u,v) in three_tree(*descent(u,v)))
for t in (5,9,13,15,41,43):
    u,v=(t+1)//2,(t-1)//2
    E,G=u*u-u*v+v*v,u*u+v*v
    check(4*E==t*t+3 and G==2*E-1)
    print("Odd leg, Eisenstein, Gaussian",t,E,G)
for m in range(3,17):
    Z=cyclic(m)
    hist=[0]*len(Z)
    for x in range(1<<m):
        rotate=((x<<1)|(x>>(m-1)))&((1<<m)-1)
        if x&rotate==0:
            hist[x.bit_count()]+=1
    check(hist==Z)
print("Enumerated cyclic supports through length 16")
for h in range(1,10):
    m=1<<h
    x=1
    for j in range(m):
        check(x.bit_count()==2**j.bit_count())
        x^=((x<<1)|(x>>(m-1)))&((1<<m)-1)
    check(x==0)
print("XOR impulses through dyadic length 512")
for kind,start in [('triangle',10),('cycle',70)]:
    for m in range(start,201):
        Z=[comb(m,j) for j in range(m+1)] if kind=='triangle' else cyclic(m)
        check(value(Z,2)==(3**m if kind=='triangle' else 2**m+(-1)**m))
        for t in range(1,m//(2 if kind=='triangle' else 10)+1):
            old=value(Z,2)
            Z=carry(Z)
            new=value(Z,2)
            check(new==old//2+int(old%4==1))
            check(3*5**(len(Z)-2)>new)
            for j in (1,2,4):
                check(sum(a*(-1)**i*j**(len(Z)-1-i)
                          for i,a in enumerate(Z))<0)
    print("Floor and sign checks through 200",kind)
for m in range(70,80):
    t=m//10
    check(3*5**(m//2-t-1)>2**(m-t)+1)
check(3*5**4*32>3**10+32)
check([(-4**i)%9 for i in range(4)]==[8,5,2,8])
check([(-4**i)%63 for i in range(4)]==[62,59,47,62])
print("Dyadic lift to 63 and all inequalities verified")
