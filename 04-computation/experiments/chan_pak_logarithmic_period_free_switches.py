"""Complementary Farey switches and the two moment law, little-endian positions."""
from fractions import Fraction
from math import gcd
from itertools import product


def check(x):
    if not x:
        raise ArithmeticError("complementary suffix check failed")


def f(x):
    u = h = 0
    for bit in bin(x)[2:]:
        if bit == '0':
            h += u+(u&1)
        u = (u<<1)+(bit=='1')
    return h


def L(a,b):
    return 111+1280*a*b+287*a+353*b+29*(f(a)+f(b)+(a&1)+(b&1))


def suffix(k,u,w,v):
    check(0<=v<(1<<(k-2)))
    return L((u<<k)+v, ((w+1)<<k)-1-v)


def settings(e):
    # Return actual occupied bitmasks of length 36*d, including the marks.
    d = 28*((3*e+43)//28)
    n = max(e-2,0)
    p = e+n+5
    for x in range(1<<n):
        word=0
        for j in range(n):
            ell = j+3
            stack = 12*d*(ell%3)
            for copy in (0,1):
                base = stack+copy*6*d+p-ell
                b = ((x>>j)&1)^copy
                # -1, 1, 1-z, z-1, 1-z, z-1
                word |= 1<<(base+b*d)
                for r in (2,3,4,5):
                    word |= 1<<(base+r*d+((1-b)^(r&1)))
        for k in range(3):
            word |= 1<<(12*k*d+p)
            word |= 1<<((12*k+8)*d+p)
        check(word.bit_length()<=36*d and not (word & (word>>1)))
        yield word


def placement(e,off):
    gap=e+3
    span=36*28*((3*e+43)//28)
    left=2+gap+off
    first=left+span+gap
    second=first+18+gap
    odd=second+18+gap
    free=odd+117+gap
    right=free+19+gap
    k=right+span+gap+2
    a,b=7+off,9+2*off
    quartet=sum(1<<i for i in (0,3,14,17))
    interior=(0x49254 ^ off)<<free
    moves=[0,quartet<<first,(quartet<<first)|(quartet<<second)]
    packet=list(settings(e))
    anchor=interior|(packet[0]<<left)|(packet[0]<<right)
    base=suffix(k,a,b,anchor)
    other=suffix(k,a,b,anchor|1)
    check((other-base)%4==2)
    for tail in (0,1):
        v0=anchor|tail
        x=(-((a<<k)+v0)*pow(2,-odd,29))%29
        change=sum(((x>>j)&1)<<(odd+29*j) for j in range(5))
        c=anchor|change|tail
        levels=[suffix(k,a,b,c|r) for r in moves]
        check(all(((a<<k)+(c|r))%29==0 for r in moves))
        s=((a+b+1)<<k)-1
        check(all((h-111-353*s)%29==0 for h in levels))
        check(all((h-levels[0])%4==0 and (h-levels[0]-i)%3==0
                  for i,h in enumerate(levels)))
        for i,r in enumerate(moves):
            u=interior|change|r|tail
            for o in range(len(packet)):
                y=(3*o+i) % len(packet)
                for m,n in ((o,0),(0,o),(o,y)):
                    v=u|(packet[m]<<left)|(packet[n]<<right)
                    check(not v & (v>>1) and not v&2)
                    h=suffix(k,a,b,v)
                    check((h-levels[i])%87==0)
                    check((h-levels[i]-348*(m+n))%(1<<e)==0)
                    check(((a<<k)+v)%29==0)
    if e==3:
        # One fixed cell for a. The high part of b selects the sum mod 29.
        vals=set()
        for tail in (0,1):
            x=(-((a<<k)+(anchor|tail))*pow(2,-odd,29))%29
            z=anchor|tail|sum(((x>>j)&1)<<(odd+29*j) for j in range(5))
            for r in moves:
                check(not ((z|r)&((z|r)>>1)))
                for high in range(1,30):
                    vals.add(suffix(k,a,high,z|r)%348)
        check(vals==set(range(1,348,2)))
        print("all odd classes mod 348 in one a-cell",len(vals))
    return k


def mixed():
    k=26
    for a,b,v in [(1,8,0),(16,13,0x42340),(5,4,0x24911)]:
        for i in range(k-2):
            for j in range(i+1,k-2):
                z=v & ~((1<<i)|(1<<j))
                lo,li,lj,hi=[suffix(k,a,b,w) for w in
                             (z,z|(1<<i),z|(1<<j),z|(1<<i)|(1<<j))]
                c=hi-li-lj+lo
                check(c==-(2560<<(i+j))-(29<<(j-i))-58*(j==i+1))
                if j>i+1:
                    for t in (3,5,9,29,87,145):
                        check((c-(-29*pow(2,-i,t)-2560*(1<<i))*(1<<j))%t==0)


def collision(t):
    # Three patterns, both parity offsets. Exact convolution in (A,B).
    d=3+((5*t).bit_length()-1)//2
    dist={(0,0):1}
    total=1
    for h,u in product(range(3),(0,2*d+1)):
        for j in range(d):
            i=7+h*(4*d+2)+u+2*j
            p=pow(2,i,t)
            a=(-29*pow(2,-i,t)-2560*p)%t
            nxt=dist.copy()
            for (x,y),z in dist.items():
                b=((x+a)%t,(y+p)%t)
                nxt[b]=nxt.get(b,0)+z
            dist=nxt
            total*=2
    check(sum(dist.values())==total)
    cost=Fraction(t*sum(z*z for z in dist.values()),total**2)
    r=t//gcd(t,87)
    check(len(dist)==t*r and cost*r>=1)
    if r==1:
        check(cost>=1)
    else:
        check(cost<1)
    return len(dist),cost


def run():
    mixed()
    print("nonadjacent mixed coefficients and adjacent correction pass")
    print("paired suffix widths",[(e,placement(e,e%2)) for e in range(3,8)])
    for t in (3,5,7,9,15,29,45,87,145,261):
        n,cost=collision(t)
        print("odd order, support, t times collision (rounded)",t,n,round(float(cost),8))


if __name__=='__main__':
    run()
