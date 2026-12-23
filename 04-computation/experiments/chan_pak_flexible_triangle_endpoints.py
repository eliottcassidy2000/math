"""Finite controls for flexible triangle endpoints and their reversed slots."""
from fractions import Fraction
from itertools import product
from functools import lru_cache
from math import isqrt


def check(x):
    if not x:
        raise ArithmeticError('flexible endpoint failure')


def rc(w):
    return ''.join(str(1-int(i)) for i in w[::-1])


def G(w):
    y,p=1,0
    for c in w:
        if c=='0':
            y+=p+(p&1)
        p=2*p+int(c)
    return y


def direct(w,i):
    # Insert a directed triangle at w[i:i+2], with exactly s apex wins.
    s=int(w[i:i+2],2)
    tags=w[:i]+'1'*s+'0'*(3-s)+w[i+2:]
    n=len(tags)
    rows=[(1<<n)-(2<<j)+((b=='0')<<n) for j,b in enumerate(tags)]
    rows.append(sum((b=='1')<<j for j,b in enumerate(tags)))
    rows[i]^=1<<(i+2)
    rows[i+2]^=1<<i
    @lru_cache(None)
    def paths(v,m):
        if not m:
            return 1
        h=0
        t=m&rows[v]
        while t:
            a=t&-t
            h+=paths(a.bit_length()-1,m-a)
            t-=a
        return h
    h=sum(paths(v,(2<<n)-1-(1<<v)) for v in range(n+1))
    paths.cache_clear()
    return h


def check_table():
    rows=[('101','100',-4),('1010','1011',2),('10011','11011',8),('011','1011',2)]
    reach=Fraction(1,3)
    for u,v,k in rows:
        a,b=int(u,2),int(v,2)
        size=1<<(a.bit_length()+b.bit_length())
        lo,hi=Fraction(a*b,size),Fraction((a+1)*(b+1),size)
        check(lo<reach<hi)
        reach=hi
        for mid in ('','0','1','10'):
            w=u+mid+rc(v)
            other=rc(w.lstrip('0'))
            h=3*G(w)+k
            check(direct(w,len(u)-3)==h)
            check(direct(other,len(v)-3)==h+2)
            check(h%3==2)
        print('prefixes',u,v,lo,hi)
    check(reach>Fraction(2,3))


def slots(A,x,y,places,settings):
    d=A.bit_length()
    B=int(bin(A)[2:][::-1],2)
    for i,z in zip(places,settings):
        mask=((1<<d)-1)<<i
        x=(x&~mask)|((z*B)<<i)
        y=(y&~mask)|(((1-z)*A)<<i)
    def F(v):
        return Fraction(int(rc(bin(v)[2:]),2),1<<v.bit_length())
    b=bin(x)[2:]+rc(bin(y)[2:])
    return A*x+B*y,A*F(y)+B*F(x),(G(b)-1)//2


def check_slots():
    n=0
    for A in (1,3,11,13,19,25,45):
        d=A.bit_length()
        B=int(bin(A)[2:][::-1],2)
        x=(1<<81)+62493355
        y=(1<<80)+5517438
        for i in (2,17,27):
            for D in range(d,d+19):
                r=[slots(A,x,y,[i,i+D],b) for b in product((0,1),repeat=2)]
                check(len({u[:2] for u in r})==1)
                h,j,k,l=(a[2] for a in r)
                mixed=l-j-k+h
                check(mixed==-A*B*((1<<(D-d))+(1<<(2*i+D)))-(D==d))
                n+=1
    print('mixed coefficients and slope checks',n)


def test_lattice():
    # Integer roots rounded into the prescribed low-bit coset.
    for exponent in (140,300,600):
        N=(1<<exponent)+23
        Y=N//3
        D=1<<(exponent//10)
        for A in (1,11,13,19,25):
            B=int(bin(A)[2:][::-1],2)
            x0,y0=D//3,D//5
            T=isqrt(4*A*B*Y)+1
            T+=((A*x0+B*y0-T)%D)
            S=isqrt(T*T-4*A*B*Y)
            seed=x0+D*((T-A*x0-B*y0)//D*pow(A,-1,B)%B)
            x=seed+(T+S-2*A*seed)//(2*A*B*D)*B*D
            y=(T-A*x)//B
            check(A*x+B*y==T and x%D==x0 and y%D==y0)
            C=slots(A,x,y,[],[])[1]
            # Rechoose the nearest lattice point for the shifted tangent.
            shift=int(C*D)//D
            t=T-shift-1+((-T+shift+1+A*x0+B*y0)%D)
            if t+int(C)<isqrt(4*A*B*Y)+1:
                t+=D
            S=isqrt(
                (t*D+int(C*D))**2-4*A*B*Y*D**2)//D
            seed=x0+D*((t-A*x0-B*y0)//D*pow(A,-1,B)%B)
            x=seed+(t+S-2*A*seed)//(2*A*B*D)*B*D
            y=(t-A*x)//B
            check(A*x+B*y==t and x%D==x0 and y%D==y0)
            h=3*G(bin(x)[2:]+rc(bin(y)[2:]))
            check(abs(h-N)**5<10**15*N**2)
        print('lattice exponent',exponent)



def characters():
    tested=0
    for A in (1,11,19):
        d=A.bit_length()
        B=int(bin(A)[2:][::-1],2)
        def mix(i,j):
            D=abs(i-j)
            return -A*B*((1<<(D-d))+(1<<(i+j)))-(D==d)
        for t in (3,5,7,9,11):
            period=next(j for j in range(1,t+1) if pow(2,j,t)==1)
            D=(2*d+4)*period
            check((mix(0,D+d)-mix(0,2*D+d)-mix(D,D+d)+mix(D,2*D+d))%t==1)
            for s in range(2,11):
                gap=s+d-1
                step=(gap+d+1)*period
                low=[[32+(j*t+i)*step for i in range(t)] for j in range(4)]
                high=[g[-1]+gap for g in low]
                for i,g in enumerate(low):
                    for j in range(i,4):
                        c=sum(mix(a,high[j]) for a in g)
                        check(c%t==0 and c%(1<<s)==(i==j)*(1<<(s-1)))
                        tested+=1
    print('grouped character diagonals and zero upper terms',tested)


if __name__=='__main__':
    check_table()
    check_slots()
    test_lattice()
    characters()
