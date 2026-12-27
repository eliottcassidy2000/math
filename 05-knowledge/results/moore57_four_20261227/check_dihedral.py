"""Finite checks of the two polygon readings and the golden marking resolvents."""
from math import gcd, isqrt
from itertools import product
from collections import Counter


def cycles():
    for h in range(6):
        F = 2**(2**h)+1
        m = 2**(h+1)
        assert pow(2,m//2,F)==F-1 and pow(2,m,F)==1
        if h==5:
            assert F%641==0
    for n in (3,5):
        j = (2-1)%n
        tour = []
        for _ in range(n):
            tour.append(2**(1+(1-j)%n))
            j = (j+1)%n
        assert tour==([2,8,4] if n==3 else [2,32,16,8,4])
    print("Fermat orbit lengths 2,4,8,16,32,64 and both address rotations passed.")


def defect(n):
    # Evaluate 2 X (D5(X)-X) at X = r + r^-1 by cyclic convolution.
    d = [0]*n
    for i,j in product((-1,1), repeat=2):
        d[(i+5*j)%n]+=2
        d[(i+j)%n]-=2
    return d


def transfer():
    zero, levels = [], {}
    for n in range(2,129):
        d = defect(n)
        if not any(d):
            zero.append(n)
            continue
        d2 = [sum(d[i]*d[(j-i)%n] for i in range(n)) for j in range(n)]
        i = next(i for i,x in enumerate(d) if x)
        if all(x*d[i]==y*d2[i] for x,y in zip(d2,d)):
            levels[n]=d2[i]//d[i]
    assert zero==[2,3,4,6] and levels=={8:-8,12:-12}
    assert defect(8)==[-4,0,0,0,4,0,0,0]
    # Verify the transfer difference on the archived two slot profiles.
    for x in range(11):
        C=x**4+4*x**2
        D=x**6+16*x**4+26*x*x
        E=x**9+20*x**7+92*x**5+94*x**3+8*x
        assert x*E-C*D==2*x*x*(x*x-1)*(x*x-4)
    print("Transfer for orders 2..128: zero on", zero, "one nonzero level at", levels)


def affine():
    for n in range(2,129):
        units=[i for i in range(n) if gcd(i,n)==1]
        maps=set()
        for c in units:
            eps=(1,-1) if n%5 else ((1,) if c%5 in (1,4) else (-1,))
            for e in eps:
                for h in range(n):
                    if n%2 or (-1)**h==e:
                        maps.add((e*c%n,e*h%n))
        assert len(maps)==n*len(units)//(2 if n%10==0 else 1)
        assert len({b for a,b in maps})==n
        if n%10==0:
            assert all((b%2==0)==(a%5 in (1,4)) for a,b in maps)
    print("Affine label constraints and transitivity for 2..128 passed.")


def resolvents():
    p=15031
    assert all(p%d for d in range(2,isqrt(p)+1))
    phi,u,v=1730,2261,806
    assert (phi*phi-phi-1)%p==0 and pow(u,5,p)==pow(v,3,p)==phi*phi%p
    def roots(t,n):
        omega=next(x for x in range(2,p) if pow(x,n,p)==1)
        z=[t*omega**j%p for j in range(n)]
        return [(a+pow(a,-1,p))%p for a in z]
    X,Y=roots(u,5),roots(v,3)
    assert all((x**5-5*x**3+5*x-3)%p==0 for x in X)
    assert all((y**3-3*y-3)%p==0 for y in Y)
    weights=[pow(5*x**4-15*x*x+5,-1,p) for x in X]
    def value(h):
        return 50*sum(w*Y[i] for w,i in zip(weights,h))%p
    def orbit(h):
        return {tuple((c*h[(a*i+b)%5]+d)%3 for i in range(5))
                for a,b,c,d in product(range(1,5),range(5),range(1,3),range(3))}
    op,adj=orbit((0,1,2,2,1)),orbit((0,1,1,2,2))
    assert (len(op),len(adj),len(op&adj))==(30,60,0)
    maps=set(product(range(3),repeat=5))
    assert op|adj=={h for h in maps if sorted(Counter(h).values())==[1,2,2]}
    values=Counter(value(h) for h in maps)
    assert values[0]==3 and len(values)==241

    def norm(z,marked):
        ans=1
        for x,y in product(X,Y):
            a=(-2*x**4+8*x*x+3*x-4)%p
            delta=(12-3*y*y)%p
            s=(z-3*a*y)**2%p
            f=((s+25*x*x*delta)**2-500*x**4*delta**2 if marked
               else s-5*a*a*delta)
            ans=ans*f%p
        return ans

    for marked,bank in enumerate((op,adj)):
        assert all(norm(value(h),marked)==0 for h in bank)
        assert len({value(h) for h in bank})==len(bank)
    print("At p=15031 all 240 nonconstant maps have distinct nonzero coefficients.")
    print("Both norm formulas give the exact 30 and 60 element root orbits modulo p.")


if __name__=='__main__':
    cycles()
    transfer()
    affine()
    resolvents()
