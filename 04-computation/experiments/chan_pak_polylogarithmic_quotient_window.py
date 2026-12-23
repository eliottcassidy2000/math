"""Integer and rational controls for the thin window of actual one-arc pairs."""
from fractions import Fraction
from math import factorial, isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("failed window control")


def chebyshev():
    previous, current = [1], [-1,2]
    for j in range(41):
        if j==0:
            observed=previous
        elif j==1:
            observed=current
        else:
            observed=[0]*(len(current)+1)
            for i,c in enumerate(current):
                observed[i] -= 2*c
                observed[i+1] += 4*c
            for i,c in enumerate(previous):
                observed[i] -= c
            previous,current=current,observed
        c=Fraction((-1)**j)
        for r,d in enumerate(observed):
            check(c==d and abs(c)*factorial(2*r)<=4**r*j**(2*r))
            c *= Fraction(2*(r*r-j*j),(r+1)*(2*r+1))
        check(c==0)
    # Equal sums of powers through the fourth moment, but not the fifth.
    signs=[(-1)**i.bit_count() for i in range(32)]
    moments=[sum(x*i**r for i,x in enumerate(signs)) for r in range(6)]
    check(moments[:5]==[0]*5 and moments[-1]!=0)
    print("Chebyshev polynomials through degree 40, signed moments",moments)


def cost(n):
    p=f=0
    for bit in bin(n)[2:]:
        if bit=='0':
            f+=p+(p&1)
        p=2*p+int(bit)
    return f


def lower(m,a):
    b=m-a
    check(m%2 and 0<a<m)
    return 140+1280*a*b+287*a+353*b+29*(cost(a)+cost(b))


def proxy(m,a):
    # Twice Q on the sum line b=m-a.
    return 280+2560*a*(m-a)+603*a+735*(m-a)


def disc(m,target):
    return (2560*m-132)**2-10240*(target-280-735*m)


def root(m,target):
    # Floor of the smaller root by upper rounding of the radical.
    d=disc(m,target)
    s=isqrt(d)
    a=(2560*m-132-s-(s*s<d))//5120
    check(proxy(m,a)<=target<proxy(m,a+1))
    return a


def site(N,q,D):
    m=(isqrt(N//320)//D)*D-1
    if q==29:
        m+=D*((N-111-353*m)*pow(353*D,-1,29)%29)
    while disc(m,2*N)<0:
        m+=q*D
    check(m%D==D-1 and (111+353*m-N)%q==0)
    check(disc(m-q*D,2*N)<0<=disc(m,2*N))
    for j in range(32,257):
        v=m+q*D*j
        a=root(v,2*N)
        if D//16<=a%D<15*D//16:
            return j,v,a
    raise ArithmeticError("no well-separated root in test range")


def cell(m,start,K):
    P=1<<K
    check(start%P==0 and m%P==P-1)
    u,w=start//P,(m-start)//P
    f=cost(u)+cost(w)
    for v in range(P):
        x=start+v
        y=m-x
        rev=int(format(v,'0%db'%K)[::-1],2)
        sums=f+u*(P-1-rev)+w*rev+cost(v)+cost(P-1-v)
        sums+=(w if v>=P//2 else u)&1
        h=140+1280*x*y+287*x+353*y+29*sums
        yield x,h


def test(bits,q,K=11):
    N=(1<<bits)+23
    D=1<<(bits//10)
    P=1<<K
    j,m,a=site(N,q,D)
    edge=a-a%D
    # The two ends straddle N and the proxy error bound holds exactly.
    points=(edge,a,edge+D-1)
    errors=[2*lower(m,x)-proxy(m,x) for x in points]
    for x,e in zip(points,errors):
        check(abs(e)*D<=29*(m+2*D*D+abs(m-2*x)*D))
    check(lower(m,edge)+4<N<lower(m,edge+D-1)-4)
    # The analytical residual oscillation is smaller than one step / 32.
    osc=29*(m-2*edge+2*D+1)
    step=proxy(m,edge+D)-proxy(m,edge+D-1)
    check(32*2*osc<step and max(errors)-min(errors)<=2*osc)
    frozen=root(m,2*N-errors[0])
    check(edge+4*P<frozen<edge+D-4*P)
    check(lower(m,frozen-1)+2<N<lower(m,frozen+2))
    target=2*N-errors[0]
    # Evaluate twice Q at the half-integer via its two neighbors.
    nearest=frozen+(proxy(m,frozen)+proxy(m,frozen+1)+1280<=2*target)
    check(lower(m,nearest-1)<N<lower(m,nearest+1))
    exact=lower(m,nearest)==N
    # Positive control on this very block at a known integer hit.
    planted=frozen+3*P
    marked=2*lower(m,planted)-errors[0]
    b=root(m,marked)
    check(b+(proxy(m,b)+proxy(m,b+1)+1280<=2*marked)==planted)
    mods=[q,16*q,3*16*q]
    values=[]
    for sgn,start in [(-1,(frozen//P-1)*P),(1,(frozen//P+2)*P)]:
        candidates=list(cell(m,start,K))
        check(edge<=start<start+P<=edge+D)
        check(all(0<h1-h0<=2*step for (_,h0),(_,h1)
                  in zip(candidates,candidates[1:])))
        for x,h in (candidates[0],candidates[-1]):
            check(h==lower(m,x))
        if q==29:
            check(all(((h-N)%29==0)==(x*(x+2-m)%29==0) for x,h in candidates))
        for M in mods:
            contacts=[(x,h) for x,h in candidates if (h-N)%M==0]
            check(bool(contacts))
            x,h=contacts[-1 if sgn<0 else 0]
            check(h==lower(m,x) and h%2==1)
            check(h+2<N if sgn<0 else N<h)
            quotient,remainder=divmod(h-N,M)
            check(not remainder and sgn*quotient>0)
            check(h//M-N//M==quotient and N+M*quotient==h)
            values.append(abs(quotient).bit_length())
    print("exponent",bits,"q",q,"j",j,"hit",exact,"quotient bits",values)


if __name__=='__main__':
    chebyshev()
    for b in (256,1024,4096):
        for q in (1,29):
            test(b,q)
