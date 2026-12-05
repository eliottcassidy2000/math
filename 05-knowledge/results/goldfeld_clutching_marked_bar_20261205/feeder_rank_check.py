"""Exact square-class test and Arb enclosures on the fixed integer-feeder rail."""
from math import ceil,exp
from cypari import pari
from flint import arb,acb,acb_poly,ctx
ctx.prec=96
def model(d):return pari.ellinit([0,-d,0,-4*d*d,4*d**3])
def sqbit(n):
    a={-1} if n<0 else set()
    n=abs(n);p=2
    while p*p<=n:
        while n%p==0:n//=p;a.symmetric_difference_update({p})
        p+=1
    if n>1:a.add(n)
    return a
def independent(d,P):
    r=(d,2*d,-2*d)
    def v(x):
        ans=set()
        for i,a in enumerate(r[:2]):
            q=x-a if x!=a else __import__('math').prod(a-b for b in r if a!=b)
            ans|={(i,p) for p in sqbit(q)}
        return ans
    for x,y in P:assert y*y==__import__('math').prod(x-a for a in r)
    R=[v(x) for x in r[:2]]+[v(x) for x,_ in P]
    import itertools
    sums=set()
    for u in itertools.product((0,1),repeat=len(R)):
        a=set()
        for z,b in zip(u,R):
            if z:a^=b
        sums.add(frozenset(a))
    assert len(sums)==2**len(R)
    return R
def cert1():
    E=model(21);N=int(E.ellglobalred()[0]);assert N==3528 and int(E.ellrootno())==-1
    a=list(map(int,E.ellan(400)));c=2*arb.pi()/arb(N).sqrt()
    z=2*sum(arb(v)/n*(c*n).expint(1) for n,v in enumerate(a,1))
    tail=4/c*(-c*401).exp()/(1-(-c).exp())
    assert z.lower()>tail.upper()
    print("d=21 L'(1)",z,"maximum omitted",tail,flush=True)
def cert3():
    E=model(910);N=int(E.ellglobalred()[0]);assert N==39748800 and int(E.ellrootno())==-1
    # L' is zero by the independent Kummer classes and Gross–Zagier–Kolyvagin.
    c=2*arb.pi()/arb(N).sqrt();coeff=list(map(int,E.ellan(41000)))
    def tail(x,m):
        z=c*m
        return 4*(x**3+3*x*x/z+6*x/(z*z)+6/(z**3))*(-z*x).exp()/(1-(-c*x).exp())
    z=arb(0);err=arb(0)
    for j in range(24):
        l,r=arb(j)/2,arb(j+1)/2
        m=ceil(40000*exp(-j/2))
        # A_n exact, acb integral rigorous. Numerical m only selects a cutoff;
        # the bound uses the integer actually chosen, not the approximation.
        poly=acb_poly([0]+coeff[:m])
        def fun(u,an):
            x=u.exp()
            return poly((-c*x).exp())*u**3*x
        I=acb.integral(fun,l,r,abs_tol=arb("0.00000001"),rel_tol=arb("0.00000001"),eval_limit=15000)
        assert I.real.is_finite() and I.imag.contains(0)
        z+=2*c*I.real
        err+=tail(l.exp(),m+1)
    err+=tail(arb(12).exp(),1)
    assert z.lower()>err.upper()
    print("d=910 L'''(1)",z,"maximum omitted",err,flush=True)
if __name__=='__main__':
    P=[(3276,132496),(-780,67600),(5980,405600)]
    print([sorted(a) for a in independent(910,P)],flush=True)
    cert1()
    if '--third' in __import__('sys').argv:cert3()
