import sympy as S
t,U,V,a,b=S.symbols("t U V a b")
D=t**8-S.Rational(14,9)*t**4+1
assert S.gcd(D,S.diff(D,t),t)==1 and S.degree(D,t)==8
for sign in (-1,1):
    u=t+sign/t
    assert S.cancel(u**4-sign*4*u*u+S.Rational(4,9)-D/t**4)==0
    assert S.cancel(S.diff(u,t)*t*t-(t*t-sign))==0
    x=U+S.Rational(sign*4,3)
    assert S.expand((x-sign*4)*(x*x-S.Rational(16,9))-(U**3-S.Rational(64,9)*U))==0
assert S.cancel((t*t)**4-S.Rational(14,9)*t**4+1-D)==0
# Quartic to cubic: X=(v+a)/u^2, v = X*u^2-a.
x=2*a*V
expr=(2*a*U*(V*V-1))**2-(x+b)*(x*x-(2*a)**2)
q=S.cancel(((V*U**2-a)**2-(U**4+b*U**2+a*a))/U**2)
assert S.cancel(expr-4*a*a*(V*V-1)*q)==0

p=11
half=(p-1)//2
def trace(f):
    return -sum((z if z!=p-1 else -1) for x in range(p) for z in [pow(f(x)%p,half,p)])
a0=14*pow(9,-1,p)%p
a1=8*pow(3,-1,p)%p
assert len({a0,2,p-2})==len({0,a1,-a1%p})==3
assert (trace(lambda x:(x-a0)*(x*x-4)),trace(lambda x:x*(x*x-a1*a1)))==(-4,0)
print("Genus-three polynomial, three quotient equations and differential directions checked symbolically.")
print("Good prime 11 distinguishes remaining elliptic quotient: traces -4 and 0.")
