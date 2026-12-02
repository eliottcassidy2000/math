from fractions import Fraction
from math import isqrt
def row(d):
    t=isqrt(4*d-3)
    assert t*t==4*d-3
    f=Fraction(d*d,2)+Fraction(d*(d-2),2*t)
    return t,f,d*d-f
assert row(13)==(7,Fraction(663,7),Fraction(520,7))
assert row(21)==(9,Fraction(728,3),Fraction(595,3))
assert row(57)==(15,1729,1520)

def heptagons(d):
    t,f,g=row(d)
    def U(x):
        a,b=2,x
        for _ in range(6):
            a,b=b,x*b-(d-1)*a
        return b
    return (U(d)+f*U((t-1)//2)+g*U(-(t+1)//2))/14
assert heptagons(13)==Fraction(17503200,7)
assert heptagons(21)==90698400
assert heptagons(57)==123243120000
assert [q for q in range(1,57) if 56%q==0 and (q-1)%5==0]==[1,56]
