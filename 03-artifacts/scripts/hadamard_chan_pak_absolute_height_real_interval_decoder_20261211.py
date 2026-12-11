"""Exact interval decoder for P1+P2, the unsigned switch's real read."""
from fractions import Fraction as F
q=F(3,4)
s=F(1,2)
def bound(w, tail):
    """Probability P1+P2 for prefix w and constant tail."""
    d=len(w)
    A=[i for i,v in enumerate(w) if v]
    linear=sum((q**i/4 for i in A),F(0))
    quad=sum((s**i*q**(j-i)/6 for i in A for j in A if i<j),F(0))
    if tail:
        linear+=q**d/(4*(1-q))
        quad+=sum((s**i*q**(d-i)/(6*(1-q)) for i in A),F(0))
        quad+=s**d*q/(6*(1-s)*(1-q))
    return linear+quad

def choose(t,d):
    assert 0<=t<=2
    w=[]
    for i in range(d):
        low=w+[0]
        if t<=bound(low,True):
            w=low
        else:
            w=w+[1]
        assert bound(w,False)<=t<=bound(w,True)
    assert t-bound(w,False)<=3*q**d
    return w

for d in range(1,25):
    for j in range(65):
        choose(F(j,32),d)
print('1560 exact target-depth decodes')
