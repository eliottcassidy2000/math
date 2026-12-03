
# Explicit orthogonal lattice-basis witnesses, in doubled Hurwitz coordinates.
from math import gcd
from itertools import product
cfg=[
 ((57,77,97),[(50,192,385,488),(52,192,386,487),(100,342,385,388),(194,197,342,482)]),
 ((69,77,109),[(30,82,278,703),(30,256,365,616),(109,128,414,616),(218,289,414,526)])
]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def vectors(r,n):
    t=int((4*n)**.5)
    out=[]
    for a,b,c in product(range(-t,t+1),repeat=3):
        q=-(r[0]*a+r[1]*b+r[2]*c)
        if q%r[3]:continue
        d=q//r[3]
        if (a-b)%2==0 and (a-c)%2==0 and (a-d)%2==0 and a*a+b*b+c*c+d*d==4*n:
            out.append((a,b,c,d))
    return out
for abc, reps in cfg:
 for r in reps:
    assert dot(r,r)==abc[0]*abc[1]*abc[2]
    assert gcd(*(2*x for x in r),sum(r))==1
    A,B,C=[vectors(r,n) for n in abc]
    a,b,c=next((a,b,c) for a in A for b in B if dot(a,b)==0 for c in C if dot(a,c)==dot(b,c)==0)
    print(r, a,b,c)
