# Verify an orthogonal basis for the good quaternion certificate.
from math import gcd
from itertools import product
r=(19,34,61,81)
abc=(19,23,27)
assert sum(x*x for x in r)==19*23*27
assert gcd(*(2*x for x in r),sum(r))==1
def dot(a,b):return sum(x*y for x,y in zip(a,b))
A,B,C=[[v for v in product(range(-10,11),repeat=4)
       if sum(x*x for x in v)==4*n and all((x-v[0])%2==0 for x in v) and dot(v,r)==0] for n in abc]
a,b,c=next((a,b,c) for a in A for b in B if dot(a,b)==0 for c in C if dot(a,c)==dot(b,c)==0)
print(r,a,b,c)