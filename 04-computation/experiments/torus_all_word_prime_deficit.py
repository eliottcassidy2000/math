"""Check finite inputs of research/torus-all-word-prime-deficit.md."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

from torus_return_heights import BINARY, TERNARY, SWAPS, loop, check
from torus_return_digits import TRIPLES
from torus_free_binary_starts import P, counts

words = sorted({word for row in BINARY + TERNARY + [SWAPS] + TRIPLES for word in row})
letters = [loop(w) for w in words]
scales = sorted(m for s,b,m in letters)
check(len(letters)==16 and min(scales)==78)
print('Scales',scales)
s1 = sum(F(1,m) for m in scales)
s2 = sum(F(1,isqrt(m)) for m in scales)
check(s1 < F(25328,10**6) and s2 < F(277,1000))
print('Reciprocal sum below 0.025328, inverse square-root sum below 0.277')

# The initial logarithm uses the alternating expansion through degree five.
u = F(333,2740)
main = sum((-1)**(j+1)*u**j/j for j in range(1,6))/333
extra = s1/(1-s1)/2500
check(160*(main + extra) < F(568,10000))
Q = 78*82**2*219922**2
check(Q==25366448111847648 and F(160*30,2500*Q)/(1-s1)**2 < F(8,10**17))
check(160*extra < F(167,100000))
print('Density below 0.0568 including empty, below 0.00167 for nonempty')
check(abs(333*8802 - 954*3073)==576)
check(2616*78 - 6664 >= 2500*78 and 2586*78 - 6583 >= 2500*78)
for length in range(3):
    for idx in product(range(len(words)),repeat=length):
        s,b,m = 1,0,1
        for i in idx:
            e,c,q = letters[i]
            s,b,m = e*s,e*b+c*m,q*m
        if idx:
            check(loop(''.join(words[i] for i in idx))==(s,b,m))
            check(2*m-3 <= 6*b <= 3*m+3)
        h,t = 333*s+954*b,2740*s+7848*b
        check(h>0 and gcd(h,t)==1 and t>=2500*m)
        for sign in (-1,1):
            k = s*2702+b*7758+sign
            check(k>=2500*m and k>h)
            for x in range(100):
                C,D = counts(x)
                H = k+(h+t)*x-h*(P(x)+(x&1))
                check(H==s*C+b*D+sign)
                check((H-1)//2==(k-1)//2+(1703*s+4878*b)*x-h*(P(2*x+1)//2))
print('273 words through length two, both endpoints, x < 100')

# All three targets have linear witnesses but miss both actual endpoints.
from torus_eleven_wedge import prime
for a,p,pts in (
    (383,742559,[(262,229,180),(1723,1011,1606)]),
    (479,831647,[(295,264,279),(1954,1256,1243)]),
    (863,596159,[(211,188,189),(1366,724,966)]),
):
    check(prime(p) and p%864==a)
    check(7*p < 2500*scales[0]**2)
    for target,(x,y,v) in zip((p,7*p),pts):
        check(2701+3406*x-666*y==target and x<2*y<2*x)
        check(P(2*x+1)//2==v and v!=y)
        for s,b,m in [(1,0,1)]+letters:
            if 2500*m > target:
                continue
            for z in range(target//(2500*m)+1):
                C,D = counts(z)
                check(abs(s*C+b*D-target)!=1)
    print('Class, missed p, 7p and strip witnesses (x,y,actual y)',a,p,7*p,pts)

check(counts(301)[0]-1==857411 and counts(1996)[0]-1==7*857411)
