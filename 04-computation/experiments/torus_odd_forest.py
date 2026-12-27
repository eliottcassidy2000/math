"""Replay every affine certificate on its own rooted tournament."""
from functools import lru_cache
from pathlib import Path
from math import isqrt


def check(v):
    if not v:
        raise ArithmeticError("Failed certificate")


def rows(w):
    n = (1 + isqrt(1 + 8 * len(w))) // 2
    check(len(w) == n*(n-1)//2 and n <= 9 and set(w) <= set("01"))
    R = [0]*n
    it = iter(w)
    for a in range(n):
        for b in range(a+1, n):
            i,j = (a,b) if next(it) == '1' else (b,a)
            R[i] |= 1 << j
    return R


def count(R, omit=0):
    @lru_cache(None)
    def paths(left, mask):
        if not left:
            return 1
        m = left & mask
        n = 0
        while m:
            bit = m & -m
            n += paths(left ^ bit, R[bit.bit_length()-1])
            m -= bit
        return n
    return paths(((1 << len(R))-1)^omit, -1)


def profile(w, i):
    R = rows(w)
    check(0 <= i < len(R))
    F = [r | (1<<i if j != i else 0) for j,r in enumerate(R)]
    return count(R), count(R, 1<<i), count(F)


def P(t):
    a = [j for j in range(t.bit_length()) if t >> j & 1]
    return sum((1 << (j-i-1)) + (j-i==1) for j in a for i in a if i<j)


def expand(w,i,t):
    R = rows(w)
    for bit in "0"+bin(t)[:1:-1]:
        for j in range(len(R)):
            if bit == '0' or j != i:
                R[j] |= 1<<len(R)
        R.append((1<<i) if bit=='1' else 0)
    return count(R)


D = {}
for row in Path(__file__).with_suffix(".txt").read_text().splitlines():
    s,b,w,i,t,z = row.split()
    s,b,i,t,z = map(int,(s,b,i,t,z))
    h,g,u = profile(w,i)
    check(t>0 and t%2 and s>0 and s%2 and u*t == s<<z and h-g*P(t)==b)
    check((s,b) not in D)
    D[s,b] = z
    if (s,b) in [(7,7),(63,-79),(441,553),(105,199),(735,1393)]:
        check(expand(w,i,t)==(s<<(1+z))+b)
    if (s,b)==(7,7):
        print("Fermat core (h,g,u)",h,g,u)
print("Certificates",len(D))
for s,l,r,top in [(63,-79,79,10),(105,1,199,8)]:
    z = max(D[k*s,k*b] for k in (1,7) for b in range(l,r+1,2))
    print("Slope, signed offsets and first exponent",s,l,r,z+1)
    check(z<top)
small = [(3,3,11),(2,15,3),(5,3,23),(1,99,33),(6,5,135),
         (5,21,231),(8,5,519),(10,3,519),(11,3,1031),(12,3,2055)]
for m,(r,s,b) in enumerate(small,2):
    check(r>D[s,b] and (s<<r)+b==7*((1<<m)+1))
check(D[7,7]==11)
check(D[21,11]<11)
for s,b in [(63,17),(63,9),(63,5),(63,3)]:
    check(D[s,b]==0)
for j in range(1,5):
    for b in (3,5):
        check(D[63*3**j,b] < 16-5-2*j)
check(count([90,16,115,54,64,19,42])==49)
check(count(rows("111101111011010111111"))==67)
finite = {(s<<r)+b for (s,b),z in D.items() for r in range(z+1,16)}
finite.add(67)
for b in range(1,22,2):
    for m in range(1,D[7,b]+1):
        y = (7<<m)+b
        check(y==21 or y in finite)
print("All checks passed")
