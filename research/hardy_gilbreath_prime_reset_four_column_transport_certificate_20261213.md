# A literal prime reset that travels four columns left

The [cap-32 span-78 packet](https://github.com/eliottcassidy2000/math/commit/1f14e05ad1058bea424d060689e4cf0ffd379481) starting at prime 11,649,731 meets the next criterion after admissibility: it supplies a sustained binary window and drives a hot strip of four adjacent columns into that window. This is a finite local certificate, not transport to the fixed first-prime wall.

Let x_0 be the absolute-difference column of the half-gap *immediately before* the reset packet; x_1 through x_4 lie consecutively to its left. Time 0 is the prime half-gap row. The five raw reset gaps are (32,16,8,4,18), whose own left-edge driver is (16,8,4,2,1). The preceding half-gap is 9. Rows at times 5 through 10, ordered from the reset boundary leftward, are:
```
5   0 1 1 5 4
6   1 1 0 4 1
7   0 0 1 4 3
8   0 0 1 3 1
9   1 0 1 2 2
10  0 1 1 1 0
```
So the two hot columns first both cool at time 10. The calculation uses only consecutive primes from 11,649,629 through 11,649,853 for the displayed rows. The same five columns stay binary through time 2048, a direct finite check using consecutive primes through 11,683,129. The boundary has 1,025 ones in rows 5 through 2048 inclusive. It supplies the 37th one at time 80, so the uniform [submask transport budget](https://github.com/eliottcassidy2000/math/commit/e5e732db07d57a93bf7cbc533ef6d8a76995f12a) independently guarantees cooling by time 81, without relying on the fast cooling for this particular initial vector.

**Small span does not optimize persistence.** The cap-32 examples starting at 148,091, 2,709,611, and 3,583,871 have binary windows of just 2, 1, and 7 ticks from the reset, respectively. Their first nonbinary boundary states are 2, 9, and 2. In particular, the two tied smallest wheel-admissible third-span shapes give observed windows of 7 and at least 2,044 rows. Geometry and wheel admissibility constrain the packet, but do not score its continuation.

**Independent trial-division replay** (the previous witness searches used sieving). Each odd integer is tested, so the half-gaps really are consecutive.
```python
from math import isqrt

def prime(n):
    return n == 2 or (n > 2 and n % 2 and
                     all(n % d for d in range(3, isqrt(n)+1, 2)))

def triangle(start, horizon):
    p = [start]
    while len(p) < 6:
        q = p[0]-2
        while not prime(q): q -= 2
        p.insert(0,q)
    while len(p) < horizon+6:
        q = p[-1]+2
        while not prime(q): q += 2
        p.append(q)
    row = [(b-a)//2 for a,b in zip(p,p[1:])]
    trace = []
    for _ in range(horizon+1):
        trace.append(row[:5][::-1])
        row = [abs(a-b) for a,b in zip(row,row[1:])]
    return p,trace

p, a = triangle(11649731,2048)
assert p[0] == 11649629 and p[15] == 11649853 and p[-1] == 11683129
assert a[5:11] == [[0,1,1,5,4],[1,1,0,4,1],[0,0,1,4,3],
                   [0,0,1,3,1],[1,0,1,2,2],[0,1,1,1,0]]
assert all(row[0] <= 1 for row in a[5:])
assert all(max(row) <= 1 for row in a[10:])
assert sum(row[0] for row in a[5:]) == 1025
assert sum(row[0] for row in a[5:80]) == 36 and a[80][0] == 1
for start, delay, bad in [(148091,2,2),(2709611,1,9),(3583871,7,2)]:
    _, a = triangle(start,5+delay)
    assert all(row[0] <= 1 for row in a[5:-1]) and a[-1][0] == bad
```
