# First balance at ten slots on eleven sign axes

The [eight-slot construction](https://github.com/eliottcassidy2000/math/blob/fe14cbb24261f157e7a9a190be92a2796a32229f/research/riemann-pollock-eight-slot-ten-axis-sharp.md) uses ten axes.
For ten slots the dimension is now bracketed by **10–11**. The lower bound
is the same Boolean threshold cutoff; this note gives the upper and an
exact certificate. It does not exclude a ten-axis construction.

Use these eleven rows; the ten columns are named labels.
```
+++++-----
+++----++-
++-+---+-+
+---++--++
+--+--++-+
++---+-++-
+-+-++-+--
+-++-+--+-
+---+-+++-
++--+++---
+++---+--+
```
The first nine rows with the last column removed have determinant -1024.
The last two coordinates on the image are obtained by dotting the
first nine with [7,-1,-10,2,8,8,-1,-5,-4]/4 and
[3,3,-6,2,6,2,-1,-3,-4]/2, respectively. Among the 256 sign
prefixes whose first entry is positive, only the following ten pass both
tests that the last coordinates have absolute value one:
```
+++--+---
+-+-+-+--
+--+---+-
+-+-+--+-
++----++-
++++-+++-
+++-+---+
+--+--+-+
++---++++
+++++++++
```
These are the normalized named columns. Every row has zero sum. A linear
functional annihilating their span and nonzero on every off-span cube
vertex selects the positive side off the span; on the span select only
the ten columns, not their negatives. Any exact balance uses only these
columns, and the one-dimensional kernel forces equal multiplicities.
The spectrum is exactly multiples of ten, with a single multiset at each.
Large enough distinct prime characteristics make this exact through any
fixed slot budget for a single marked magnitude in each factor.

The gcd of all 9-by-9 minors on deleting the last column is 256. Every
row lies in 2A+Zs for A the integer sum-zero lattice and s the first
row, so the row lattice is exactly 2A+Zs (same index 2^8). The binary
quotient therefore retains all eight bits, even though the convenient
first-nine coordinate chart alone has index 1024.

```python
from itertools import product, combinations
from math import gcd
M=[[1,1,1,1,1,-1,-1,-1,-1,-1],[1,1,1,-1,-1,-1,-1,1,1,-1],[1,1,-1,1,-1,-1,-1,1,-1,1],[1,-1,-1,-1,1,1,-1,-1,1,1],[1,-1,-1,1,-1,-1,1,1,-1,1],[1,1,-1,-1,-1,1,-1,1,1,-1],[1,-1,1,-1,1,1,-1,1,-1,-1],[1,-1,1,1,-1,1,-1,-1,1,-1],[1,-1,-1,-1,1,-1,1,1,1,-1],[1,1,-1,-1,1,1,1,-1,-1,-1],[1,1,1,-1,-1,-1,1,-1,-1,1]]
forms=[[4,[7,-1,-10,2,8,8,-1,-5,-4]],[2,[3,3,-6,2,6,2,-1,-3,-4]]]
for j,(den,c) in enumerate(forms):
    assert [sum(c[i]*M[i][k] for i in range(9)) for k in range(10)] == [den*x for x in M[9+j]]
named={tuple(M[0][k]*M[i][k] for i in range(9)) for k in range(10)}
ok={(1,)+v for v in product((-1,1),repeat=8)
    if all(abs(sum(a*b for a,b in zip(c,(1,)+v)))==d for d,c in forms)}
assert len(ok)==10 and ok==named
def det(A):
    if not A: return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,x in enumerate(A[0]) if x)
assert det([r[:9] for r in M[:9]])==-1024
idx=0
for I in combinations(range(11),9):
    idx=gcd(idx,det([M[i][:9] for i in I]))
assert idx==256
```
