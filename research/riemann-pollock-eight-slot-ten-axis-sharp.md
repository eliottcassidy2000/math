# Exactly ten axes for an eight-slot first balance in the one-magnitude sign cube

The [cubic single-swap construction](https://github.com/eliottcassidy2000/math/blob/0928d567e712174fb458e1e7becdfecb64b82df4/research/pollock-first-sign-balance-cubic-swap-compression.md)
gave 13 axes. The [threshold lower bound](https://github.com/eliottcassidy2000/math/blob/d17fbc5a5354d0a262a5f03d6f86db71452c1cbd/research/pollock-unit-sign-cube-threshold-dictionary-sharp-ten-factor-break.md)
gives ten as soon as a four-safe half-bank has any balance. Here is a ten-axis
half-bank with no six-slot balance either and with exactly one first
eight-slot multiset. This closes the dimension gap in this model.

The ten rows of the sign matrix M are below; the eight columns are the
distinguished labels.
```
++++----
+++-+---
+---++-+
+-++---+
+--+++--
+++--+--
++----++
+-+--++-
+-+-+-+-
++-+--+-
```

All rows sum to zero. With the last column removed, the first seven rows
have determinant 64, so ker(M) is exactly the constants. To see that
W=im(M) contains no cube vertices other than the eight columns and
their negatives, normalize a candidate's first sign positive. Its first
seven coordinates (y0,...,y6) determine it, and the last three are
```
[-4,1,-3,2,2,2,1]
[-4,2,-3,2,2,1,1]
[0,0,-1,0,1,0,1]
```
dot (y0,...,y6), respectively. These identities are exact as identities
on the rows of M, and can be verified by component-wise multiplication.
In the 64 cases y0=1, y1,...,y6 in {-1,1}, the only triples of checks
all having absolute value one give the following prefixes:
```
1 -1 -1 1 1 -1 -1
1 1 -1 1 -1 1 -1
1 1 -1 -1 1 1 -1
1 1 1 1 1 1 -1
1 1 -1 1 -1 -1 1
1 1 -1 -1 -1 1 1
1 -1 -1 1 -1 1 1
1 1 1 1 1 1 1
```
These are exactly the normalized column prefixes. Hence W has exactly
16 cube vertices. Choose a linear functional annihilating W and nonzero
on every other cube vertex (avoid a finite union of proper hyperplanes in
the annihilator). Keep all its strictly positive vertices, and within W
keep the eight named columns, not their negatives. This gives a half-bank.
Every zero-sum multiset uses only these columns, since otherwise its
functional value would be positive. The kernel computation forces equal
multiplicities. Thus the nonempty balance lengths are exactly the positive
multiples of eight, each with a unique multiset. There is no analogous claim
on unmarked residues, or on supplying positive integers of bounded height.
For distinct prime characteristics greater than a chosen slot budget H,
interpreting each coordinate as one chosen nonzero magnitude makes the
same spectrum exact for the local first-and-third moments through H.

The ten-factor lower bound follows from the hemisphere Boolean
dictionary and the published at-most-eight-variable classification
summarized by [Freixas–Freixas–Kurz](https://epub.uni-bayreuth.de/id/eprint/2766/1/Characterization_Threshold_Functions.pdf):
on at most nine sign axes a four-safe half-bank has an affine threshold
hemisphere chart, hence is strictly linearly separated and has no balance
of any positive length.

The whole elementary two-torsion quotient is preserved. In
A={integer 8-vectors of sum zero}, coordinates given by deleting the last
entry identify A with Z^7. The rows belong to 2A+Zs for s the first row
and the first seven already generate a lattice of index 64. Since
[A:2A+Zs]=2^6, equality follows. Thus the quotient is exactly C2^6. Some
of the new rows use two swaps relative to s, so the connected single-swap
lower bound is unaffected.

Exact replay of the cube test:
```python
from itertools import product
M=[[1,1,1,1,-1,-1,-1,-1],[1,1,1,-1,1,-1,-1,-1],[1,-1,-1,-1,1,1,-1,1],[1,-1,1,1,-1,-1,-1,1],[1,-1,-1,1,1,1,-1,-1],[1,1,1,-1,-1,1,-1,-1],[1,1,-1,-1,-1,-1,1,1],[1,-1,1,-1,-1,1,1,-1],[1,-1,1,-1,1,-1,1,-1],[1,1,-1,1,-1,-1,1,-1]]
C=[[-4,1,-3,2,2,2,1],[-4,2,-3,2,2,1,1],[0,0,-1,0,1,0,1]]
for j,c in enumerate(C):
    assert [sum(c[i]*M[i][k] for i in range(7)) for k in range(8)] == M[7+j]
named={tuple(M[0][k]*M[i][k] for i in range(7)) for k in range(8)}
ok={(1,)+v for v in product((-1,1),repeat=6)
    if all(abs(sum(a*b for a,b in zip(c,(1,)+v)))==1 for c in C)}
assert len(ok)==8 and ok==named
def det(A):
    if not A: return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,x in enumerate(A[0]) if x)
assert det([r[:7] for r in M[:7]])==64
```
