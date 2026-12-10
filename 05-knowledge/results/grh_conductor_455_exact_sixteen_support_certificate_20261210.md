# Conductor 455 needs exactly sixteen residues

This closes the [455 star example](https://github.com/eliottcassidy2000/math/commit/0c5f73f92d1d2d08da2f088e676e3876799f1630) for probes required to keep every nonzero nonnegative integer combination of primitive-character multipliers. That example excludes support 12; the [support gaps](https://github.com/eliottcassidy2000/math/commit/0d32ea22f5c03954b44aac34348859788906fed0) rule out 13. The finite certificate below excludes 14 and 15; a simple sixteen-tap tensor works. This is a statement about a robust zero-readout certificate, not actual common-zero multiplicities or a proof of GRH.

Use additive coordinates on final kernels of orders \((12;4,6)\), the center and leaves of the two-edge conflict star. If \(\operatorname{tr}\) is the normalized trace on \(\mathbb Q(\zeta_{12})\), a rational exact-conductor probe works iff every primitive multiplier has trace of the same strict sign. Indeed the Galois orbit sum of a multiplier is a positive integer multiple of its trace, and every conjugate still comes from a primitive character. A zero trace yields an exact orbit cancellation. If two traces have opposite signs, positive integer multiples of their rational orbit sums cancel. Conversely a common strict sign proves all nonnegative combinations nonzero. In these coordinates every nontrivial restriction on each axis is allowed independently.

## Candidate shapes below sixteen

Every axis has at most three nonzero slices below sixteen (each slice needs at least four entries). If an axis has two slices, those are negatives; support 14 reduces to a seven-entry \(3\times3\) table, while odd support 15 cannot have any two-slice axis. A seven-entry table with zero margins has each of its axes of degree profile \((3,2,2)\). Its full row and column meet in the common corner of two alternating rectangles: removing that row and column leaves a matching of two nonzero entries. Thus the three-axis array is a linear combination of those rectangles times the untouched two-tap axis.

If every axis is enlarged, some fixed-axis slice profile must be \((4,4,6)\) at size 14 or \((4,4,7)\) at size 15. The first two slices are minimal rectangles and the third is minus their sum. To have six entries, the two rectangles either overlap on two sites with no cancellation (they then have a common two-tap factor, contrary to all axes enlarged), or meet at one site and cancel there. To have seven entries, they meet at one site and do not cancel. Hence the full array is a sum of two alternating three-cubes meeting at a single corner, canceled at size 14 and noncanceled at size 15.

The [identity-slice rule](https://github.com/eliottcassidy2000/math/commit/0d32ea22f5c03954b44aac34348859788906fed0) makes the enumeration small. Deleting either leaf axis leaves a conflict; if that axis is enlarged, its identity label must be the common corner label, since each alternative end slice is a minimum cube and cannot protect the remaining conflict. The center's identity can be at any of its three labels. If an axis is untouched then it contains the identity (otherwise the identity coefficient of the full array is zero), and its nonzero displacement is a generator (otherwise some primitive multiplier is zero). Renormalize it to 1 by an axis automorphism. These reductions apply to arbitrary integer weights and placements, not only a symmetric template.

## Reproducible exact trace check

In the code below the trace is multiplied by 4. For two basis tubes with trace vectors \(u,v\), the existence of an admissible linear combination with both coefficients nonzero is tested by rescaling the first coefficient to \(\pm1\), and intersecting the strict rational bounds on the second. Checking the open interval even without excluding the finitely many disallowed second weights is safe for a lower bound.

~~~python
from functools import lru_cache
from fractions import Fraction
from itertools import product, permutations

m = (12, 4, 6)
tau4 = (4,0,2,0,-2,0,-4,0,-2,0,2,0)
roots = list(product(range(1,12), range(1,4), range(1,6)))

@lru_cache(None)
def trace(P):
    return tuple(sum((-1)**sum(bits) * tau4[
          sum(P[i][bits[i]]*(12//m[i])*z[i] for i in range(3)) % 12]
          for bits in product((0,1),repeat=3)) for z in roots)

def works(A,B):
    u,v = trace(A),trace(B)
    for s in (-1,1):
        if any(y == 0 and s*x <= 0 for x,y in zip(u,v)):
            continue
        lo = max((Fraction(-s*x,y) for x,y in zip(u,v) if y>0), default=None)
        hi = min((Fraction(-s*x,y) for x,y in zip(u,v) if y<0), default=None)
        if lo is None or hi is None or lo<hi:
            return True
    return False

def labels(axis):
    for t in permutations(range(m[axis]),3):
        if 0 in t and (axis==0 or t[0]==0):
            yield t

c = 0
for untouched in range(3):
    i,j = [a for a in range(3) if a!=untouched]
    for x,a,b in labels(i):
        for y,d,e in labels(j):
            A=[(0,1)]*3; B=[(0,1)]*3
            A[i],B[i]=(x,a),(x,b)
            A[j],B[j]=(y,d),(y,e)
            assert not works(tuple(A),tuple(B))
            c += 1
assert c == 8700

c = c14 = 0
for x,a,b in labels(0):
    for _,d,e in labels(1):
        for _,f,g in labels(2):
            A=((x,a),(0,d),(0,f))
            B=((x,b),(0,e),(0,g))
            assert not works(A,B)
            c += 1
            c14 += (a==0 and x!=0)
assert (c,c14) == (39600,13200)

# Upper: center 3δ0−δ1−δ2−δ3, leaves δ0−δ1.
W=[trace(((0,k),(0,1),(0,1))) for k in (1,2,3)]
assert min(map(sum,zip(*W))) == 2
~~~

Thus the sixteen-tap tensor's every normalized trace is at least \(1/2\). No translated 14- or 15-tap support can pass, even before requiring the coefficients to be integers. The graph tells us which centers need repair; the explicit trace computation gives the exact cost of that repair.
