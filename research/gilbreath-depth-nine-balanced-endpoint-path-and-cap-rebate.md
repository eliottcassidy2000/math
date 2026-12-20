# Depth nine: keeping one path and one cap bit improves the balanced endpoint bound

[Euler's directional hull](https://github.com/eliottcassidy2000/math/blob/01da581c70cacfc06c6468790ca95c1b13800bcf/research/euler-gilbreath-shared-endpoint-weighted-frontier.md) allows a convex mixture of loss vectors from different paths. For balanced endpoint tests that mixture is unnecessary. At depth nine a one-path ledger has exact maximum 134/7 for the smaller endpoint per unit apex deficit. Then one cap bit in the actual cone cuts this to a valid **128/7**:
```
min(dist(x_0,{0,M}), dist(x_9,{0,M})) ≤ (128/7)(M−apex).
```
This compares with 2259/92 from the global directional hull and 35 from the shared sum. The new real-cone bound is not asserted sharp.

## Convexify the losses, not the paths

Orient the initial turn to expand right. For each full nine-letter turn word, compute the two endpoint coefficients for every unit loss as in [the shared permutation proof](https://github.com/eliottcassidy2000/math/blob/f428ab7609ba6d853444d7ce1bfad5ecbcfd0524/research/euler-gilbreath-shared-endpoint-sperner-budget.md). On that path, the normalized endpoint ledger values lie in the convex hull of its ten loss vectors, since the sum of the losses is the total deficit. The maximum of min(left,right) on this polygon occurs at a vertex or at a crossing of left=right on an edge. Testing every pair segment instead of just edges is exact: all segments considered still lie in the hull, and the extremizing edge is among them. Only after this optimization take the maximum over paths.

The two optimal words are EESSSEESE and EESSSEESS (E=right expansion, S=right stay), both using (20,18) and (17,22) with weights 5/7 and 2/7. The result is exact for the ledger, which permits arbitrary nonnegative losses with given sum.

## One real cap bit removes two copies of the late deficit

Let δ be the apex deficit. If δ≥M/12 the ratio of the smaller endpoint to δ is at most 6, so assume δ<M/12. For the first four reverse rows, every entry is within 3δ of an extreme by [the sharp all-path theorem](https://github.com/eliottcassidy2000/math/blob/2ea807ad92387b0bc89624bccbc026c3aae1d915/research/gilbreath-real-cap-sharp-sperner-stability.md) applied to each truncated cone. Hence any two such parental deviations sum to <M/2. Rounding to the nearer extreme therefore gives an exact binary XOR update on those rows.

For every path starting EESS, the preceding length-four rounded row is (0,1,1,1), as follows by reversing XOR with a marked 1 and sibling 0 at each step. At the fourth step the new marked site is index 2 (zero-based), and the old child at index 2 has bit 1. Its parents, indices 2 and 3 of the new row, have opposite bits. Their distances from their respective extremes therefore **add** to that child's deficit. If δ_rem is the new marked deficit, the outward site's true distance is at most its old-child ledger bound **minus** δ_rem, not plus δ_rem as the circle triangle inequality would allow. Thus the ledger bound at outward index 3 falls by 2δ_rem. At each later step the outer-coordinate suffix sums are nonnegative. This site is one place inside the right boundary; the next outward suffix sum carries its entire reduction into the rightmost coordinate, and every later rightmost sum retains it. There really is a later step here, since the total depth is nine.

Consequently on every EESS path subtract two from the right coefficient of each of the remaining loss slots (loss indices 4 through 9, zero-based), while leaving all earlier coefficients and the other side as before. They are still valid componentwise bounds after this subtraction. The same exact within-path hull computation then gives 128/7. This separates a real signed update from a loss budget based only on distances mod M.

## Integer replay

```python
from itertools import product
from fractions import Fraction as F
from math import comb
def C(n,k): return comb(n,k) if 0<=k<=n else 0
def read(w, cap):
    N=8; e=s=a=b=0; P=[]
    for c in w:
        if c==0:
            P.append((a,b+C(N-s,e)))
            a+=C(N-e-1,s-1); e+=1
        else:
            P.append((a+C(N-e,s),b))
            b+=C(N-s-1,e-1); s+=1
    # If the mark itself ends at an outer endpoint, record its final unit.
    P.append((a+(e==9),b+(s==9)))
    if cap and w[:4]==(0,0,1,1):
        P=[(x,y-2*(i>=4)) for i,(x,y) in enumerate(P)]
    H=max(F(min(x,y)) for x,y in P)
    for x,y in P:
        for z,v in P:
            if (x-y)*(z-v)<0:
                H=max(H,F(x*(v-z)+z*(x-y),x-y-z+v))
    return H
words=[(0,)+w for w in product((0,1),repeat=8)]
assert max(read(w,False) for w in words)==F(134,7)
assert max(read(w,True) for w in words)==F(128,7)
for cap in (False,True):
    assert {w for w in words if read(w,cap)==max(read(z,cap) for z in words)} == {
             (0,0,1,1,1,0,0,1,0),(0,0,1,1,1,0,0,1,1)}
```

Archive transfers: [endpoint equality imbalance](https://github.com/eliottcassidy2000/math/blob/7bf2dbdcfe111018709c88e9bc4601e021f13465/research/gilbreath-shared-endpoint-budget-equality-imbalance.md) keeps the shared turn path; the [K4/Lucas flip receipt](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md) separates an actual comparison from its parity report; the [rooted atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the marked slot across changes of representation. This is still a synthetic real-cone bound, not a statement about the prime-2 wall.
