# Period 37: hidden-frame transport when a fault can hit the signs too

I extend the [clean hidden-frame membership calculation](https://github.com/eliottcassidy2000/math/blob/633664ea05312666dd9188ee6495f753cd51190d/research/gilbreath-period37-hidden-frame-equivariant-membership-quotient.md). Here the four signs may be faulty as well as the added linear membership outputs; a fault cannot hit a color label. This differs from [the trusted-sign bank under noisy membership](https://github.com/eliottcassidy2000/math/blob/eb9a07777485472b2672433070e1b1de1053e1f5/research/gilbreath-period37-hidden-frame-noisy-permuted-wires.md) and from a known frame. Both possible frames are still coherent across the four true signs.

| Fault allowance | Linear Frobenius action on outputs | Frobenius permutes physical wires |
|---|---:|---:|
| Clean | 4 | 5 |
| One flagged erasure | 6 | 9 |
| One wrong bit | 7 | 9 |
| One wrong bit and one flagged erasure | Not optimized | 9 |

In particular the same nine-wire bank protects against one wrong sign *and* a separate erased bit. Index membership by positions i in the doubling order, take the nine residue parities mod 9, and output the XOR of residue parities j and j+3 for each j mod 9. This is one orbit of physical wires. The minimum output Hamming weights on pairs with hidden-frame sign distances 0, 1, 2 are respectively **4, 4, 2**. Those bounds make the total distance at least four.

## Lower bounds and the seven-output construction

For a pair of locations with membership difference m and minimum sign distance d, a sidecar S yields distance d+wt(Sm). The minimum over the two latent frames is correct because the sidecar does not depend on the frame. The distance required for e wrong bits and h erasures is 2e+h+1.

The difference-mask gcd spectrum with x^18+1 is below. Polynomials are encoded as binary coefficient masks. Counts are distinct difference masks *within* a sign-distance row, not counts of color bags.

| Sign distance | gcd masks and multiplicities |
|---|---|
| 0 | 5:18, 9:18 |
| 1 | 5:72, 27:18, 65:18 |
| 2 | 3:54, 5:54, 27:36, 65:18 |

Distance 2 forces every difference at sign distance 0 or 1 to stay nonzero. Thus the kernel generator cannot divide any of 5,9,27,65. The only viable generator of degree at most 6 is **73**, the order-nine factor x⁶+x³+1. Its direct remainder has minimum weight 2 on the sign-zero differences, proving the six-output one-erasure optimum.

For six outputs and distance 3, invert the unknown basis change in F2[x]/(73). All six unit vectors must have preimages in **{1,2,4,8,9,16,18,32,36}**, the nonzero vectors outside the images of the sign-zero and sign-one differences. No six of these nine vectors form a basis whose pair sums all avoid the images of the sign-zero differences. The small replay below checks all 84 choices. Seven outputs suffice: encode the remainder by the invertible binary map with column masks (38,8,40,50,19,5), then append its overall parity. The first six outputs give weight at least 3 for the sign-zero differences; the parity bit makes weight even and makes every nonzero vector have weight at least 2. The rank-six image is stable under the conjugated Frobenius action, which can be extended to the seven-dimensional output space by fixing a complementary line.

For fewer than nine wires, all permutation cycles have length 1,2,3 or 6. Every such bank annihilates the image of x⁶+1. In the encoding above x⁶+1 is 65, which occurs as a gcd at sign distance 1. This leaves total distance 1 regardless of how the short wire orbits are combined.

## Exact replay

Use the [hidden-frame census](https://github.com/eliottcassidy2000/math/blob/075aa3693d1b3eef8d1d56f04501a43806c2a0f0/research/gilbreath-period37-unknown-frobenius-frame-location-budget.md) to obtain R, the list of (minimum sign distance, vertex-order difference mask); use the doubling order V and polynomial gcd/rem in the clean quotient note.
```python
from collections import Counter
from itertools import combinations
from functools import reduce
from operator import xor
enc=lambda m: sum(((m>>(v-1))&1)<<i for i,v in enumerate(V))
T=[{enc(m) for j,m in R if j==d} for d in range(3)]
assert [Counter(gcd(m,(1<<18)|1) for m in A) for A in T]==[
    {5:18,9:18},{5:72,27:18,65:18},{3:54,5:54,27:36,65:18}]
U=[{rem(m,73) for m in A} for A in T]
assert 0 not in U[0]|U[1]|U[2]
assert min(x.bit_count() for x in U[0])==2
S=set(range(1,64))-U[0]-U[1]
assert S=={1,2,4,8,9,16,18,32,36}
for B in combinations(S,6):
    if any((a^b) in U[0] for a,b in combinations(B,2)): continue
    span={0}
    for b in B: span |= {a^b for a in span}
    assert len(span)<64
cols=(38,8,40,50,19,5)
images=[reduce(xor,(b for i,b in enumerate(cols) if m>>i&1),0)
        for m in range(64)]
assert len(set(images))==64 and min(images[m].bit_count() for m in U[0])>=3
def physical(m):
    fold=rem(m,(1<<9)|1)
    return sum((((fold>>j)^(fold>>((j+3)%9)))&1)<<j for j in range(9))
assert [min(physical(m).bit_count() for m in A) for A in T]==[4,4,2]
```
This recovers an auxiliary quadrilateral under a read fault. It does not turn the auxiliary sign alphabet into a prime-gap measurement.
