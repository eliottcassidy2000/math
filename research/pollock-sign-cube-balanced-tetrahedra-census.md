# Fixed-magnitude zero-target sign cubes are Boolean two-trade tests

Fix one nonzero magnitude at each of d odd primes greater than 3, and restrict indices to its sign cube. The zero first moment in four slots is equivalent to ordinary balance of every sign coordinate, and then the third moment vanishes too. The reason is that a sum of four signs belongs to {-4,-2,0,2,4}, and only zero vanishes at these primes. This works for a bank pulled back from the sign cube to prime powers: in each coordinate choose the full-precision signed lifts of a single fixed magnitude. Repeated residue labels may use separate positive period copies. The theorem does not address mixing different magnitude cubes or admitting zero axes.

## The forbidden tetrahedra

For an antipodal transversal, a balanced four-tuple necessarily has four distinct labels: if two coincide, balance forces the other two to be their antipode. In each coordinate arrange the four labels into a split of type 12|34, 13|24 or 14|23, according to which two labels are positive. All three split types must occur. If one is absent, the pairs named by that missing split would both be global antipodes. Conversely if all occur, the four labels are distinct and no two are antipodes. Therefore every balanced quadruple is precisely a parity tetrahedron from a three-bit sign cube, with the new coordinates duplicated or reversed according to the three named split types. No coordinates are constant. There are exactly

    2^d (3^d − 3·2^d + 3) / 24

such unordered forbidden tetrahedra for d≥1: choose an onto map from the coordinates to the three splits, choose the positive orientation of each, then divide by the 24 orders of the four distinct labels. At d=3 there are 2, at d=4 there are 24. Equivalently, every certificate is a proper three-color address on the coordinates together with the orientation bits. This is an all-depth extension of the [local three-factor tetrahedra](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md). Unlike the [sentinel result](https://github.com/eliottcassidy2000/math/blob/2d5b082a9b049910d671f6089cf2e3583de916ea/research/pollock-three-factor-sentinel-cube-four-slot-tournament-test.md), there are no zero axes here.

## The Boolean dictionary and exact finite counts

Use the first sign as a reference. Extend an arbitrary Boolean function f on {0,1}^(d−1) to an antipodal transversal by choosing (1,x) if f(x)=1 and (0,1−x) if f(x)=0. A four-slot witness must have two from each first-sign shore, and balance of the remaining coordinates is equivalent to
```
x₁+x₂ = y₁+y₂,  f(x₁)=f(x₂)=1,  f(y₁)=f(y₂)=0.
```
Thus the condition is exactly Boolean two-asummability in the sense of [Freixas and Molinero's threshold-function discussion](https://www.sciencedirect.com/science/article/abs/pii/S0166218X11000497). There is no modulo-two reduction on these sums: it is essential to keep each coordinate sum as 0,1,2. These three values are a ternary carry register; the analogous [Gilbreath front](https://github.com/eliottcassidy2000/math/blob/6c2a364ed004273df964362576f72ffc105d0344/research/gilbreath-three-one-pascal-normal-form-proof.md) also carries integer distinctions across successive Boolean stencils. This is a shared operation, not a theorem about the prime wall.

Two-asummability forces unateness: if the same coordinate raises f at one input edge and lowers f at another, the two true endpoints and the two false endpoints have equal vector sums. Every surviving f can therefore be made monotone by complementing variables. If its monotone representative has e essential variables, it accounts for exactly 2^e distinct labeled functions. In particular, all strict linear-threshold choices are safe (summing the two strict inequalities proves this directly). Counting the monotone masks by the code below gives the labeled avoiding sign-cube counts for d=1,...,6:

    2, 4, 14, 104, 1882, 94572.

These agree through d=6 with the known ordinary threshold-function counts in one fewer variable (see [Muroga, Tsuboi and Baugh's original enumeration](https://research.ibm.com/publications/two-problems-on-threshold-functions) and the [threshold-count index](https://oeis.org/A000609)). The matching known counts and the threshold inclusion identify the two classes through this dimension. The Boolean dictionary itself holds in all dimensions and does not identify two-asummability with full thresholdness in all dimensions.

### Reproducible census (Python)

```python
from itertools import combinations_with_replacement

def monotone(m):
    if m == 0:
        return [0, 1]
    half = 1 << (m-1)
    pairs = monotone(m-1)
    return [lo | (hi << half) for lo in pairs for hi in pairs
            if lo & hi == lo]

for m in range(6):
    n = 1 << m
    buckets = {}
    for a,b in combinations_with_replacement(range(n), 2):
        code = sum((((a >> j) & 1) + ((b >> j) & 1)) * 3**j
                   for j in range(m))
        buckets.setdefault(code, set()).add((1 << a) | (1 << b))
    tests = [v for v in buckets.values() if len(v) > 1]
    total = 0
    for f in monotone(m):
        if any(any(f & t == t for t in v) and
               any(f & t == 0 for t in v) for v in tests):
            continue
        e = sum(any((f >> x ^ f >> (x ^ (1 << j))) & 1
                    for x in range(n)) for j in range(m))
        total += 1 << e
    print(m+1, total)
```
