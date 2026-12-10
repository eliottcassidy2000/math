# Four cubic slots are the first with positive universal coefficient density

December 10, 2026. [Shannon's ternary coefficient count](https://github.com/eliottcassidy2000/math/commit/73a8e816dc8e861fee85eeb1a12fb875a4d0f6f9) is Θ(B³/log B). The next dimension has a genuine local-density transition: for four positive cubic coefficients in [1,B]^4, the number of forms onto over Z_ℓ at every prime ℓ is
    (κ+o(1)) B⁴,
with an explicit convergent positive Euler product κ. The fourth slot moves the large-prime obstruction from “one coefficient is nonunit” to “at least two are nonunits,” which is summable.

Put r=1/ℓ and q=1−r. The factors in κ=Π_ℓ δ_ℓ are
    δ₂=113/128,    δ₃=17840/19683,    δ₇=q⁴+4q³r  (at ℓ=7),
    δ_ℓ=q⁴+4q³r+6q²r²(1/3+2q²/9)     for ℓ≡1 mod 3, ℓ≥13,
    δ_ℓ=q⁴+4q³r+6q²r²+
         4qr³ [q²(1+2r)+3q(r²−r⁴)]   for ℓ≡2 mod 3, ℓ≥5.

## Field and valuation cases

For ℓ≥5, any three unit coefficients give full coverage. For split ℓ≥13 use a smooth binary cubic for unit targets and a nonzero zero of the smooth ternary projective cubic for the zero targets, as in the [ternary local calculation](harmonic_ternary_cubic_local_universality_euler_product_20261210.md). The separate check at 7 uses three sets {0,±a_i} by Cauchy–Davenport plus a regular zero: equal sign classes cancel or the three classes can use 1+2−3=0. Inert primes permit cubing as a permutation.

At a split prime ≥13, exactly two unit coefficients suffice if their ratio is a cube, with probability 1/3. Otherwise the binary unit part cannot locally cancel: to target a multiple of ℓ, both its inputs must be nonunits, so it starts at valuation three. Then both other coefficients must have valuation one. With only one such coefficient the leading unit digits at valuation one lie in one cubic coset. When both have valuation one, their new binary ratio must be a cube, or valuation two is still absent. Conversely that cube ratio supplies all the missing multiples after factoring out ℓ; the first binary part supplies units. Conditional on the other coefficients being nonunits, the probability of this repair is q²/3, giving δ_ℓ. A single unit coefficient at a split prime never covers all unit digits. At 7 exactly two units never suffice: if they are in the same sign class, their field image misses units; if they differ, the other two must be at valuation one and would need a binary pair supplying both all unit residues and a regular zero after scaling. No such binary pair exists at 7. This gives δ₇.

At an inert prime, at least two units suffice. With exactly one unit, at least one other coefficient must have valuation one. For valuation two there are two alternatives: at least two valuation-one coefficients can cancel regularly after dividing by ℓ, or exactly one valuation-one coefficient is paired with a valuation-two coefficient. Equivalently, among the three nonunits, at least two have valuation one, or exactly one does and at least one other has valuation two. The conditional probabilities of valuations one, two, and ≥3 among nonunits are q, qr, r². The total is q²(1+2r)+3q(r²−r⁴), as stated.

## Exact small-prime replay

For any number of cubic slots, it suffices to test all residues of valuations zero, one, two modulo 8 at p=2 and modulo 81 at p=3. In any representation of such a residue, some term has valuation ≤2; its input is a unit and its coefficient valuation b is ≤2. Varying that unit input on its p-disc gives a bijection onto the output ball of depth b+1 at 2 and b+2 at 3 by the Taylor/Hensel normalization. Thus a congruence representative lifts to every target of the indicated residue. Scaling all inputs by p covers the remaining nonzero valuations repeatedly; zero uses the zero tuple. This lets the enumeration include cases that need self-similar descent, rather than insisting on a primitive zero.

The coefficient types and their counts in those residue rings give a finite certificate:
```python
from itertools import product
def audit(p,N,types):
    images=[{c*pow(x,3,N)%N for x in range(N)} for c,w in types]
    pairs={(i,j):{(a+b)%N for a in images[i] for b in images[j]}
           for i,j in product(range(len(types)),repeat=2)}
    want={x for x in range(N) if x%(p**3)}
    total=0
    for i,j,k,l in product(range(len(types)),repeat=4):
        sums={(a+b)%N for a in pairs[i,j] for b in pairs[k,l]}
        if want<=sums:
            total+=types[i][1]*types[j][1]*types[k][1]*types[l][1]
    return total
assert audit(2,8,[(1,4),(2,2),(4,1),(0,1)]) == 3616
assert audit(3,81,[(3**v*c,18//(3**v)) for v in range(3) for c in (1,2,4)]
                   +[(27,2),(0,1)]) == 39016080
```
The types at 2 use that cubing permutes units; at 3 the three unit cube classes modulo the relevant powers have representatives 1,2,4. Dividing the counts by 8⁴ and 81⁴ yields the factors above.

## Global density

Any finite set of local tests has exact limiting probability equal to the product of its factors, by CRT (all tests above are finite residue tests). Beyond a cutoff y≥7, a failure requires at least two coefficients divisible by the same prime. For independent coefficients in [1,B], the probability of such a failure at any prime ℓ>y is ≤6 Σ_(ℓ>y)ℓ^(-2), uniformly in B. Taking y→∞ gives the product asymptotic. All factors are positive; the tail is positive by summability, since δ_ℓ=1−O(ℓ^(-2)). In contrast two or three slots have zero density of everywhere-local forms (for two, every split prime sees a one-in-three coefficient-ratio constraint in the unit case; for three, see the upper sieve). No claim about representing all positive integers by any fixed four-variable form is involved.

As a numerical check with a certified tail, the product through 200000 lies between 0.693736990530342525 and 0.693736990530360509. Multiply the rational factors in fixed point at scale 10^18, rounding down once per prime; the cumulative rounding loss is at most 17984 units of that scale. Beyond the cutoff each failure probability is ≤6/ℓ², so the remaining product is at least 1−6/199999. In particular 0.69371617<κ<0.69373700.
