# From Beal's octal point counts to odd prime-power tables

This extends the [four residue-class counts](beal-joint-cover-node-frobenius-and-octal-point-count.md) for the curve of joined reports, with the [mirror lift](littlewood-beal-degree-four-quotient-fibers-and-mirror-lifts.md) kept separate. It uses the archive's [projective exceptional-point bookkeeping](../05-knowledge/results/harmonic_sphere_corner_tetrahedron_20261207/README.md), [odd multiplication wedge](odd_multiplication_wedge_frieze_factoring_certificate_and_ph_low_20261215.md), and [aliquot carry comparison](../05-knowledge/results/collatz_two_carries_typology_20260927.md). Counts here are on the explicit Beal report curve; they are not counts on Collatz orbits or new consequences of the Beal height theorem.

## 1. The p−2, p, p+2, p+4 table has a different lift at prime powers

Let R,T be the two readings from the [Beal preprint](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf). The report curve C in P¹×P¹ is
```
(1+R)^4(T−1)^2 + 64R(1−R)^2 T = 0
```
in the usual finite chart, and normalized by a projective line with coordinate u and u²=−R. At odd p put J=2+χ_p(2) and ε=χ_p(−1). There are J rational nodes. All split when ε=+1 and all are nonsplit when ε=−1. On F_p each rational node replaces two normalization points if split, and none if nonsplit; hence the four counts in classes 1,3,5,7 mod 8 are p−2, p+2, p, p+4. This loss of a branch mark is not the same as a pole: a pole of a nonconstant rational map to P¹ already has a definite value ∞. Nor does it mean an arithmetic inverse of a nonunit exists.

**Prime-power lift.** For r≥1 the corresponding number of report pairs over Z/p^r is
```
ε=+1:  p^(r−1)[p+1 + J((r−1)(p−1)−1)]
ε=−1:  p^(r−1)(p+1) + J p^(2 floor(r/2)).
```
Thus, for example, at p=5 the field-level defect is −1, but at p² it becomes a surplus: 45 report points versus 30 on the normalized projective line. At p=7 the counts are 11,203,539 modulo 7,49,343. One cannot extrapolate these by replacing each field point by p^(r−1) copies.

Proof: in the node charts put F(R)=−64R(1−R)²/(1+R)⁴ and complete the square with Y=2T−(2+F(R)). The equation becomes Y²=−R X² with X=16(1−R)(R²−6R+1)/(1+R)^4 a local parameter at each of the three nodes. Over Z_p the roots are simple among the vanishing factors and their denominators are units for odd p. In a rational node's residue disc, R/R₀ is a square unit, so local scaling reduces to a fixed square or nonsquare coefficient −R₀. In the split case use two invertible linear combinations to obtain xy=0 with x,y in p(Z/p^r). If v_p(x)=i, 1≤i<r, there are (p−1)p^(r−i−1) choices of x and p^i choices of y; x=0 adds p^(r−1) choices. The local bill is p^(r−1)[1+(r−1)(p−1)]. This is literally the **zero-product subtable on nonunits**, not a shared appearance of the label p. For a nonsquare unit d, x²−dy² has valuation 2 min(v_p(x),v_p(y)) by reduction modulo p; its local count is p^(2 floor(r/2)). The remaining smooth reports lift p^(r−1) ways each. Summing with the marked normalization count gives the formula. Direct homogeneous replay in P¹(Z/p^r) used (z:1) and (1:pz) at multiple small prime powers and matched both formulas.

## 2. What the aliquot overlap really shares

For the complete ordinary multiplication table modulo m let Z(m) count ordered zero entries. Rows with gcd(x,m)=d each contribute d zeros and occur φ(m/d) times. Consequently
```
Z = id * φ,       σ = id * 1,       s(m)=σ(m)−m
```
where * is Dirichlet convolution and s is the aliquot sum. The two counts weight the **same gcd/divisor fibres** but with different multiplicity. The conversion is exact: σ=Z*f with multiplicative f and f(p^a)=1−a(p−1). This follows from φ=id*μ, id^(-1)=μ·id, and f=1*1*(μ·id). In particular at a prime power the nonunit zero table at a split node is the full table count minus 2(p^r−p^(r−1)), the two strings of zeros with one unit coordinate. For orientation, Z(20)=72 but s(20)=22; Z(36)=168 but s(36)=55. Counting divisor *types* is not counting their entire row fibres.

The [paper's §4.2](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=15) has another, different overlap. On base slot u∈[1,2), the u,2u pair contributes (2·1/2)∫_[1,2)du/u²=1/2, because its layer multiplicities are 2 and 1 and its higher slot is at exponent 1. The pairs involving 4u contribute 3/4 times ∫_[1,5/4)du/u²=3/20, because the prior multiplicities sum to 3 and a slot at exponent 2 carries weight 1/4. The endpoint 5/4 comes from the frequency cutoff 5. In the aliquot grid, 1/2+3/20 also equals (10+1+2)/20, a selected proper-divisor subtotal of 20. Uniformly for m=4p with p odd prime, the same selection {2p,1,2} gives 1/2+3/(4p), and the omitted proper divisors sum to p+4. This is an exact accounting analogue, **not** a derivation of the spectral overlap or of the octal count p+4 from aliquot dynamics. Altering the frequency window changes the spectral subtotal without changing this divisor identity.

## 3. A literal bridge from the 36-element group to j=1728

The [Beal monodromy card](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md) identifies the group as C₃²⋊C₄, with the quarter turn acting as multiplication by i. The same semidirect product occurs as a **deck group** of a map on E:y²=x³−x, which has j=1728. Over an algebraic closure of characteristic zero, E[3]≅F₃²; the automorphism ι:(x,y)↦(−x,iy) squares to negation, so its minimal polynomial on E[3] is t²+1, irreducible mod 3. Hence the quarter turn is exactly multiplication by i on F₉. Translations by E[3], together with ι, preserve the map
```
E → P¹,   P ↦ x([3]P)² .
```
It has degree 9·4=36 (first divide out E[3], then the quarter turn), so these 36 elements account for the whole deck group. The last map has orders 4,4,2 over its three branch values: infinity and (0,0) are quarter-turn fixed, while the two other nonzero 2-torsion points are swapped and fixed by negation. The Beal closure does not become this curve: its genus and branch orders are different. The exact match is the group and its marked action on the two cubic directions, not just the integer 36.

This also gives an aliquot warning: the possible **normal subgroup orders** in this group are 1,9,18,36, so its proper normal-order sum is 28, not s(36)=55. The normal lattice follows because the C₄ action on E[3] is irreducible and any normal subgroup projecting to a nonidentity multiplier contains all translations by commutators. Divisor multiplicity, group symmetry, local zero-product counts, and projective branch visibility are different reads; the displayed links specify exactly where they meet.
