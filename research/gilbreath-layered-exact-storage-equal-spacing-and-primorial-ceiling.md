# Exact address cost of complete Pascal layers

The [shared-wheel layered construction](https://github.com/eliottcassidy2000/math/blob/421f2049875a1f57a2a2f2b1f987bd1530ab10c8/research/gilbreath-complete-layered-shared-origin-near-linear-storage.md) uses arithmetic progressions of endpoints and every old-to-new passage. [Two-color hinges](https://github.com/eliottcassidy2000/math/blob/65cfdf05a12ca54891b1e10c8f739a6d54530d5d/research/gilbreath-layered-near-linear-alphabet-two-color-hinges.md) allow nearly linear alphabet size. Here are two sharp local costs in that model:

1. For two equally sized large layers, **equal endpoint spacing is the unique storage-minimizing spacing ratio**. At width eight, a regular full transition adds exactly **43m−51** physical addresses and a regular alternating transition **22m−14**, for m sufficiently large. The inherited starting layer is not counted.
2. Equal spacing also incurs an unavoidable primorial: with m colors on both sides and u marked positions, the spacing divided by u must contain all primes through **u(m−1)+1**. Consequently an equal-spacing alphabet in a 2^(βj) gap band has at most **(β log 2/u+o(1))j** colors. This is a ceiling for this architecture, not a construction at the ceiling.

The storage statement concerns sufficiently late layers whose color spread is o(the central mark), including the exponential-deficit bands. This ensures that different positions within a block have disjoint physical address sets. In the alternating case the two positions for a given number of marks differ by the positive constant filler, so a separate condition is needed: their address sets are disjoint when the common lattice step of their color offsets does not divide C. For admissible large layers this condition is automatic even when spacing changes: choose any prime p>max(C,u) up to both layer sizes. Each endpoint progression forces p to divide its own spacing, since otherwise that progression fills the wheel. Then every color offset is a multiple of p, so the two slots translated by C cannot meet. For unconstrained sets of endpoints without prime-wheel admissibility one would have to impose the noncollision condition separately.

## One position: exact weighted progression count

Let m,n be the old and new alphabet sizes. For spacings δ_old,δ_new, the position after q of u marked gaps has color offset
```
[(u−q) δ_old r + q δ_new s]/u,   0≤r<m, 0≤s<n.
```
Only the primitive ratio of the two positive coefficients matters for its address count. With coprime positive coefficients A,B and m≥B,n≥A, the exact count is
```
|A[0,m−1]+B[0,n−1]| = A m + B n − A B.
```
To see it, split by s mod A. For each s₀=0,…,A−1 the interval of consecutive r values, enlarged by shifts of B, stays contiguous after dividing by A and removing its first offset. Its length is m+B floor((n−1−s₀)/A). Sum over the A disjoint residue classes.

For equal spacing, at interior q let g=gcd(u,q), x=(u−q)/g and y=q/g. The count is xm+yn−xy. The end position contributes n. In an alternating block every q from 1 through u has two consecutive positions, including the one just before the end; when the two translated sets are disjoint the count doubles. Since sum(x+y) over internal q equals sum of d·φ(d) over divisors d>1 of u, for dyadic u it is 2(u²−1)/3. With m=n the exact full formula is
```
[(2u²+1)/3]m − Σ_q ((u−q)/gcd(u,q)) · (q/gcd(u,q)).
```
Use u=8 for a width-eight full block and twice the u=4 formula for a width-eight alternating block. The distinct physical slots issue is separate from cardinality of the formal sumset: their central gaps of marked size dominate the color spreads, while within an alternating filler pair translation by C cannot intersect a lattice of step not dividing C.

## Equal spacing is optimal, not simply convenient

Write the old:new spacing ratio as a:b in coprime positive integers. For q and its complementary position u−q put x=(u−q)/g and y=q/g. Their leading weights in the balanced m-by-m problem have sum
```
(a x+b y)/h₁ + (a y+b x)/h₂,
h₁=gcd(a x,b y), h₂=gcd(a y,b x).
```
Because gcd(x,y)=gcd(a,b)=1, h₁=gcd(a,y)gcd(b,x) and h₂=gcd(a,x)gcd(b,y). Hence h₁h₂≤ab. The arithmetic/geometric mean inequality gives
```
sum ≥ 2 sqrt((a x+b y)(a y+b x)/(ab))
    ≥ 2(x+y),
```
with strict inequality if a≠b, since the product under the root is x²+y²+xy(a/b+b/a). At q=u/2 count half the paired expression. Thus every unequal fixed spacing ratio loses in the leading address count. For alternating, double the position count by the admissible-layer disjointness argument.

This comparison is uniform for sufficiently large m, even against ratios depending on m. If a primitive coefficient at some position is ≥m, that position is injective on the m×m board, yielding m² addresses. Otherwise the exact count above is at least m(A+B)/2. A competing ratio therefore has bounded primitive coefficients at q=1, hence bounded a,b since gcd(a(u−1),b) divides u−1. Only finitely many ratios can compete, and each unequal one loses strictly in the leading coefficient. The common ending layer of size m does not affect the comparison.

## The unavoidable primorial inside the first mark

At equal spacing the complete first-mark position has every address in an arithmetic progression of step δ/u and length
```
(u−1)(m−1)+(n−1)+1
```
provided n≥u−1. This is the case B=1 in the exact counting proof, with no missing internal addresses. The step δ/u is integral because differences of marks to consecutive endpoints are integers. A prime up to the progression length must divide that step or the progression fills its wheel. This does not depend on the unknown baseline or omitted residue, and uses only one internal position.

In a fixed common-origin train with the prescribed mask schedule and marks within O(2^(βj)) of λ2^j, the total endpoint spread after j is O(2^(βj)): the nominal advances agree for all histories, and the possible deviations sum geometrically. Therefore δ(m−1)=O(2^(βj)). Taking logs of the primorial lower bound and applying the [prime number theorem](https://numdam.org/articles/10.24033/bsmf.545/) gives u m≤(β log 2+o(1))j on regular balanced transitions, as asserted. In particular the nearly linear j/log j construction is within a logarithmic factor of this arithmetic spacing ceiling. The full block allows only half the asymptotic ceiling of the alternating block at the same width, even though both have complete connectivity.

The formulas describe synthetic tapes and their address support. They imply neither actual consecutive primes nor an optimal construction at the ceiling.
