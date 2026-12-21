# Exact multiplicities of every functional-slab Smith spectrum

The [inverse slab spectrum](https://github.com/eliottcassidy2000/math/blob/a7c124958e62252e8471a4919ab7ec1416100a45/research/gilbreath-crown-functional-slab-complete-torsion-spectrum.md) determines which torsion groups occur. This supplies a labeled generating function for **how often** each occurs, including every cycle parity, tree depth and integral imbalance. No enumeration of m^m graphs is needed.

## 1. Rooted-forest registers

A partial functional graph with no self-loops decomposes uniquely into unedited rooted sink trees and directed cycles of length≥2 decorated with rooted incoming trees. Use ordinary labeled exponential generating functions, with coefficient multiplied by m! to count maps on m named colors. Let T(z)=z exp(T(z)) be the rooted-tree series.

For sink depth parity, set
```
A(z,u)=z exp(B(z,u)),   B(z,u)=zu exp(A(z,u)).
```
The root of A is even-depth; B has odd-depth root, counted by u. Thus an unedited sink component contributes A(z,u), and the exponent of u records L, the total odd-distance count in sink basins.

For even-cycle imbalance, use a separate pair
```
P(z,x)=zx exp(Q(z,x)),   Q(z,x)=z/x exp(P(z,x)).
```
Each even-cycle decorated tree has a sign alternating with depth and along the cycle, yielding the two types P,Q. The directed cycle of length 2k contributes (PQ)^k/(2k). This averages its two possible global signs, which is precisely what is needed before folding x^a to a mark recording |a|. For k=1 the z²/2 term counts one transposition on two labels. This is a sign average **only for counting structures**, not an integral matrix reduction.

For a positive divisor d define the linear fold/filter Φ_d by
```
Φ_d(x^a)=t^|a| if d divides a, and 0 otherwise.
E_d(z,t)=Φ_d( sum_{k≥1}(P Q)^k/(2k) ).
```
Apply Φ_d separately to every even component, before taking the exponential. The new exponent of t records the sum S of absolute imbalances; the filter requires every individual imbalance divisible by d. For d=1 there is no restriction.

Odd cycles do not have a consistent global sign, but their total size parity matters. The odd-cycle series excluding fixed points is
```
O(z)=sum_{k≥1} T(z)^(2k+1)/(2k+1)
    = (1/2)log((1+T(z))/(1−T(z)))−T(z).
O_even(z)=(O(z)+O(−z))/2,
O_odd(z) =(O(z)−O(−z))/2.
```

## 2. Complete counting theorem

The labeled EGF, filtered by d, is
```
G_d(z;e,o,h,y,u,t)=exp(
    A(z,u)
  + e E_d(zy,t)
  + o [O_even(zy)+h O_odd(zy)]
).
```
The powers of e,o,h,y,u,t respectively record E,O,τ,N,L,S in the functional-slab law. In particular multiplying the coefficient of z^m e^E o^O h^τ y^N u^L t^S by m! counts exactly the partial maps with that named profile and d dividing each even-basin imbalance.

For O>0 define H=2D−2L−N; for O=0 define H=D−L−(N−S)/2. On the fixed profile this is the appropriate terminal scalar from Gauss's theorem. For desired cyclic parameter g|H use Möbius inversion over divisors:
```
count_exact(g;profile)
= m! · [marked profile] Σ_{d | H/g} μ(d) G_{gd}.
```
Indeed a particular map contributes to G_{gd} iff gd divides all α, and g d divides H by construction. The divisor sum is 1 iff gcd(H,α)=g, otherwise 0. Finally combine g with the independent 2-factors stipulated by the odd-basin parity profile to get the Smith group. This also handles all-zero α: those maps belong to every divisor filter, and inversion returns g=H exactly.

This is an exact all-width generating-function law for multiplicity, not just the finite list of possible orders. There is no ambiguity from choosing an even-cycle root: absolute imbalance is unchanged under the two possible alternating signs and Φ_d respects both.

## 3. Rank-only marginal and asymptotic expectation

For e marking only E, set all other markers to1 and d=1. Then
```
E_1(z,1)=−(1/2)log(1−T(z)^2),
G_1(z;e,1,1,1,1,1)=
   exp(T(z)+ e E_1(z,1)+O(z)).
```
At e=1 the exponent simplifies to −log(1−T); the series is 1/(1−T), counting all m^m partial no-loop maps. This also follows directly because each color has m choices including unedited. The exact expected rational rank loss E in a uniformly chosen map is
```
E[E] = Σ_{2≤k≤m, k even} (m)_k/(k m^k).
```
Indeed there are (m)_k/k directed labeled k-cycles and the event that its k outgoing assignments occur has probability m^(−k). In particular E[E] = (1/4)log m + O(1): for k up to √m the falloff (m)_k/m^k differs from 1 by O(k²/m), whose weighted sum is O(1); the tail from √m has exponential Gaussian decay, again summable after the 1/k weight. Thus rational rank is typically close to mK, even though exact Smith profiles retain additional branch information.

## 4. The first multiplicity check

For m=4,K=9,E=1,O=0 (rank35), exhaustive label counts from the formula's finite graph interpretation give
```
g=1    24 maps
g=2    12 maps
g=97   54 maps
g=98    6 maps
```
These sum to96. For m=6,K=9,E=2,O=0 (rank52), the exact orders 1,186,187 occur in 900,720,45 maps respectively, total1665. The multiplicities do not scale as the number of possible cyclic orders. The generating function above is an alternative factorized method for obtaining these and arbitrary larger profiles.

This joins the odd/even recursion of the Collatz tree, the exponential product formula for independent components, and the Ferrers seam defect ledger: tree depth and cycle sign are independent marked variables until the final gcd. The generating function counts the finite support edits only; none of these multiplicity laws assert the occurrence of such patterns in consecutive primes.
