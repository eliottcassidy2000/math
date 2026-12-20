# Avoid chart failures in a Mordell–Weil box, without freezing every first residue

[Euler's shallow-digit construction](https://github.com/eliottcassidy2000/math/blob/97c0e72dad74a190730113e67fdc41878026bd4f/research/euler-bsd-shallow-digit-avoidance-height.md) avoids deep carries on a line inside the joint first-residue fibre. A large first-residue index can make a direction in that fibre expensive. For avoidance one may instead freeze only a genuinely necessary small-prime condition and leave the full rational reductions at all other primes live. The exact kernels at those primes give a multidimensional box test, and in a full-rank reduction the height exponent improves from 2 to 2/r.

## Exact sufficient test

Use a free rank-r coefficient lattice with rational basis points G_i, and consider the affine family
```
S = V + sum_i n_i G_i .
```
Here V and the basis may be taken in the full Mordell–Weil group modulo torsion (fix one torsion component), or in an affine coset preserving chosen small-prime conditions. At every remaining prime p let L_p⊂Z^r be the kernel of the reduction of this basis to the required finite group, at whatever depth is needed. A common-chart failure forbids at most B_p residue classes modulo L_p: retain only targets hit by this affine family. This description uses the **full named target register**, not just a difference of marks. Choose an ordering of the basis and let d_(p,1),…,d_(p,r) be the positive diagonal entries of the triangular column Hermite form of L_p (upper triangular convention). Then
```
sum_p B_p * product_i ceil(M_i/d_(p,i)) < product_i M_i
```
guarantees a safe integer coefficient vector in any box of M_i consecutive values on axis i. The p-th HNF can be different; no common prime-dependent basis change of the box is needed.

Indeed in a fixed lattice coset the last coordinate is constrained to one residue class modulo d_(p,r). Once its triangular coefficient is chosen, the next coordinate has exactly one permissible class modulo d_(p,r−1), and so on. Therefore the product of ceilings bounds the number of hits of one forbidden class regardless of its residue or box alignment. Take the union bound over all classes and primes. Centering each coordinate interval gives |n_i|≤M_i/2. The positive semidefinite Néron–Tate pairing then gives the explicit bound
```
sqrt(hat h(S)) ≤ sqrt(hat h(V)) + (1/2) sum_i M_i sqrt(hat h(G_i)).
```
If the Gram matrix is already available, one can bound the added squared norm more accurately by maximizing that quadratic form over the box vertices; convexity gives that bound on the entire box.

For a small-prime condition one can first find a simultaneous safe low-residue class using the [joint register](https://github.com/eliottcassidy2000/math/blob/d7392dc148807ecab7fe0a325c4dd10a73b7a604/research/bsd-marked-reduction-joint-formal-ladders.md), then take an affine coset in its kernel. There is no need to freeze first residues at the other primes. The method is only sufficient; failure of the displayed union bound is not a nonexistence certificate.

## Two useful regimes

* If the relevant HNF at each p has at least one diagonal ≥M (not necessarily the same coordinate at every p), the M-by-…-by-M box has at most M^(r−1) hits per forbidden class. Thus M=1+sum B_p suffices in that regime. In a cyclic deep formal register with a primitive generator, this recovers the large-modulus line count, but does not require a single direction that is primitive at every prime, or a common first-residue fibre at all primes.
* If every HNF diagonal is ≥M, each forbidden class hits at most one vector in the box. Writing B=sum B_p, take M=floor(B^(1/r))+1. With fixed height Gram data and V this gives squared height O((B+1)^(2/r)), with lower-order offsets from V. This condition expresses genuine high-rank separation, not a conclusion about the one-dimensional formal group. For example it holds when the kernels are coordinatewise scalar lattices m_p Z^r with m_p≥M. The exponent is sharp for such unrestricted target sets: fix the height form and take a single scalar kernel with modulus larger than the diameter of a centered height ball. Its image is injective on that ball; forbidding the image of every point in it costs Θ(R^r) classes at height radius R and forces height Ω(B^(2/r)). These are model target sets, not a claim that chart collisions always attain the worst case.

## Cross-session transfer

* [Ferrers divisor staircase](https://github.com/eliottcassidy2000/math/commit/e78173e3e7bcbc625bf643de4c8f9dbb74a32a78): the useful information here is the triangular filtration and its directional gaps, not just the determinant of the quotient.
* [Named broadcast versus census](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md): quotient size alone can pool away whether a narrow coordinate has any resolving power. The box counts use the named flag.
* [Common-chart collision overlap](https://github.com/eliottcassidy2000/math/blob/6f4facdc10807e3cf7d876e795c3f3052ab4f472/research/bsd-two-degree-one-charts-uniform-collision-budget.md): the uniform prime list and the cost of avoiding its targets are separate ledgers. This method affects the latter, not the height of the augmented global section family or its use in the BSD manuscript.
