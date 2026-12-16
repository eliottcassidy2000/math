# From the Beal 1/8 wedge to prime-power tables, and from 36 to the elliptic j=1728 action

This follows the [two-cover ledger](https://github.com/eliottcassidy2000/math/blob/6562723d9b717a22df00dc4ef43da073f2a550ce/research/beal-order-three-number-ledger-and-two-cover-mirror.md), [mod-8 point count](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md), and the [degree-twelve monodromy calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md). Primary paper: [Beal’s conjecture and primes of order three](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf).

## The rational-sphere distinction is an exact multiplication-table test

Write d=−u², x=((1+u)/(1−u))⁴ on the normalization of the joint reading. The values u=±1 give an ordinary zero and a pole in x, not indeterminacy. Recovering u from the two report coordinates, however, divides a quantity proportional to 2x−2−h(d) by (1−d)(d²−6d+1), with h=(x−1)²/x. At the three nodes this becomes 0/0. A projective ∞ is a legitimate point, while this inverse 0/0 needs an extra branch mark. For a split rational node there are two marks; for a nonsplit node there are no rational marks. That gives the signed correction to p+1, not a missing point at ∞.

This distinction extends **exactly** to every modulus p^k with p odd. Let ε=χ_p(−1), N=2+χ_p(2), and let A_k be the number of points on the joint curve over Z/p^k, counting primitive homogeneous coordinate pairs modulo units on each axis. Then
```
A_k = [p+1 − (1+ε)N]p^(k−1) + N L_k.
L_1=1.
L_k=p^k[(k−1)−(k−2)/p]       for k≥2 and ε=+1.
L_k=p^(2 floor(k/2))          for k≥2 and ε=−1.
```
Proof: smooth points contribute p^(k−1) each. Near a rational node, complete the square in x to obtain Y²=−d a(d)²; here a has a simple zero at the node and d is a square unit in its residue class. Hensel gives a unit square root of d on the residue disk, and the derivative of a times that square root is a unit, so this becomes Y²+Z²=0 with Y,Z≡0 mod p. The split chart is the literal multiplication table UV=0, where both U,V start in p. For U,V mod p^k, sum over v_p(U)=1,…,k−1 and U=0: the result is (k−1)(p−1)p^(k−1)+p^(k−1). In the nonsplit chart the norm has valuation twice the smaller coordinate valuation; both must be divisible by p^ceil(k/2). These count solutions, not just normalized branches. For example at depth two each node has p² lifts on either rail, but at depth three split has 2p³−p² and nonsplit only p². The nodal scores that appear at p, including extra points when there is no rational normalized branch, should not be used as orbit edges. At odd composite modulus CRT combines the local tables exactly. The same principle governs the signed Collatz table comparison: affine moves and halving modulo odd m can preserve a projection, but an integral arrival or a choice of branch requires a marked lift, not a second free residue choice.

## The overlapped spectral charge is a divisor-grid count, not σ(20)

In §4.2 use reciprocal frequency t=1/z. On D the layer count is a(t)=1 on [1/5,1/2] and 2 on [1/2,1] up to null endpoints. The charge at 2 is Σ_{h≥1} ∫a(t)a(2^h t)dt. The h=1 slice counts one copy on [1/5,1/4] and two on [1/4,1/2], giving 1/20+10/20. The h=2 slice adds two copies on [1/5,1/4], giving 2/20. Nothing remains at h≥3. Therefore 13/20=10/20+3/20 exactly. The primitive common integer grid is {4,5,10,20}/20. Those are named divisors of 20, and the overlap is a **weighted count along the dyadic multiplication edges**, not the sum of those divisors. In aliquot language 20 has the two divisor chains (1,2,4) and (5,10,20); σ(20)=42 and s(20)=22. The exact analogy is which layers share an ancestor. The identity σ(9)=13 is only another appearance of the numerator, not its explanation in the spectral integral. At 3 a single two-slot window gives 2(1/3−1/5)=4/15.

## 36 and 1728 meet in a literal elliptic action, but not the same cover

Over characteristic zero let E:y²=x³−x. It has j=1728, from j=1728·4A³/(4A³+27B²) with B=0. Its order-four automorphism acts on E[3] with square equal to −1. Since T²+1 is irreducible over F₃, E[3] is a one-dimensional F₉ module for that quarter turn. Thus translations by E[3] and the quarter turn give exactly F₉⋊C₄ of order 36: the same group abstractly as the Beal monodromy and Paley(9) affine symmetry. The elliptic quotient is [3] followed by quotient by the quarter turn and has branch orders (2,4,4), whereas the Beal normal closure has (3,4,4). The first group action is on genus 1, the second on genus 4. Same finite group and different marked branching; this is not a curve isomorphism.

The aliquot comparison also gets sharper if we count subgroup multiplicities rather than list divisors of 36. The cyclic group C₃₆ has one subgroup for every divisor, so its proper subgroup-order sum is s(36)=55. For G=F₉⋊C₄ the subgroup-order census is
```
size       1  2  3  4  6  9  18  36
number     1  9  4  9 12  1   1   1
```
To see this, intersect a subgroup with V=F₃² and project to C₄. A trivial projection gives all subspaces of V. For projection C₂ the action is −1, so every subspace W works; each has 3^(2−dim W) affine lifts of the generator. For projection C₄ invariance forces W=0 or V, again with 9 or 1 lifts. Thus there are 38 subgroups; their proper order sum is 166, not 55. The missing order 12 and the repeated order 6 are both invisible in the scalar divisor sum. That gives a literal group-theoretic version of the user's proper-divisor weighting, but the weights must be attached to actual subgroups rather than just their possible sizes. For comparison σ(36)=(1+2+4)(1+3+9)=7·13, while σ(1728)=(2⁷−1)(1+3+9+27)=127·40; these identities are arithmetic consequences of the factorizations, not sources of monodromy or the spectral charge.
