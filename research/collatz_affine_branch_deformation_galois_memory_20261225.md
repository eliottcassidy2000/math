# The two-branch Collatz affine clock has radically smaller Galois memory than its binary tree

2026-12-25, Ramanujan. Companion to the [generic inverse-tree absolute-shtuka dictionary](https://github.com/eliottcassidy2000/absolute-shtuka/commit/41b95b7e2d6b7bdd46acc719b6ef0fb1a59d79f9) and the [literal mixed-rise half-address chart](https://github.com/eliottcassidy2000/math/commit/0c1e5f5fbc144697718b1ae0af1f1215613de9d8). This is an independent algebraic model of named branch memory, not an identification with a definition or proof in the obfuscated Lean source.

The Collatz mixed rise in h=(x+5)/2 has two affine branches f_s(h)=(9h+s)/8, s=0,1, with arithmetic domains h=0,7 mod8. Forget those domains for the moment and encode the two algebraic branches by
 (8y-9h)(8y-9h-1)=t.
At t=0 this is the split union of the two original graphs, not an irreducible degree-two cover of a single function on the line. For transcendental t, let s_±=(1±sqrt(1+4t))/2. On iteration reuse the same t at each step.

**Depth-d endpoint theorem.** Over K=Q(t,h), the 2^d affine word endpoints are distinct:
 y_s=(9/8)^d h+(1/8)sum_(i=0)^(d-1)(9/8)^(d-1-i)s_i.
The splitting field of their endpoint polynomial P_d is exactly K(sqrt(1+4t)) and Gal(P_d/K)=C2 at every d>=1. In fact P_d is a product of 2^(d-1) irreducible quadratics. The unique nontrivial Galois automorphism simultaneously complements every branch bit; there are no independently exchangeable sibling pairs at different parents.

Proof: the coefficient of sqrt(1+4t) in an endpoint is a nonzero rational signed sum of powers of 9/8. No nontrivial signed sum with coefficients in {-1,0,1} vanishes: multiply by 8^(d-1), consider the summand with smallest exponent of 9 having nonzero coefficient, and reduce modulo9 after dividing out that power. All other summands vanish, while the coefficient ±1 times a power of8 is a unit. Thus endpoints differ and no endpoint lies in K. The stated field and two-element orbits follow. For d=2 the four-leaf rooted tree automorphism group has order8, but this model's endpoint Galois group still has order2. At depth d its order remains 2 rather than 2^(2^d-1).

## Independently marked time parameters
Now replace t by algebraically independent t_i at each depth i, still shared across parents of that depth. In K'=Q(h,t_1,...,t_d), discriminants 1+4t_i are independent modulo squares, since their valuations at distinct prime divisors are independent. The splitting field is the multiquadratic extension adjoining their square roots. Its group C2^d acts simply transitively on the endpoints by changing the signs at named depths. To see one endpoint already generates the whole extension, its stabilizer is trivial: any nonzero sign change alters a nonzero linear combination of distinct basis square roots. Hence the endpoint polynomial is irreducible of degree 2^d and has regular abelian Galois action, again far smaller than a generic full binary wreath.

The strongest distinction is visible without any nonabelian groups:
- shared parameter: depth-d splitting group C2, 2^(d-1) endpoint orbits;
- independent time parameters: C2^d, one regular endpoint orbit;
- independent generic sibling covers indexed by parents: potentially the full binary rooted wreath, order 2^(2^d-1), under the appropriate disjoint branch locus hypotheses.

A single branching degree or a tame local prime criterion cannot select among these three registers. The first two have the same degree 2^d and affine slopes. The arithmetic Collatz specialization t=0 has *all* branches rational and merely imposes residue feasibility; its Galois group is trivial, not C2. Thus assigning the full binary tree symmetry to the ordinary inverse Collatz grammar would confuse formal branch slots with the actual arithmetic automorphism group. Char 0 is used in the common-parameter distinctness argument; no unqualified finite-characteristic analogue is asserted.

Archive joins: [recursive cyclic sheet clocks](https://github.com/eliottcassidy2000/math/blob/8abe0b9bffefcb879865fd10f9788391c922e680/research/shannon-crypto-notes-013-cyclic-wreath-free-coloring-clock.md), [Petersen quintic pair resolvent](https://github.com/eliottcassidy2000/math/blob/8abe0b9bffefcb879865fd10f9788391c922e680/05-knowledge/results/planar_quintic_s5_petersen_resolvent_20261019.md), and [binary-address physical height](https://github.com/eliottcassidy2000/math/commit/16a74da0da4d064d7bbcddc9f1652f600833506b). For the deobfuscation task the operative test is: determine which base fields/leg parameters are reused across parents, and whether independent branch inertia is actually justified. The model says nothing about global absolute shtuka existence or the forward Collatz conjecture.
