# The nonzero wild branch accepts a marked seed with probability 1/31

2026-12-12. [Weil's mixed zero-read chart](https://github.com/eliottcassidy2000/math/commit/18b23158b3b6e6f14d020a614e6b1683307a9351) gives 1/217 for a marked seed; [Cauchy](https://github.com/eliottcassidy2000/math/commit/d9835f1b3683baec3de6ecbafb807cd594a59841) shows how the balance conditions of two such seeds couple. The nonzero branch has a different exact joint law. With six missing pairs and fixed representative block, normalize the equation to X−X²=Y. In the quotient four-space assume the binary target is the identity; the binary balance port may be arbitrary. There are twelve binary seeds. A Haar target lifts any specified seed with probability **1/31** and lifts *at least one* with probability **6/31**. Almost surely, whenever one lifts, exactly two do, of complementary quotient seeds, with one integral lift each. There is no balance-port penalty.

## Reduce to an alternating four-space

Split off a symplectic plane with basis e,f, e the balance vector. Write W for its perpendicular. A balanced admissible X is described by a self-adjoint alternating operator T on W and a port k∈W, with Xe=0, Xf=k and Xw=Tw+⟨w,k⟩e. Thus
```
              X−X² corresponds to (L,h)=(T−T²,(I−T)k).
```
On this branch T has binary minimal polynomial z²+z+1: it is annihilated by that irreducible polynomial and conversely that equation is the binary target I. In particular I−T is invertible. Once T lifts, k is prescribed uniquely by h and has the prescribed binary value. This removes the port from the lift test rather than imposing another independent condition on it.

On W use standard hyperbolic coordinates. The admissible four-space operators form a free rank-six lattice ℒ: their matrices are
```
 T=[P B; C Pᵀ],    B=bJ, C=cJ,    J=[0 1; −1 0].
```
The two-by-two Cayley–Hamilton identity gives T²−τT+σI=0, with τ=tr P, σ=det P+bc. Over F₂ the identity branch has τ=σ=1. There are twelve such operators: two choices of the first diagonal bit and six assignments of the four off-diagonal bits for which the sum of the two independent binary products is one. Adding I pairs them into six distinct nonscalar directions in ℒ/(I), a five-dimensional binary space.

## A complete single-direction test, including finite precision

Write L=cI+2^j Z for j≥1 if L is nonscalar, taking the first nonzero direction of its class modulo scalars. Normalize Z by any integral scalar complement so its binary class is nonzero. Any lift T must commute with L, so it commutes with Z. Modulo 2 an admissible operator commuting with the irreducible seed is in span(I,T̄): over F₄ that seed has two distinct eigenspaces, each a symplectic plane, and an admissible operator on either plane is scalar. Hence the binary direction of Z must be the prescribed seed's scalar class. Conversely, if it is, a scalar translate of Z is an admissible integral matrix with the right reduction that commutes with L. The [linear descent test](lagrange_wild_schur_nonzero_linear_descent_and_delayed_obstruction_20261212.md) then gives a root. This reasoning uses the actual first nonscalar digit, not the first nonzero scalar digit.

Uniqueness for nonscalar L follows because its admissible centralizer over Q₂ is span(I,L), hence commutative. Indeed, if its reduced quadratic has distinct roots, over the algebraic closure its two eigenspaces are symplectic planes. If the root is repeated and L is nonscalar, subtract it to get a rank-two square-zero operator (rank is even and the square-zero bound is two). Its image is Lagrangian. In hyperbolic coordinates it is [0 B;0 0] with B invertible skew. Commuting forces C=0 and PB=BPᵀ, so P is scalar in dimension two and the upper alternating block is a multiple of B. In either case commuting roots with the same seed are equal: subtract their equations and use the unit factor I−T−T'. If L is exactly scalar, all twelve seeds lift by the same linear test; this is Haar-null.

At finite precision N the criterion is identical if j<N. Necessity follows by dividing the commutator by 2^j and reducing once; sufficiency follows by selecting an integral representative with the same first direction. If L is scalar modulo 2^N, all seeds lift modulo 2^N by selecting an exactly scalar representative. Thus the decision is made at the first nonscalar digit and never changes again on this branch.

## Haar law

Conditional on L mod 2 being I, its five nonscalar coordinates are independent Haar even 2-adics. The first nonzero binary direction is uniform over 2⁵−1=31 choices. One marked seed requires one direction; any seed requires one of six directions. At precision N the exact marked success probability is
```
 32^(−(N−1)) + (1−32^(−(N−1)))/31,
```
and the any-seed formula replaces 1/31 by 6/31. The first term is the branch where no nonscalar direction is visible yet. For a fixed direction, the two quotient roots are T and I−T. Their balance ports are independently determined by the same h through the invertible port equations; their full balanced matrices need not be complementary operators. This is the 2-adic weighted twin-return chart, not the ±1 palette or an absolute-shtuka construction.
