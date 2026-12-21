# The polarized triple-clock recovers its three elliptic axes

This continues [the marked A₂ gluing calculation](https://github.com/eliottcassidy2000/math/blob/9c021c43e88ef7d7a7a15d5a375339ad85e2ea40/research/hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md). The elliptic square is the odd-cover phenomenon in [Lange–Ortega](https://arxiv.org/abs/1601.04082). This note assumes the complex polarized surface (P,λ)=(E², [[2,−1],[−1,2]]) and identifies its axes without choosing a cover or remembering its deck group.

## A three-coordinate degree identity

For an elliptic subgroup B of P, let f,g:B→E be the two projections of its inclusion. With degree zero for the zero map,
```
deg(λ|B as a line bundle) = deg f + deg g + deg(f−g).
```
Indeed the Q-matrix is the sum of the Gram matrices for the rows (1,0), (0,1), and (1,−1). Equivalently the polarization is the sum of the pullbacks of the degree-one polarization of E along the three maps. These three degree readings are permuted by the integral symmetries of the marked triangle. If any map vanishes, the subgroup is one of E×0, 0×E, or the diagonal and has degree 2. Otherwise all three degree readings are positive. In particular degree 2 identifies exactly three axes, for every complex E, including the CM cases.

## Low-degree census, up to equality of embedded subgroups

For degrees 3, 4 or 5 with no coordinate zero at least one degree is 1. Permute the three readings to put a selected degree-one map first, identify B with E by that projection, and write the subgroup as the graph of α∈End(E). The other degrees are N(α) and N(1−α); their difference gives Tr(α)=1+N(α)−N(1−α). The counts are:
```
degree   sorted degree triple    necessary and sufficient End(E)     number
  2          0,1,1               any                                   3
  3          1,1,1               Z[(1+√−3)/2]                          2
  4          1,1,2               Z[i]                                  6
  5          1,1,3               Z[(1+√−3)/2]                          6
  5          1,2,2               Z[(1+√−7)/2]                          6
```
For (1,1,1), the normalized solutions are the two roots of T²−T+1. For (1,1,2) fix the location of the 2, and order the remaining two positions by a fixed symmetry; the normalized roots are ±i. For (1,1,3) use the same scheme, with the two roots of T²+T+1. For (1,2,2) fix the location of the 1; the two roots satisfy T²−T+2. These quadratics generate the full rings of integers of their respective fields, so a proper order in the same field does not qualify. In each of the last three cases there are three locations for the exceptional degree and exactly two embedded graphs at each. This counts subgroups through the origin, not their translates.

## The torsion seam recovers the deck action

Every polarized origin-preserving automorphism permutes the three minimal axes. An automorphism fixing all three is a common scalar in Aut(E): the first two axes make it diagonal, and the diagonal axis makes the two scalars equal. The subgroup permuting the oriented vectors e₁,e₂,−e₁−e₂ gives a section S₃, commuting with the scalars, so Aut(P,λ)=Aut(E)×S₃. On ker λ={(u,−u):u∈E[3]}, this S₃ acts by sign (one 3-cycle and one transposition suffice to check it). Hence the seam-fixing kernel is exactly {(sgn(π),π):π∈S₃}; no other scalar acts trivially on E[3], since for a nonidentity unit v the endomorphism v−1 has degree at most 4.

Thus the elliptic square with polarization recovers the unordered reflection axes, and the torsion seam distinguishes the two possible lifts of the permutation action up to a scalar sign. The cyclic-three orientation still has two choices: orienting the recovered triangle as a tournament keeps exactly its cyclic permutations, whereas forgetting arrows retains all six permutations. Here the triangular/hexagonal lattice is literal; the degree-four square CM case and the two degree-five cases are exact extra low-degree subgroups, not a claim about the 24-phase chart's arithmetic model, Riesel numbers, or the existence of degree-57 Moore graphs.
