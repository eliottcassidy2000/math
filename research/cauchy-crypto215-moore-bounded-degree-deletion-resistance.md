# Moore graph large bounded-degree deletion: uniform-resistor modulo-27 robustness

Ordered circle 33/223, source 000215 README pinned a9d52cd52f439085d5bcb306a8c318cd258878e9. Extends the earlier [sharp t-edge deletion star law](https://github.com/eliottcassidy2000/math/commit/88cbb473a2abbae94a8ca8a746cb189af3f00a56), rather than repeating it. All degree-57 claims conditional on existence.

Let G be a diameter-two Moore graph of degree d>=3, N=d²+1, x=d−1. Its adjacency satisfies A²+A=(d−1)I+J. On the zero-sum space L^+=( (d+1)I+A )/N. For edge incidence columns b_e put C_ef=b_e^T L^+ b_f. C_ee=2d/N; incident distinct edges have absolute transfer x/N, disjoint edges at most 1/N (triangle/square exclusion implies at most one cross adjacency). Write D for a deleted set and s for its maximum per-vertex deletion degree, NOT its cardinality.

## Unlimited-size degree fence

If H=x²−2xs−2(s−1)(x−1)>0, then G−D stays connected and every remaining edge has effective resistance bounded by

R'_e <= 2d/N + [2s(x²+x−1)]/[N H].

Proof. For a deleted edge f=uv let j be the number of other deleted edges incident with u or v; j<=2(s−1). Each disjoint deleted edge with nonzero transfer has one endpoint in the 2x distinct neighbors of u,v outside {u,v}. These vertices have total deletion degree at most 2xs. The j incident edges already consume j of that budget; no cross edge can be counted twice because G has no triangles or squares. Hence absolute off-diagonal row sum of N C_D is at most j x+(2xs−j) <= 2xs+2(s−1)(x−1). Gershgorin gives 1−λ_max(C_D)>=H/N>0; the rank-update condition proves positive definiteness on the zero-sum space, hence connectivity.

For surviving e let k<=2s count incident deletions. The same neighbor budget gives at most 2xs−k disjoint nonzero transfers. Therefore N²||C_(D,e)||²<=k x²+2xs−k<=2s(x²+x−1). Woodbury gives R'_e=2d/N + C_(e,D)(I−C_D)^(-1) C_(D,e); combining the bounds proves the estimate. No assumption |D|<d is needed.

**Conditional degree 57 conclusion.** N=3250, x=56:
- every deleted matching, of ANY size (including a perfect matching), gives R'<=114/3250+6382/(3250·3024)=0.035726292226...<1/27;
- every deleted graph of maximum degree two (arbitrarily many paths or cycles), including any spanning 2-factor, gives R'<=114/3250+12764/(3250·2802)=0.036478559270...<1/27.
Thus every such residual graph has a modulo-27 orientation certified by UNIFORM unit resistors. The old cardinality-only fence held merely through five arbitrary deleted edges; a degree-two deletion can have up to 3250 edges. The displayed proof does not reach max deletion degree 3, and that is not a counterexample.

For completeness: for odd modulus m, pick zero-sum vertex divergences b congruent to 0 mod m and to residual vertex degrees mod 2. Such a lattice is nonempty (sum degree even), and energy is coercive on zero-sum vectors, so a minimizing b exists. With unit conductances, an edge current I greater than 1 in magnitude is improved by a 2m transfer against it: energy change −4m|I|+4m²R'_e<0 when R'<=1/m. Thus every current lies in [−1,1]. Transform currents to [0,1] by (I+1)/2; divergence is integral because of parity. A fractional cycle can be pushed until at least one edge reaches an endpoint; after removing such cycles an integral-divergence forest cannot contain a nonintegral leaf. Round all edges to ±1 without changing b. This yields the stated orientation. Actual orientability can extend beyond this certificate; see the separate tree-packing work.

## Exact two-matching-edge worst resistance

For a matching D of exactly two edges, the sharp maximal surviving-edge resistance is

2d/N + 2x²/[N(x²+1)].

For d>3 equality iff the two deleted edges touch opposite endpoints of the measured edge, forming a three-edge path. Indeed let a,b be the signed integer transfers N C_(D,e), and γ=N C_(f1,f2) with |γ|<=1. The increment is [x²(a²+b²)+2γab]/[N(x^4−γ²)]. If both deletions touch e, orient them away from its two endpoints and orient e between those endpoints. The transfers are +x,−x and mutual γ=1 (no other cross adjacency), giving the displayed formula. Such a path exists. If exactly one touches e, the increment is at most [x²(x²+1)+2x]/[N(x^4−1)], which is <= the displayed increment since the cross-multiplied difference is x(x−2)(x+1)². Strict for x>2. If neither touches, it is at most 2/[N(x²−1)], strictly smaller for x>=2 (x^4−2x²−1>0). Thus the d=3 Petersen case may have additional equalizers; no claim made about their classification.

Exact replay: 975 Petersen two-deletion/survivor configurations and 2,452,275 Hoffman–Singleton configurations; verified exact rational inequalities and equality witness (6300 maximizing HS triples). HS generated from five pentagons, five pentagrams and cross links j+i k modulo 5, and independently checked its Moore matrix relation. No degree-57 graph was constructed or assumed to exist computationally.

## Newly drawn archive roots
- [October Sumner tree/Petersen K(5,2) dictionary](https://github.com/eliottcassidy2000/math/commit/4bab7df3da066821e4316342310ffcbcb7551a9f): an explicit Petersen comparison of three-edge paths versus stars.
- [Closed-decagon two-block attachment grid / pinned Laplacian inverse](https://github.com/eliottcassidy2000/math/commit/5f25eb5be8dea203a931ca2a86efe55937744de5): here the inverse is the single Moore adjacency polynomial, and named neighbor capacity controls arbitrarily many deletions.
- [December mod-five Laplacian neighborhood shell](https://github.com/eliottcassidy2000/math/commit/93cd98fe7aabbb347bf15be063d88bd9e3978fbc): the same neighborhood rigidity underlies the 2x distinct-neighbor budget, but the current calculation is rational, not a claim about modular code minimum weight.
- Peer [degree-57 tree-packing local deletion fence](https://github.com/eliottcassidy2000/abstract-structures/blob/5639ec7c8d3965f3d19b1850dacaa7133af52990/frontier/moore57-28-tree-packing-local-deletion-fence.md) distinguishes actual tree-packing from unit-resistor sufficiency. Degree rather than total deletions is the useful new external capacity register.

Open: improve the degree-three uniform-resistor bound by exploiting signs of cross transfers (opposite-star cancellation above); use matching structure rather than an indiscriminate row sum. This is not a proof of Moore57 existence or nonexistence.
