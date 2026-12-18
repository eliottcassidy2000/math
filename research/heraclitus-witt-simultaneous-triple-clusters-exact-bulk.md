# Several isolated Witt triples: exact unsaturated bulk coefficient

In the critical three-mark split-plane model, use the normalization of [the sharp one-triple calculation](https://github.com/eliottcassidy2000/math/blob/a01f15c1d95b3c661cc06ec2eef4b43b8515b614/research/frobenius-witt-sharp-triple-cluster-good-slope-factorization.md): primitive degree-<d vector polynomials F with three coordinates over a complete DVR, residue size q, and weight q^(2 v(F(a))) at each named node a. The valuation of a vector is the minimum of its coordinate valuations. Haar measure is normalized on all coefficients, and the all-zero residue class is discarded **without** renormalizing. The integral is the critical slope.

Suppose d is even, there are k≥1 triples at pairwise distinct residue classes, c_i≥1 is the common collision depth of the three pairs in triple i, all remaining nodes are residue-isolated, and r=d−2k>0. Within each triple write its nodes a_i, a_i+π^(c_i)u_i, a_i+π^(c_i)v_i with u_i,v_i,u_i−v_i units. The following is an exact integral over the **bulk sector**: the full residue polynomial f is nonzero, its constant and first divided difference at each triple vanish modulo π, and 1≤ℓ_i<c_i for every valuation ℓ_i of the first divided difference. Write K_j(q) for the slope at j jets and 3j/2 separated nodes. Then the bulk integral is

    K_r(q) ∏_i [(c_i−1) K_2(q) q^(3c_i) − q^(−3)(1−q^(−3(c_i−1)))].

In particular as all depths grow, this gives the lower leading coefficient K_r(q)K_2(q)^k in front of q^(3Σ c_i)∏c_i. This sharpens the prefactor of the [simultaneous lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b3f977893a5a461f30a0ac1b4f04edb27b7bb5eb/sources/frobenius-witt-simultaneous-triple-cluster-derivative-budget.md). It does **not** bound the complementary sectors, assert a full asymptotic, or alter the saturated two-triple result.

## The joint chart does not need three coordinates per triple

Fix f and let I be the isolated nodes where f vanishes, m=|I|. Use Newton coordinates X_i,Y_i,Z_i on the three nodes in triple i, where Y_i and Z_i are Newton divided differences (the second coefficient's valuation is intrinsic to this chosen ordering). The pairs (X_i,Y_i) and the evaluations at I form a split integral surjection: modulo π they prescribe 2k Hermite readings and m distinct simple readings, and 2k+m≤d−1 because f is nonzero. Polynomial CRT proves the rank, and a unit minor permits an integral complement. Conditional on f these named coordinates and the complement are independent and uniform on prescribed residue balls.

Now fix all Y_i, all I readings and the complement, leaving X=(X_i) free and uniform in (πO³)^k. Each Z_i may depend affinely on **every** X_j, with integral coefficients; it need not be a free coordinate. In triple i the three evaluations have the form X_i, X_i+π^(c_i)u_i Y_i, and X_i+π^(c_i)v_i Y_i+π^(2c_i)v_i(v_i−u_i)Z_i. When ℓ_i<c_i, all pairwise differences have valuation h_i=c_i+ℓ_i, even as the X variables vary. For any choice of one of the three evaluated nodes in each triple, simultaneously replacing X_i by that evaluation gives an affine automorphism of the same Haar ball: the matrix is identity modulo π, and the constants are in π. This is the joint independence needed below; it is **not** independence of all the node evaluations.

## Exact Haar factorization for fixed first-derivative depths

In each triple let e_1,e_2,e_3 denote the three evaluation vectors, h the common difference depth, and a_j=v(e_j). At most one a_j exceeds h. The cluster product is the following sum, each summand a function of just one named evaluation:

    q^(6a_1)·1_(a_1<h) + q^(6h)·1_(a_1≥h)
      + Σ_j 1_(a_j>h) [q^(4h+2a_j)−q^(6h)].

Indeed below the common depth all three valuations are equal, and above it the two other valuations equal h. Expand the product of these sums across triples. In each term the joint Haar change of variables from the preceding section makes the selected evaluations independent uniform on πO³; therefore the whole integral factors exactly for the fixed Y depths. For a single triple the resulting factor is the usual three-center integral on πO³, namely q³[C_0 q^(3h)−1] with C_0=(1+q^(−1))³. One can recover it by peeling one common digit: on unrestricted O³ the integral J(h) satisfies J(h)=(1−q^(−3))+q³J(h−1), starting at J(0)=3(1+q^(−1)+q^(−2))−2 for three distinct residue balls. Restriction to πO³ discards the depth-zero contribution and multiplies by q³.

Multiply that factor by the conditional probability (1−q^(−3))q^(−3(ℓ_i−1)) of the Y depth and sum ℓ_i=1,…,c_i−1. Since K_2=(1−q^(−3))C_0, the result per triple is

    q⁶ [(c_i−1) K_2 q^(3c_i) − q^(−3)(1−q^(−3(c_i−1)))].

The geometric sum was independently replayed against the recurrence at 55 (q,c) choices. The expectation for each active isolated node is M=q²+q+1, independently through the same integral chart. Passive isolated nodes contribute 1.

## Sum over f

Writing m=|I|, expand M^m by choosing a subset of active isolated roots with weight M−1 per selected root. For a chosen j-subset, and all k prescribed double roots, the probability over the full coefficient residue space with f≠0 is q^(−3(2k+j))−q^(−3d) for j≤r−1, and zero otherwise. Thus multiplying the residue sum by q^(6k) gives

    Σ_(j=0)^(r−1) binom(3r/2,j) ((M−1)/q³)^j (1−q^(−3(r−j))) = K_r(q).

This absorbs the q⁶ factors, establishing the displayed exact bulk formula. For example at six jets, two triples, and both depths growing, the exhibited lower prefactor is K_2³, not just a positive unspecified constant. At saturation r=0 there is **no** primitive residue class with all prescribed double roots; the sector is empty, in agreement with the additive log behavior in the [saturated four-jet result](https://github.com/eliottcassidy2000/math/blob/728ca5b6c758c891a572cb391041abdbee2dea67/research/frobenius-witt-saturated-two-triples-sharp-additive-slope.md). Deep derivative sectors where ℓ_i≥c_i are excluded from this calculation; controlling them uniformly when several triples compete for the remaining Hermite slots is a separate problem.

The exact factorization is an example of the older [marked arithmetic viewpoint](https://github.com/eliottcassidy2000/math/commit/1e7cc6d8d8a98604ee884355b10f0f2a54eb6861): a choice of one named projection per block may be integrally invertible even when the concatenation of all block data cannot be. No cross-prime gluing, arithmetic height theorem or absolute-shtuka definition is obtained.
