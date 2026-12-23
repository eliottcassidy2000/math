# The 2400-root shell is exactly a 5-design; a norm-30 mirror repairs it to 7

2026-12-23. Combine [the even 5-modular rank-16 lattice](https://github.com/eliottcassidy2000/math/commit/d0fe9787395af38d24a70a0cfd5ad0696f4cdcfa), [intrinsic recovery of its ten E8 sheets](https://github.com/eliottcassidy2000/math/commit/be573a37220e08cf0046072de7a85e055d5c4815), and [the positive simplex fusion-frame theorem](https://github.com/eliottcassidy2000/math/commit/01122b48b592b52b68b50e332578d14e331375c4). The following exact design ladder is for these actual lattice directions, not a classification of modular lattices.

Let U_i, i=1,...,10, be the eight-dimensional planes in the positive rank-16 ambient metric. P_i are their orthogonal projections, R_i=2P_i−I. From the peer fusion frame they satisfy

    R_i²=I, R_iR_j+R_jR_i=−2I/9 (i≠j), ΣR_i=0.

Each sheet contains 240 shortest vectors of norm6, normalized to a unit E8 root shell on S^7. The full minimum shell S has 2400 directions, disjointly partitioned into these. The E8 unit roots are a 7-design by direct moments: raw roots are 112 vectors ±e_i±e_j and 128 half-sign vectors of even sign parity, all norm2. For normalized roots the coordinate moments at degrees 2,4,6 are 1/8; 3/80,1/80; 1/64,1/320,1/960 for the respective even exponent patterns (2), (4),(2,2), (6),(4,2),(2,2,2). All mixed odd patterns through degree6 vanish by even sign flips, and all odd total degrees vanish by antipodality. These are precisely the unit-sphere moments.

## 1. An exact Hopf sum-of-squares identity

The nine-dimensional span of the R_i has inner product tr(AB)/16, and its orthonormal basis Γ_j consists of symmetric Clifford generators with Γ_j²=I, Γ_jΓ_l+Γ_lΓ_j=0. Write a_i=xᵗR_i x for a unit x in the ambient positive metric. Since the R_i form a regular simplex of unit operators,

    Σa_i=0,    Σa_i²=(10/9) Σ_(j=1)^9 (xᵗΓ_j x)².

The latter sum of nine squares is exactly 1: diagonalize Γ_9 as diag(I8,−I8), its two equal multiplicity subspaces exchanged by each other Γ_j. In this frame Γ_j has off-diagonal block A_j, orthogonal and with A_jᵗA_l skew for j≠l. For each v∈R8 the eight A_j v are orthogonal of norm ||v||, so for x=(u,v),
    Σ_(j≤8)(2⟨u,A_jv⟩)² + (||u||²−||v||²)²
      =4||u||²||v||²+(||u||²−||v||²)²=1.
Thus p_i=||P_i x||²=(1+a_i)/2 satisfy avg p_i=1/2 and avg p_i²=5/18.

By the E8 second and fourth moments, the full shell has
    E_(w∈S) ⟨x,w⟩² = 1/16,
    E_(w∈S) ⟨x,w⟩⁴ = (3/80)(5/18)=1/96.
These are S^15 moments for every unit x, proving the 5-design by polarization and antipodality.

## 2. Exact sixth defect, including impossibility for signed weights

The E8 sixth moment gives
    E_(w∈S)⟨x,w⟩⁶ − 1/384 = (1/5120) Σ_i a_i³.
This is a homogeneous harmonic sextic after replacing unit x by general x (and the uniform moment by ||x||^6/384): trace R_i=0, ||∇a_i||²=4||x||², so ΔΣa_i³=24||x||²Σa_i=0.

In particular if x∈U_j is unit, then a_j=1 and a_i=−1/9 for every other i by equi-isoclinicity. The defect is exactly
    (1−9/729)/5120 = 1/5184.
Moreover the polynomial F(x)=Σ_i(xᵗR_i x)³ is **constant 80/81 on every point of S**, but its sphere integral is zero (harmonic nonconstant). Therefore there is no degree-six spherical cubature with any real weights on these 2400 sites, even signed weights or unequal antipodal weights. The 5-design is genuinely exact only through degree5.

The bound is sharp in every direction: since Σa_i=0 and Σa_i²=10/9, maximization/minimization of Σa_i³ by Lagrange multipliers has just two distinct coordinate values. If l of the ten coordinates equal the positive value, the cubic sum is proportional to (10−2l)/sqrt(l(10−l)), maximal at l=1, negative extreme at l=9. Both extremes are attained by x in a sheet and x in its orthogonal complement respectively. Hence the largest absolute sixth-moment error is exactly 1/5184. (The norm and zero-sum constraints have nonparallel gradients, so these cover extrema.)

## 3. A mirror shell in the SAME lattice

For the peer metric Q(u,v)=3(||u||²+||v||²)−2⟨Bu,v⟩, BᵗB=BBᵗ=4I with B integral on E8. The orthogonal complement to U_0=graph(0) contains the vectors (Bᵗ e,3e) as e runs through the 240 E8 roots: Q((u,0),(Bᵗe,3e))=0 for all u, and
    Q(Bᵗe,3e)=15 ||e||²=30.
This is an integral scaled E8 copy, whose normalized directions again form a 7-design on the complementary plane. Transport it to each of the ten complements using the peer's transitive lattice name isometries. The choice of transport need not matter for the following moment calculation: each produces a full normalized E8 root design in that plane.

The complement projectors are I−P_i, so a_i changes to −a_i in their moment formula. Their selected 2400 norm-30 directions S' are distinct (different complement planes intersect trivially); they are also disjoint from S, since the original and complement projectors have pairwise angles strictly away from zero. Thus S∪S' has 4800 directions. Its **equal-weight union is a spherical 7-design**: lower moments coincide with the original, while the sextic defects cancel identically. This is a chosen subset of the norm-30 lattice shell, NOT a claim that the entire norm-30 shell equals S'.

No weighting on the doubled 4800 directions can yield degree8 cubature. The degree-eight polynomial G(x)=Σ_i(xᵗR_i x)^4 takes the constant value 1+1/729 on both original and complementary sheet types, since a_i is a simplex vertex or its negative. On the unit S^15, each split rank-eight reflection gives a=2p−1 where p has beta(4,4) density (from the two orthogonal8-dimensional spherical coordinates). Its fourth moment is 3/(9·11)=1/33, so the sphere integral of G is 10/33, unequal to 1+1/729. Direct integration of the density proportional to (1−a²)^3 over −1≤a≤1 gives that same moment. Hence the 4800-direction 7-design cannot advance to degree8 even by signed weighting.

This is the exact high-dimensional counterpart to the old [24+24 Hurwitz/dual-shell seventh-degree repair](hurwitz-24-dual-shell-unique-spherical-seven-cubature.md), together with the [signed octad tight frame](https://github.com/eliottcassidy2000/math/commit/5f6c667cf789fe61882ce64cf910b136c94e6880) and [rank-two Hopf triangle localization](../05-knowledge/results/hopf_rank_two_parity_sheet_localization_20261210.md). The Hopf sum-of-squares here is an explicit Clifford projection identity, not a proof of a Hopf conjecture. The geometry supplies an actual named global positivity and moment model; no claim about absolute arithmetic shtuka follows.
