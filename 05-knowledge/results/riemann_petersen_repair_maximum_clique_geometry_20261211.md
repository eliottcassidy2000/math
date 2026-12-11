# Cheapest elliptic norm repairs are maximum-clique intersections

Start with a nonsingular elliptic quadratic Q on V=F₂^(2m), m≥2, and mark S={x:Q(x)=1}. Its polar form B is symplectic; elliptic means the largest totally singular subspace for Q has dimension m−1. A degree-m quotient norm is usable after deleting all marks in some m-dimensional kernel. Join distinct marks in Γ when B(x,y)=0. At m=2 this is Petersen.

**Graph reconstruction.** Maximum cliques of Γ have size 2^(m−1). The largest intersections of distinct maximum cliques have size 2^(m−2), and are exactly the cheapest deletion sets. Every cheapest deletion set is contained in exactly three maximum cliques. Each maximum clique contains precisely 2(2^(m−1)−1) such repairs, its affine hyperplanes. In particular this graph alone recovers the complete first-step repair system; it does not need coordinates or a tournament orientation.

### Maximum cliques and intersections

Pairwise polar-orthogonal points span a B-isotropic subspace of dimension ≤m. On any such subspace Q is linear, so the marked points form an affine hyperplane when nonempty. Every m-dimensional B-isotropic subspace L has nonzero restriction of Q by ellipticity. Its mark set is a clique of size 2^(m−1) and spans L. These are all the maximum cliques.

Distinct Lagrangians meet in dimension at most m−1. The largest nonempty clique intersections therefore have size 2^(m−2), attained precisely at B-isotropic (m−1)-spaces W on which Q is nonzero. Every such W lies in three Lagrangians: their quotients are the three lines of the symplectic two-space W⊥/W. Its affine marked hyperplane spans W, so no additional maximum clique contains it. Inside a maximal-size clique, an affine hyperplane is exactly the marked part of its linear span, giving the asserted local count.

### Why those are exactly cheapest deletions

Let K have dimension m and let B|K have rank 2s. If Q is nonzero on the polar radical, translation by a radical vector with Q=1 exchanges zeros and ones. Otherwise Q descends to a nonsingular form on a 2s-dimensional quotient, and its signed character sum there is ±2^s: squaring it and changing variables leaves only the zero shift by nondegeneracy. Thus the marked count is 2^(m−1) ± 2^(m−s−1). The case s=0 with Q identically zero is ruled out by ellipticity. The minimum 2^(m−2) occurs exactly for s=1 and a hyperbolic quotient. For an attaining K the radical R has dimension m−2. Its marks are one affine coset x+R, whose linear span W is isotropic of dimension m−1 and has Q(x)=1.

Conversely take such a W, let R=ker(Q|W), and work in the elliptic four-space R⊥/R. (Splitting hyperbolic pairs for the singular R leaves elliptic type, and a singular plane in the quotient would contradict the maximum singular dimension.) The image of W is a marked point x. In that four-space each marked point is uniquely the sum of an unordered pair of the five singular nonzero points. The pair spans a hyperbolic plane, whose only marked vector is x. Its preimage is the unique attaining kernel with deletion set S∩W. Thus the graph intersections give exactly the repairs classified [by the kernel calculation](https://github.com/eliottcassidy2000/math/commit/0f6f8edde0a996f0eaa6f11fdc0e476281dc6ad2), but supply a graph-only recognition rule.

The Lagrangian count is L_m=prod_(i=1)^m(2^i+1): count incidences with nonzero vectors, using one symplectic quotient by a line to obtain L_m=(2^m+1)L_(m−1). Double counting repair incidences gives L_m·2(2^(m−1)−1)/3, hence 10, 270, 10710 repairs in ranks 4, 6, 8. In rank six, the maximum cliques are 135 affine four-sets; each orthogonal marked pair belongs to exactly three of them. The mark graph is undirected, a typed graph in a cross-branch dictionary, not an identification with the tournament metagraph.

### Archive draws

- [Clifford cut/cycle symplectic test](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): distinguish pairwise orthogonality from genuinely maximal isotropic spans.
- [Affine hyperplane lifts](https://github.com/eliottcassidy2000/math/commit/70df0adfc534c0b36c63182d47eaf77b4a1fe37a): track the affine repair and its one-dimension-larger linear span separately.
- [Commuting graphs and clique rank](https://github.com/eliottcassidy2000/math/commit/48cbda1f1e0bd2924a84e1460bf61d6f47ca8fa8): recast a deletion calculation as information intrinsic to the clique geometry.
