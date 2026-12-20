# A Galois cube cannot fit in a Weierstrass cubic: at most two bad abelian pencils

This extends [Weil's quartic two-exception bound](https://github.com/eliottcassidy2000/math/blob/ab5192a3443f692c69123a8dc7b84ce05eb0aa16/research/weil-bsd-pencil-sector-degree-budget-sharp-quartic.md) to *every* abelian Galois coordinate field, and more generally any collection of commuting exceptional-pencil automorphisms. It is a finite-dimensional geometric result relevant after Chapter 15 has obtained a fixed elliptic support point.

Let E:y²=x³+a x+b be nonsingular over Q, P=(x,y), K=Q(x,y), D=[K:Q]. A rational pencil is a nonzero rational linear form ℓ in x,y, up to a scalar. Write e_ℓ=[K:Q(ℓ(P))]. It is ≤3 by intersecting with a line (≤2 for vertical x-pencil). Call a pencil exceptional if e_ℓ>1.

## The mixed difference theorem

Suppose several distinct rational pencil directions admit nonidentity automorphisms σ_i of K which fix their respective pencil values, and these automorphisms commute pairwise. There are at most two such directions. In particular for a point whose coordinate field is Galois abelian, at most two rational pencils are nonprimitive; **any three distinct directions contain a primitive one**, with no dependence on D.

Proof. Put Δ_i=σ_i−1 acting on coordinate vectors P. Since σ_i fixes ℓ_i(P), Δ_i P lies on the nonzero rational direction v_i=ker ℓ_i. It cannot be zero, since x,y generate K. For i≠j,
 
    Δ_i Δ_j P = Δ_j Δ_i P ∈ K v_i ∩ K v_j = 0.

This is the precise hidden cube: all two-dimensional mixed coordinate differences vanish, so on any chosen subset the conjugate coordinate vector is obtained by adding the independent displacements Δ_i P. Write Δ_i P=(u_i,w_i). If there were three nonvertical directions, u_i≠0 for all three. Apply Δ_1Δ_2Δ_3 to y²−x³−ax−b=0. The linear and quadratic parts vanish (each coordinate on the cube is additive), while the cubic part gives

    −6 u_1 u_2 u_3 = 0,

impossible in characteristic zero. There can be only one vertical direction; if it occurs, say u_1=0,w_1≠0, then applying Δ_1Δ_j to the cubic equation forces 2w_1 w_j=0. Thus every other direction is horizontal. There is at most one such distinct direction. This excludes three in every case.

If e_ℓ=3 and K/Q is abelian Galois, the stabilizer of the pencil value is cyclic of order three. Its coordinate orbit comprises all three intersections with a line of rational slope m. Their x-coordinate sum is m² by Vieta. If a second exceptional pencil has a commuting nontrivial automorphism τ, then the mixed difference theorem gives σ^j(Δ_τ x)=Δ_τ x for all j. Applying τ to that rational sum yields 3Δ_τ x=0. The second exceptional pencil must therefore be vertical and has e≤2. The mixed pair identity further forces the first slope to be horizontal. Thus two exceptional triple fibers cannot coexist in this setting, and a triple fiber can coexist with at most one (vertical) double fiber.

Consequently the graph of exceptional directions linked whenever their chosen automorphisms commute has no triangles; a degree-three fiber direction whose full order-three stabilizer is used has neighbors only in the vertical direction. This supplies an exact graph constraint on nonabelian fields as well, provided the selected automorphisms exist. It does not assume all relative degree-three extensions are normal outside the abelian case.

## Consequences for the BSD pencil-sector budget

For abelian Galois K, all exceptional directions have e∈{2,3}; their harmonic sector means are e/D. Using the ordinary ideal-counting or Frobenius mean as in [sparse prime-field rationality](https://github.com/eliottcassidy2000/math/blob/2f6c0970e2af33ade43f1aca999a04075206fc14/research/shannon-bsd-prime-field-rationality-sharp-half-density-and-height-bound.md), the mean over s equally weighted distinct pencils is at most

    (1 + δ/s)/D,

where δ is a bound for total excess Σ(e_i−1):
- gcd(D,6)=1: δ=0;
- 2|D, 3∤D: δ≤min(s,2);
- 3|D, 2∤D: δ≤2;
- 6|D: δ≤3 (for s=1 use δ≤2).

For the last case the permitted exceptional patterns are two doubles, one triple, or one triple plus a vertical double. Thus the crude possible two triples (δ=4) is excluded. At any abelian degree, only two directions can consume extra field degree, independently of how large D is. This complements the all-field collision budget Σ(e_i−1)≤D−1 and the sharper all-field single-triple result of [Neményi](https://github.com/eliottcassidy2000/math/blob/67dead462e304ce657bdba837b35514ce2471286/research/nemenyi-bsd-cubic-pencil-one-exceptional-triple-direction.md).

### Sharp examples

- The quartic two-double bound: (√2,√3) on y²=x³−2x+3. Both coordinate pencils are nonprimitive; all others primitive.
- The sextic triple-plus-double bound: let α be a root of t³−3t−1 (irreducible by the rational root test; discriminant 81, hence its splitting field is cyclic cubic). Take E:y²=x³−3x+1 and P=(α,√2). Then P lies on E, its field is cyclic of degree six, the x pencil has relative degree two and the y pencil relative degree three. The curve is nonsingular since 4(−3)³+27=−81≠0. The two exceptional directions are exactly vertical and horizontal. For s≥2 a menu including them achieves mean (1+3/s)/6. This is a literal 2×3 relational structure, not a coincidence of 6 with a solid count.
- For odd degree three, the same α with rational y=1 on y²=x³−3x (nonsingular) gives a single relative-degree-three horizontal direction, attaining the stated excess bound.

## Archive dictionary

- [Commuting involutions archive](https://github.com/eliottcassidy2000/math/commit/6438efc9c9c44982bd97ab3d965913acc2be716e): a commuting pair corresponds to a geometric parallelogram, whereas three would give a cube; the Weierstrass cubic reads its missing third mixed moment.
- [Prouhet signed three-switch wheel](https://github.com/eliottcassidy2000/math/blob/29db63b8d2a2a56c397d8533150c6b1358ba2304/research/prouhet-signed-seven-wheel-28-board-witness.md): the third alternating difference removes all lower-degree terms. Here its surviving value 6u₁u₂u₃ makes joint gluing impossible.
- [Quadratic torsion archive](https://github.com/eliottcassidy2000/math/commit/696d3b6eb819a4e8832d928ed3f595e313a815ec): distinguish a local quadratic direction from a pair of jointly compatible field symmetries.
- [Symmetric two-lane test](https://github.com/eliottcassidy2000/math/blob/c26614f4ba5a5d728242319c49aa59cd7f9a3243/research/shannon-bsd-nonabelian-frobenius-lanes-symmetric-two-lane-rationality.md): abelian commutation is structurally stronger than a mere set of generating labels.

All algebraic assertions here are unconditional. Their application to actual BSD requires the same extracted support and valid sector comparison in the selected pencils. That transfer and global height argument are not replaced.
