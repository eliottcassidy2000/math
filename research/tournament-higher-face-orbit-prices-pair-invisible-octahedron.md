# Exact higher-face symmetry prices and a pair-invisible octahedron

[Euler's orbit-gcd theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/50f33871a7649bc14d5297272144526b0913c189/research/tournament-correlated-edge-orbit-gcd-exact-cycle-lift.md) prices invariant lifts on edge cycles. This proves an exact extension to higher marked faces for translations, and gives a realization by actual cyclic triples where **all named pair orbit data agree but one marked surface has a different integral price**.

## A single invariant section on the entire weighted coarse complex

Let K be a finite ordered marked complex, replace each vertex i by a fixed labeled finite abelian group A_i, and take transversal fine simplices over the faces of K. A translation subgroup H≤∏ A_i acts, fixing the coarse labels. For a face S, let m_S=|H_S| where H_S is the projection to ∏_(i∈S) A_i. Every orbit of lifts of S has exactly m_S points. Write C^w(K) for the integer chains whose coefficient of S is a multiple of m_S. This is a subcomplex because H_S→H_T is surjective when T⊂S, so m_T divides m_S.

Collapse of the invariant fine chain complex onto the weighted coarse complex has an **integral chain section**. For each oriented face S send the generator m_S[S] to the single orbit sum of the all-zero port tuple in that face. On dropping a vertex its terms map onto the zero orbit of T, with constant multiplicity m_S/m_T. Therefore the alternating signed boundary commutes with this choice, simultaneously on every face:
```
∂ Φ(m_S[S]) = Σ_(T facet of S) ± (m_S/m_T) Φ(m_T[T]).
```
Conversely every invariant chain is an integer combination of full orbit sums, so its projected value lies in the weighted complex. The projection and section give a direct-sum decomposition of complexes into retained weighted state and invariant zero-projection detail. In particular a specified old cycle lifts invariantly over Z **iff** its face coefficients are divisible by the respective m_S. For a primitive oriented manifold fundamental chain with coefficients ±1 the exact scalar price is lcm_S m_S.

This handles genuine lower-face orbit balancing: the zero orbits for all faces form one consistent family. It is not an inference from numerical indices alone. For a more general group, a separate sufficient hypothesis in degree d is transitivity on the fine tuples of **every** supported (d−1)-face. Under that hypothesis choose any Bézout mix of d-face orbits realizing its required coefficient. In the boundary, each lower-face lift has incidence equal to the signed projected incidence divided by the full lower-face tuple count; hence fine balance follows from old balance. This proves Euler's same gcd criterion in degree d under that hypothesis. Translations need no such hypothesis.

## The two incompatible prices on the same marked tournament

Take two old vertices in each of three shores A,B,C. Orient A→B→C→A, and fix any within-shore orientation. Mark exactly the eight triples with one vertex of each shore. Every marked triple is an actual directed triangle, and their complex is the octahedral sphere, the join of three two-point sets. Orient the faces by the checkerboard signs (−1)^(i+j+k) on the three binary vertex labels; their shared-edge boundaries cancel, so this is its primitive integral 2-cycle.

At each old vertex put the same port group U=F₃^r. Give each fiber a fixed translation-invariant tournament orientation (choose one of each pair of opposite nonzero differences), and orient each seam uniformly according to the old tournament. Nothing about the tournament or marked faces varies in the two models. All vertices within a shore use the same shift parameter, and consider:

* Independent: the three shifts (a,b,c) range freely through U³.
* Correlated: the shifts are (a,b,a+b) with (a,b)∈U².

For each pair of named vertices in distinct shores, the projection of either translation group is **the entire same** U², by solving for the missing variable. For each pair within a shore, it is **the identical** diagonal in U². Thus the marked actions on all pair fibers, and all their orbit separations and edge-cycle transport prices, agree exactly. But every marked triangle sees projection size |U|³ in the first model and |U|² in the second. By the integral chain section theorem, the exact price of the **same named fundamental surface** is therefore 3^(3r) versus 3^(2r). The invisible difference persists to any depth. Mix independent and correlated digit coordinates to obtain all intermediate exponents 2r,…,3r while preserving every pair projection as a labeled subgroup.

This example measures symmetry-constrained transport, not the ordinary homology of the fine complex (which is unchanged because the fine complex is unchanged). In particular no edge budget or pairwise Gram can recover the price on the face, even when the complete marked pair actions are available.

## Scope and transfers

- [Gauss's cyclically realizable Pasch trade](https://github.com/eliottcassidy2000/absolute-shtuka/blob/750a33795a1fd207848d5714ceb5472013630058/research/gauss-nine-chart-pasch-trade-in-actual-tournament-cycles.md): its Gram stays fixed while the *set of marked faces* changes. Here the marked faces stay fixed too; only their correlated transport changes. The octahedral carrier avoids the false assumption that all tetrahedral triples can be directed cycles.
- [Recursive Petersen transport](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md): one persistent named local port carries a coherent transport; choosing independent minima per view is not the invariant. Here the compatible zero-orbit family is such a register across all faces.
- [Fivefold integral floor reverse](https://github.com/eliottcassidy2000/math/blob/30023a43ca70e842f18b01613d0ff85711c9a200/research/golden-geodesic-fivefold-integral-floor-reverse-all-factors.md): a coherent mark can remove repeated choice without making every symmetry free. The floor maps keep a global ordered face chart, whereas this section keeps a zero-tuple orbit and charges its full integral multiplicity.
- [Marked arithmetic triangle and moving leg](https://github.com/eliottcassidy2000/math/blob/eff1b9a1d22bb9ed770fdac80e297d96c588a613/research/absolute-shtuka-marked-triangle-cech-defect-frobenius-price.md): an integral price must be attached to the actual named comparison map. The present valuation comes from correlated translations, not from Frobenius, and does not prove the global transport inequality.
