# Graphic prime banks: a geometric Hall transition from triangle to pentagon

In the Pollock local-product model, take one squareclass for each graph edge. The primes missed by a group of addresses are then exactly the proper two-colorings of its subgraph. On a generalized Petersen graph with three orbit weights this gives a new threshold: the spokes freeze before either ring exactly when the weight per spoke exceeds a prescribed multiple of the combined ring weights. From the triangular prism to Petersen that multiple is **7 → 31**. On the actual square and hexagonal prisms it is **120/7 → 2016/31**. These are prime-bank rates, not claims about Pollock representation counts.

The [projective principal allocation chain](gauss_pollock_hall_principal_allocation_chain_20261210.md) describes nested tight cuts in general. The [heavy-flat reduction](slack_seminar_pollock_hall_heavy_flat_reduction_20261210.md) uses projective saturation. Here the graph is sparse, the spoke bank is a matching, and literal contraction computes the second stage.

## Graphic realization and the planar cells

Assign independent rational prime classes b_x to the vertices, and use the edge class b_x/b_y at edge xy. For square targets it may equivalently be represented by the positive integer b_x b_y. Distinct winning addresses in that class can be made by multiplying by distinct rational squares (or integer squares with the integral representatives). The binary Frobenius coordinate at x is a color f_x. The edge gets prime supply when f_x=f_y. These equalities are unaffected by adding a common color, so the use of all vertex coordinates rather than their quotient by constants introduces no factor. For a nonempty edge cut J,

    F(J) = 1 − 2^(-r(J))  when (V,J) is bipartite,
         = 1             otherwise,

where r(J)=|V|−number of connected components, including the isolated vertices. Indeed, a prime missing every requested edge must choose opposite colors along each edge. This is impossible on an odd cycle; otherwise every component has precisely two starting colors.

The resulting boundary test on the regular Euclidean cells is literal:

| actual boundary | supply for the whole boundary |
|---|---:|
| triangle of the triangular tiling | 1 |
| square of the square tiling | 7/8 |
| hexagon of the hexagonal tiling | 31/32 |
| pentagonal face of the dodecahedron | 1 |

For the five regular solids use their actual edge graphs, not abstract equal-size address sets. The tetrahedron, octahedron, and icosahedron have triangular faces; the dodecahedron has pentagons. Their full banks reach supply 1. The cube, the square prism, has a bipartite full edge graph on eight vertices and reaches 127/128. With uniform per-edge address demand on any of these five graphs the full-cut rate is exact: split each available bank across its incident edge set, then average the allocation over the edge-transitive symmetry group. This produces an equal allocation of the whole available supply. The square faces and the triangular dual faces therefore give different binary tests even on dual solids.

There is also an odd-power extension of the graphic observation. In the [odd-power Smith color model](gauss_pollock_odd_power_smith_prime_colors_20261210.md), a cyclotomic color with g=gcd(p−1,d) for target x^d gives independent uniform vertex exponents modulo g. Edges are still tested by equality, now in g colors. Thus for weights ρ_g equal to the cyclotomic color densities, the cut availability is exactly

    1 − Σ_g ρ_g χ_(V,J)(g)/g^|V|.

Here χ is the chromatic polynomial; at g=1 the missed mass is zero for any nonempty J. For the single cell C_s the numerator is (g−1)^s+(−1)^s(g−1): the adjacency matrix of the unequal-color relation on g colors has eigenvalues g−1 and −1, and its s-th trace counts the colorings. This explains why the binary odd/even dichotomy does not imply that odd cells exhaust the supply in every color of an odd-power target.

## Spokes as a separate fairness tier

Take G(n,k) with vertices x_i,y_i for i modulo n, outer edges x_i x_(i+1), inner edges y_i y_(i+k), and spokes x_i y_i. Assume n≥3 and gcd(n,k)=1; for even n this makes k odd. Give each outer edge weight u, each inner edge w, and each spoke v, with u,w,v>0. Put U=u+w, and

    σ_n = 1                     if n odd,
          1−2^(-(n−1))          if n even.

The spoke set M has supply S=1−2^(-n). On its missed bank, the spoke constraints are y_i=1−x_i. Substituting these constraints contracts M and turns both remaining edge families into requirements that the x_i colors differ. The quotient is connected; it is bipartite for even n since its generators 1,k are both odd, and has an odd cycle for odd n. Thus the total extra supply after freezing M is exactly 2^(-n)σ_n. This contraction is an equality of conditional prime-bank tests, not a graphical analogy.

**The spokes are the first tier by themselves if and only if**

    v > (2^n−1) U / σ_n.                                      (1)

When (1) holds there are exactly two tiers, with per-address exponents

    spokes: 5(1−2^(-n))/(n v);
    both rings: 5 · 2^(-n) σ_n/(n U).

At equality the full graph ties the spoke cut and freezes in a single tier. For odd n the full graph is also the minimizer throughout the strict subthreshold region.

**Proof.** Normalize the Hall rate by omitting the common factor 5. For a ring subset after freezing the spokes write j for the larger of its two orbit counts. If 1≤j<n, that many edges of one ring are a forest, giving rank at least j in the quotient. Its available fraction of the *original* missed-spoke bank is ≥1−2^(-j)>j/n. The strict inequality follows from 2^j≥j+1≥n/(n−j), with strictness for n≥3. Its fraction of remaining demand is ≤j/n. If j=n, one whole quotient cycle already reaches σ_n, so the same comparison holds, strictly except for the full demand. This proves that after M, both rings freeze together. It also proves that among cuts containing M, no proper augmentation beats both the M cut and the full cut: its supply increment is at least the full marginal rate times its demand increment, and the comparison of weighted averages proves the assertion.

It remains to test cuts not containing M. If no orbit is full, let j<n be the largest orbit count. A subset of a single orbit of size j is a forest, so its supply is >j/n and its fraction of total demand is ≤j/n. Its ratio beats neither the full cut nor any cheaper spoke cut. If a ring is full and n is odd, supply is 1, again worse than the full cut unless the demand is full. If a ring is full and n is even, the supply is at least σ_n and demand is at most (n−1)v+nU. To compare with the spoke rate in the proposed regime, use

    [n σ_n−(n−1)S]v ≥ n S U.

For v≥S U/(2^(-n)σ_n), this holds strictly: substitution reduces it to 2^n−n−1>n σ_n for even n≥4. Thus at or above the threshold the only possible first minimizers are M and full, with equality exactly in (1)'s boundary. Below threshold the full cut beats M, which proves the equivalence even without classifying all competing cuts there for even n. In the odd case the other comparisons already exclude any lower cut, so the full cut wins below threshold. This proves the claimed phase change.

## Degree two to degree three, keeping the geometry

For n=3,k=1 the cycle C_3 (the degree-two Moore graph at diameter one) appears twice in the triangular prism. It closes all binary prime banks as soon as either triangular face is tested. For n=5,k=2 the outer ring is C_5 (the degree-two Moore graph at diameter two), and the new cubic graph is the degree-three diameter-two Moore graph, Petersen. Its outer ring plus spokes retain an actual pentagon with five extra directions, while the inner pentagram supplies the complementary cycle **after contraction**: the quotient ring edges are literally the two complementary five-cycles in K_5. In the 3-case, by contrast, the two quotient triangles have identical edge tests. This duplicate-versus-complement distinction is lost in a count of directions alone.

The Petersen graph is also the antipodal edge graph of the regular dodecahedron (the hemi-dodecahedron), so the odd cycles have an independent polyhedral realization. Its dual picture uses the icosahedron. Compare the classical [Coxeter construction of the five inscribed cubes and reciprocal octahedra](https://roice3.org/ruen/1940_Regular_and_Semi-Regular_Polytopes_I.pdf#page=18) and the repository's [signed-triple / five-cube synthesis](https://github.com/eliottcassidy2000/math/commit/5a568890). The square and hexagonal tiling boundaries give the even controls via G(4,1) (the cube) and G(6,1) (the hexagonal prism). This is a phase comparison on these graphs, not a new classification of Moore graphs and not an identification of different crystalline Frobenius operators.

| ring cell and cubic board | threshold for v/(u+w) |
|---|---:|
| triangle, G(3,1) | 7 |
| square, G(4,1) | 120/7 |
| pentagon, G(5,2) | 31 |
| hexagon, G(6,1) | 2016/31 |

For example, if every ring edge has weight 1, Petersen's spokes first freeze alone at the integer weight v=63, not v=62. The new arithmetic feature here is the difference between a ring exhausting the entire binary supply and a matching exposing a residual ring test. This differs from the project's signed triples (2,−5,3) and (−1,5,−7): those are integral shift operators, whereas the present edge readings are actual binary differences. The common lesson is to keep the local reading before projecting to a numerical capacity; there is no claimed conjugacy.

Exact replay: 299,516 nonempty edge cuts across the four displayed boards. Checked the threshold inequalities at both extreme ratios u/(u+w)=0,1 and on the spoke-dominant ray, so linearity covers every intermediate ratio above threshold. Checked the post-contraction inequality independently on all 5,440 cuts containing the spoke set.

Next: in the odd-power setting spoke nonavailability imposes `y_i ≠ x_i`, not a unique complementary color. This leaves g(g−1) ordered pair states on each contracted vertex. A weighted coloring/transfer calculation at g=3 would test whether the square-only two-tier theorem survives or breaks, without importing binary contractions into a nonbinary prime color.
