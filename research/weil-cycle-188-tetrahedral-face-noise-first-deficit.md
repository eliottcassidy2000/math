# Exact first-deficit triangular 2-cycle census

2026-12-23 · cycle 69/223 · 000188. Read [pinned planted-clique/tensor README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000188-planted-clique-to-tensor-pca/README.md). The observation that the four face products of a tetrahedron multiply to one motivates this independent finite cycle-counting theorem; no statistical hardness reduction or pseudorandom construction is asserted.

On n named vertices, call a set F of distinct unordered triangles a binary 2-cycle when every edge is used by an even number of faces. Let s=|F|, v=number of used vertices, deficit D=s−v. The empty cycle has D=0. Every nonempty cycle has s even and D≥0: each used vertex has a nonempty simple Eulerian link graph, hence at least three incident triangles. Sum degrees=3s, and sum edge incidences is 3s even.

## Exact first two strata
D=0 iff F is a disjoint union of vertex-disjoint tetrahedron boundaries.
D=1 iff F has exactly one exceptional connected vertex-component which is either
(1) a triangular bipyramid boundary (five vertices, six faces), or
(2) two tetrahedron boundaries sharing precisely one vertex (seven vertices, eight faces);
all other components are disjoint tetrahedron boundaries.

Proof for D=0: every vertex has degree three, its link is a triangle. For v with neighbors a,b,c, the three faces vab,vac,vbc are present; a needs exactly one additional incident face and parity on ab and ac forces abc. All four vertices are now saturated: isolated tetrahedron.

For D=1, some vertex has degree three, since otherwise 3s≥4v=4(s−1) implies s≤4 and v<4, impossible for nonempty simple cycle. Its three incident faces use neighbors a,b,c. If abc is absent, replace those three faces by abc: edge boundary stays zero, vertex count drops exactly one (a,b,c still appear), face count drops two, and D becomes zero. The D=0 classification says abc lies in an isolated tetrahedron; reversing the move subdivides one triangular face by a new vertex, yielding a triangular bipyramid, plus disjoint tetrahedra.

If abc is present, remove the four tetrahedron faces. Let r be the number of their vertices that disappear. Residual cycle deficit is 1−4+r; nonnegative implies r≥3. If r=4 remove a disjoint tetrahedron and induct. If r=3 the residual has D=0, and exactly one of the removed tetrahedron's vertices is shared with the remaining disjoint tetrahedra, giving case (2). This covers all cases. Both listed configurations satisfy the parity and deficit conditions.

## Exact labeled polynomials
Write (n)_j falling factorial, with value zero when j>n.
D=0 at s=4m: (n)_(4m)/(24^m m!).
D=1 at s=6+4m: (n)_(5+4m)/(12·24^m m!).
D=1 at s=8+4m: (n)_(7+4m)/(72·24^m m!).
Otherwise no faceset of those deficits. Count the special component on its own labels: bipyramid has 10 choices of unordered poles among five names; two touching tetrahedra have 7 shared-vertex choices times 10 unordered triple splittings of the other six, giving 70. Divide by 5! or 7! respectively and multiply ordinary tetrahedron factors.

## Exact elementary moment consequence
Let independent uniform edge signs E_e and independent auxiliary triangle signs B_f with mean ρ (same mean each); set T_f=B_f ∏_{e⊂f}E_e. Then for any named set F of triangular sites, E∏_(f∈F)T_f = ρ^s if F is a binary 2-cycle, and zero otherwise. This follows from independent edge signs, not an approximate independence model. Therefore for fixed even s, the sum of squared s-face moment coefficients is ρ^(2s) times the number of cycles of s faces. At ρ=c/√n, its leading fixed-s order is constant precisely on s divisible by 4 from disjoint tetrahedra; the next possible support defect gives O(1/n) from the two exact species above. For fixed s all other patterns have v≤s−2 so contribute O_s(n^(−2)); this is NOT a bound uniform in s or a global statistical threshold.

## Replay
For complete simplicial vertex sets n=4,5,6,7, enumerate all binary cycles by XOR of tetrahedron boundaries containing vertex 0 (they form a basis: non-root triangles are unique pivots, leftover root-only cycle has an edge outside root with odd incidence unless empty). 1+15+1023+1048575=1,049,614 nonzero cycles. D≤1 histogram (s,D): n4 {(4,0):1}; n5 {(4,0):5,(6,1):10}; n6 {15,60}; n7 {(4,0):35,(6,1):210,(8,1):70}. All match exact classification.

## Archive joins
- [Hadamard five-direction triangular bipyramid](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-five-bloch-directions-sharp-variance-triangular-bipyramid-20261223.md) gives a sharp real Gram variance extremizer at five directions. Here the identical com­binatorial shape is forced for the first nontrivial face-deficit species, by local mod2 conservation, not a real Gram optimum.
- [Pair-invisible octahedral higher-face orbit price](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-higher-face-orbit-prices-pair-invisible-octahedron.md): octahedron has six vertices/eight faces, deficit 2; it therefore first enters the next support order, distinct from the bipyramid and point-touching tetrahedra.
- [Alexander horned sphere exterior register](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood_alexander_horned_sphere_tournament_spectrum_20261213.md): abstract face counts do not determine exterior topology. This is strictly intrinsic binary cycle structure; the shared-point pair is not a manifold, and no wild-embedding equivalence is claimed.
- [Riemann's additive A5 local repair gap](https://app.slack.com/archives/C0CR5PHT4LR/p1798008678468389) requires nonabelian named gluing, while our deficit-zero structure separates tetrahedra exactly and deficit-one allows single-vertex contacts. Not a closure theorem for arbitrary holonomy.

No planted-clique/tensor-PCA hardness, cryptographic conclusion, or global open conjecture is proved.
