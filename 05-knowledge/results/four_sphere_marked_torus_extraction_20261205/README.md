# Marked torus fillings to facets: Khovanov four-sphere extraction checkpoint

Primary source: [Exotic four-spheres detected by Khovanov homology, December 4](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026/paper.pdf). This is **not** a closed exotic four-sphere triangulation; the files below are genuine source-linked pieces, framing data and independent controls. The earlier [six-arc Pachner translation](../smooth4_poincare_pachner_tournament_20261205/README.md) applies once a closed simplicial manifold is obtained. In particular neither an equality of homology, nor an unmarked gluing map, identifies the desired exotic smooth object.

[Download the generated facet lists and code](marked-torus-filling-pieces.zip).

## 1. Selection and frozen geometry

The target is (X_i) of Theorems 1.1–1.2, with the polygon-0 core. For a fully named family member, choose the first pair of the paper's admissible sequence in Proposition 3.3, keeping the paper's signs in Tables 1–2. The proof selects the sequence existentially by congruences and nonvanishing conditions. No literal primes for that first pair are specified in the source. The companion specimens (p=5,7,11) in the bundle below are only local calibration examples, **not** claims that the detector applies at those primes.

There are two cuts, with different obligations.

- The homotopy cut has exterior (W_i) made from core (O), knot bars (03,12), the product bar (45) and cable bar (67). The four slope-marked disks cap the meridians (m₀, …, m₃). Theorem 2.2 identifies this ordered peripheral tuple with a free basis and kills the fiber generators in the exterior. The all-unit filling gives trivial fundamental group and Euler characteristic 2; the argument does not use the smooth detector.
- The detecting cut has the *same closures*: keep caps with their bars and collars on the (Z) side of (Y). On this side one transports the normally framed core (C_0) to a slot/page. A surface tagged in the cap may test the glued manifold; it is not a nontrivial flat representation on the simply-connected closed manifold.

Explicit piece program: core is the four-holed sphere bundle over pants with positive half-twist of (p,q) and positive full twist of (q,y), plus the corner attachment of slope (x_7+2x_0). The marked annular deletions of the punctured torus in bar 45 are on curves intersecting once. Bar 67 must extend the exceptional slopes (2x_{10}-x_6) and (2x_{11}-x_7). Knot bar (03) (respectively (12)) is (S^1) times (H(K(p_{i1}))) (respectively (H(K(p_{i2})))); the knot exterior is joined to a boundary 1-handle and the markings must use the self pair and longitude commutator in (2.6). The satellite splice joins the Figure 4 crossing-circle torus to (E(T(2,p))) by (μ_J = λ_T, λ_J = μ_T). Match/shear twists still use the full source table, not a reconstruction from abstract H1.

## 2. Facets and peripheral data actually emitted and checked

`python caps.py out` uses only the standard library. It emits four literal lists of 4-simplices, not just four abstract pieces:

| Polygon | Cap facets | Cap plus collar facets | Outer tetrahedra |
|---|---:|---:|---:|
| 0 | 1,296 | 3,888 | 648 |
| 1 | 1,296 | 3,888 | 648 |
| 2 | 972 | 2,916 | 486 |
| 3 | 648 | 1,944 | 324 |
| **Total** | **4,212** | **12,636** | **2,106** |

The cap is the staircase product of the triangulated torus (C_3 ×  C_3) and a marked disk; inside the collar the fixed torus grid is transported in the indicated successive bases. The lists retain the outer meridian, two fiber loops, transport matrices, an oriented core and a disjoint oppositely oriented parallel, together with the product normal framing. Polygon 1 uses auxiliary section changes as transport stages, **not** as new paper slots. The four signed return products are literally (I) in (SL₂(ℤ)). The code checks integral cancellation of the tagged torus chain, orientability and exposed ridges, the (T^3) boundary Betti numbers, mod-two absolute Betti ((1,2,1,0,0)) and relative Betti ((0,0,1,2,1)). The product construction, rather than Betti numbers, identifies the PL piece.

`relative_glue.py` requires explicit boundary vertex maps; it verifies them as simplicial identifications, retains the marked core in the assembled sparse tournament lists, and has a finite (T^2 ×  S^2) double control (3,888 facets, Betti ((1,2,2,2,1))). This is an assembly check for a provided simplicial exterior, not a replacement for that exterior or a certification of a framing from homology alone. Gluing to the real exterior will require common subdivision with its boundary.

`link.py` constructs an oriented model of Figure 4 directly as a four-plat: top caps 12 and 34, bottom caps 14 and 23, four half-twists on strands 23, and the added crossing circle over/under strands 12. It emits tetrahedron pairings **and peripheral curves** for the link exterior (7 ideal tetrahedra) and for three torus-knot companion template exteriors. The initial code uses the SnapPy/Spherogram positive braid convention. The linking number is zero, the individual components have unknot-exterior controls, and the slope ((1,-n)) on the marked crossing-circle cusp matches the numbered plat with (n) additional full twists for three tested (n). SnapPy's census identification `L7a4` and isometries are cross-checks, not the definition of the input or a formal proof of identification. No cusp has been spliced by replacing the meridian-longitude exchange with a homology-only or orientation-blind operation.

## 3. What “link the detector to this board” requires

The desired output is a tuple ((K,{ι_j},C_0,
u_0,eta)). It consists of the closed facet list, relative cap embeddings in the correct labeling, the core and framing, and a checked relative PL identification (η) with the paper's marked construction. A marked triangulation of the exterior plus each simplicial cap gluing supplies (η). The gluing identification must preserve actual pages, interfaces and framing when proving this, not merely homology classes. In dimension four smoothing compatibility gives the needed diffeomorphism.

Once that tuple is available, the exact obstruction on the board follows from the manuscript without computing a new analytic invariant: take the oriented, product-framed core and its opposite parallel in the indicated cap. The map used in Theorems 1.2, 10.6 and 13.1 takes (j) paired copies to (t₀ʲ), with these classes linearly independent. The standard sphere's ordinary skein lasagna module is only the vacuum line. A Pachner path to the standard board would yield a PL equivalence, hence a diffeomorphism, hence isomorphic ordinary skein lasagna modules, a contradiction. This is a proof of what the binding certificate would give, not a certificate that has already been obtained.

The unperformed operations are concrete: (a) compactify the ideal tetrahedra *with* the peripheral normal curves, align the two cusp triangulations and implement the marked splice; (b) attach the boundary handle to form (H(K)) and mark its two self curves, external curve and torus products; (c) triangulate the core bundle, its corner piece and the two remaining bars with exactly the stated attachments; (d) run common subdivisions and check the two cuts on one closed complex; (e) produce an admissibility record for explicit knot parameters. An unmarked ideal-to-finite routine was tested but deliberately not substituted for (a), since it does not by itself return the marked curve transport.

## 4. All fifteen sections as interfaces on the marked board

This is a translation of proof *obligations*, not a claim to have computed the derived complexes. Finite geometric input does not imply the untruncated state spaces are finite. The prior [detailed reading map](../four_sphere_gluing_counterexamples_20261205/README.md) records the mathematics behind each interface.

| Section | Structure to retain in our model | Verified here / not yet implemented |
|---|---|---|
| 1 | Closed board, cap core, normal framing, empty label and pair multiplicity; the theorem's exact readout | Tagged cap model emitted. No closed witness. |
| 2 | Core, two decompositions, oriented labeled incidence, integral torus matrices, based meridian words | Four product returns and cap pieces checked. Exterior groups identified by source theorem, not extracted from facets. |
| 3 | Satellite raw diagram; peripheral slopes; active color, field, pin and cuff sidecars | Link/companion pairings emitted. Splice/marking and explicit admissibility record pending. The independent degree-36 check lives in the earlier branch computation. |
| 4 | Orientation-paired filling operator (t=mathrm{tr}(G)^2/det G) on a cut | Tagged pair emitted; operator formula theoretical. |
| 5 | Filtration by width, then signed charge sectors; retain relative degree and word tests | A guard against admitting reductions based only on ordinary board adjacency; no software sweep. |
| 6 | Marked affine graph of tori, with the specific vacuum-preserving forward map and denominator changes | Design needs explicit simplicial pages and proof of transported localization. |
| 7 | Annular arc-group heart plus derived morphisms; keep grading and invariant-sector conditions | Cannot encode just the ordinary character values. No derived implementation. |
| 8 | Jets with translation; handle filtrations and relative connectivity over the boundary algebras | Markings must support both the classical and derived comparisons. |
| 9 | Two-sided cable actions and signed evaluation | Reversing a binary arrow is not a substitute for its bar resolution. |
| 10 | Joint localization at first trace derivatives; first scalar injection | Keep matched arc coordinates and grading; no numeric equality of heights can certify this. |
| 11 | Two-node sweep, relative cofiber bound after derived testing | Needs genuine relative sewing; a nonnegative degree check on isolated blocks is insufficient. |
| 12 | Peripheral translation detecting non-vacuum horizontal classes | Guard for degree-zero output; not a facet-count invariant. |
| 13 | Restore omitted seam, positive sector, class-to-monomial calibration | This is the final binding check for the marked cap pair. |
| 14 | Separate versus colliding colors; project to per-color neutrality before collision | Multi-color extension, not required for the closed one-color example. |
| 15 | Integral reduction, profile tests and specialization of the vacuum class | Relevant when transferring to the companion connected-sum results; preserve more than a mod-two signature. |

For the [Yamabe companion](https://github.com/openai/math/blob/main/preprints/The-exact-Yamabe-invariant-of-an-exotic-four-sphere-December-4-2026/paper.pdf) there is a **separate** candidate with no existential prime choices: the marked (X) in its §4, del Pezzo truncation, bars A/B/C/D′, and four base-circle meridians. Its detector is the monopole degree of Theorem 10.3 and subsequent curvature argument (the [Lean headline](https://github.com/openai/math/blob/main/lean/OAI/Geometry/SmoothPoincare.lean) imports the Yamabe branch). Its eight-seam circuit table is not this paper's table and cannot supply the missing exterior for these tagged cap pieces.
