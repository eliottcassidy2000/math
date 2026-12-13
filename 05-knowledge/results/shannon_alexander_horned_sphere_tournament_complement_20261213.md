# Alexander's horned sphere and the missing incidence in tournament spectra

[Alexander's original construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) gives an embedded sphere with a nonsimply-connected exterior. The abstract sphere has not changed. Even first homology of the exterior does not reveal the obstruction: Alexander duality for the embedded sphere gives H₁ of the entire complement equal to zero, hence zero on each component. The analogy below is exact about what information is discarded; it does not identify a finite tournament with a wild embedding.

## 1. A finite complement that retains incidence

For a tournament T on V, let K(T) be its complex of transitive subsets, the directed flag complex. The full flag tournaplex of a tournament realizes the whole simplex, as in [Govc–Levi–Smith](https://link.springer.com/article/10.1007/s41468-021-00068-0). For a nontransitive T the transitive complex is a proper subcomplex of its boundary sphere. Take the complement in that boundary, not the full simplex interior:
    U(T)=|∂Δ(V)| \ |K(T)|.

A subset is transitive exactly when it contains no directed triangle. The simplicial Alexander dual therefore has facets V\C for directed triangles C. The geometric complement retracts onto its subdivision: in the barycentric subdivision of the ambient boundary, remove all barycentric coordinates corresponding to faces of K and renormalize those that remain. At least one coordinate remains at a point of the complement; interpolating gives the deformation retraction. The remaining faces are the nonfaces of K in the proper-face poset; complementing V reverses that poset onto the nonempty faces of the dual. In particular the complement is homotopy equivalent to the union of the complementary simplices.

By the nerve lemma, an equivalent complex has one vertex per directed triangle. A family forms a face precisely if the union of the triangle vertex sets does **not** cover V. The directed triangles are the defects; what survives in the complement is how their supports cover the board jointly.

## 2. One reversal leaves the entire histogram unchanged

Use vertices 0,…,4. The out-neighbor sets on the two boards are
    A: {4}, {0,3}, {0,1}, {0,2}, {1,2,3}
    B: {1,4}, {3}, {0,1}, {0,2}, {1,2,3}.
Only the arc 0–1 reverses. On both boards the size-three cyclic count histogram is six zeros and four ones, the size-four histogram is two ones and three twos, and the full board has four directed triangles. Smaller subsets all read zero. This is the **entire histogram of 3-cycle counts at each subset size**, not just the total cyclic triangles or the f-vector.

On A, the complementary edges are 23,13,12,04: a loop plus a disjoint interval. On B they are 24,13,12,04: the path 3–1–2–4–0. Thus one complement is disconnected with a loop and the other is contractible. This also separates the filtered complexes at the bottom of the cycle-count filtration, though equal histograms alone do not say what happens at all the later inclusions.

Ordered-joining both boards to the same sequence of disjoint directed 3-cycles preserves the equality of the full histograms: cross-block triples are never cyclic, so histogram counts convolve. Each added 3-cycle suspends the complement, preserving a reduced-homology separation in shifted degrees. To see the suspension directly in the nerve, adding a disjoint 3-cycle adds a new vertex; all old vertices span a full simplex when that vertex is absent, and the faces containing it are a cone on the old nerve. Gluing these two contractible pieces on the old nerve gives the suspension.

## 3. Exact finite connectivity, and why a marked ambient is needed

Let j=floor((n−1)/3). Any j directed triangles cover at most 3j<n vertices. Hence the nerve contains the full (j−1)-skeleton of its simplex, and is (j−2)-connected whenever that range applies. In particular U(T) is simply connected for every nontransitive tournament on n≥10. This is sharp at every sufficiently large n: use a cyclic triangle when n≡0 mod3, the two-overlapping-cycle order-four board with out-neighbor sets {3},{0},{0,1},{1,2} when n≡1 mod3, and board A above when n≡2 mod3, then join disjoint triples. The base duals are respectively empty, two points, and a circle plus interval. Their first reduced homology after suspension is at j−1, attaining the bound.

Even the scalar density does not force a complement obstruction. For large n the cyclic triangle density approaches the whole interval [0,1/4] **within the contractible-complement class** (apart from the exactly transitive empty case). Keep one universal source. It belongs to no cyclic triangle, so it is a cone vertex of the dual whenever there is a cycle. On the remaining odd-size board take a flip path from a transitive order to a regular cyclic tournament. Its endpoints approach densities 0 and 1/4; one flip changes the number of cyclic triples by at most n−2. The same conclusion at the other parity follows by adding one more universal vertex.

To model Alexander's actual obstruction, mark a fixed 3-dimensional ambient and retain the embedding. A barycentric subdivision of an abstract triangulated sphere is 3-colored by face dimension. Orient its edges cyclically between the three colors, giving all marked faces cyclic, or transitively between them, giving none. Complete any missing arcs to a tournament. The exact same marked tournament can be carried by a homeomorphism to either a tame sphere or Alexander's sphere; no abstract spectrum can distinguish the exteriors.

An exact next readout is a nested sequence of marked exterior neighborhoods and the **maps** on fundamental groups. If decreasing closed neighborhoods have intersection the embedded sphere, their open complements increase to the whole complement. A based loop and any null homotopy have compact image and lie in one sufficiently late stage. Thus the exterior fundamental group is the direct limit of the stage groups with their inclusion maps, not a list of stage counts. This is the fixed-dimensional counterpart of keeping the incidence structure that the unmarked tournament histogram forgets.

## Fixed-dimensional continuation

The [perfect-quotient and five-label transport theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/ae6f198ed0371a0c5143f24a2ea1412b1df31649) makes that next readout exact for Alexander's exterior. In Hatcher's binary commutator system, the finite quotients are precisely finite perfect groups, and every nontrivial loop is separated by a map into a finite alternating group. The exterior cannot act nontrivially by automorphisms of a finite tournament (their groups have odd order), but it acts through A₅ on the relabeling states of a transitive five-vertex tournament. This is marked transport between boards, not an invariant of a single spectral readout.
