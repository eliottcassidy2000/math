# Two metagraphs for the circular grid, and a third that detects what both forget

Question: What does the circular grid itself encode, and what should count as a move? I changed one assumption at a time: free versus monotone occupation; moving the radius versus holding it fixed; adjacency in the plane versus transfer of an arithmetic factor; actual geometry versus relabelled addresses; one observation versus three simultaneous views. These give different, testable answers rather than one universal circle metagraph.

## 1. Five candidate encodings

* **Free paint**: put a bit on each point of the 1/8 wedge. Independent bits give a cube; the circular shape enters only in the number of slots. This alone is not a geometry-sensitive explanation.
* **Monotone paint**: fill all points coordinatewise below any filled point, and reflect the first-quadrant pattern across the diagonal. The moves are adding/removing exposed corners. This retains the radial cutoff and gives the boundary metagraph of Section 2.
* **Angular order**: connect consecutive points on a fixed circle. This captures the circular drawing but is always a polygon once there are at least three sites in the chosen angular quotient. It erases the independent arithmetic choices.
* **Prime transport**: keep the radius fixed and transfer a Gaussian factor between conjugate slots. The move graph is a product of paths before reflection, with native cause labels on edges. This is the best arithmetic analogue of the tournament tiling cube.
* **Marked readings**: draw two masks as adjacent when a minimal edit changes their addresses but preserves row, column and shell readings. This has a literal six-cell move, Section 4. It is a metagraph of what cannot be seen under those probes, not a path on shells.

## 2. The boundary metagraph and the 3/4 law

Let R be the radius, r=floor(R), and M=r+1. In the nonnegative square of side M lattice sites, keep only sites x^2+y^2<=R^2. A state is a downset in the coordinatewise order, invariant under x↔y; signs give the rest of the disk. Equivalently choose any downset of the closed upper wedge x<=y with the inherited order. This equivalence holds because sorting both coordinates is coordinatewise monotone. Edges toggle a single exposed wedge cell, so diagonal cells toggle once and off-diagonal cells toggle a pair in the quadrant. Its metric is the size of the symmetric difference: remove down to the intersection and then add up to the other ideal. The median is the coordinatewise majority of three ideals. Thus this graph is a rooted, graded, distributive-lattice graph, and its cubes are exactly the sets of simultaneously available independent corner toggles, rather than the whole structure.

As the squared radius passes a shell, new sites form an antichain. Each old ideal spawns exactly 2^b children where b is the number of new wedge sites whose strict predecessors were already present. The old shell count alone fails to determine this branching. The needed information is the exposed frontier.

In the full M×M square without the disk constraint there are 2^M self-transpose Ferrers diagrams. The boundary path from top left to bottom right is a word of M east steps and M south steps. Self-transpose says the last half is the reversed first half with E and S exchanged, so the first M letters are independent bits. Read the first half only, and let e,d be the number of E,S already read. A new E would occupy wedge cell (e,r-d); all wedge cells of the diagram arise exactly this way. The recurrence is therefore: from (0,0) to e+d=M, allow every S and allow E iff
\[
e^2+(r-d)^2\le R^2 .
\]
This computes the order of the boundary metagraph exactly in O(R^2) integer additions (not bit operations). It also makes the address budget an asymptotic theorem rather than a guess.

**Boundary entropy theorem.** Write w=1+floor(sqrt(R^2-r^2)), the number of sites allowed in the top row. Uniformly for large R, the number A(R) of states satisfies
\[
A(R)=2^{r+1}\left(1-2^{-(w+1)}+O(r e^{-c\sqrt r})\right)
\]
for an absolute c>0. At integer radii, A(r)/2^(r+1) tends to **3/4**. Along any sequence with top width tending to infinity the ratio tends to 1.

Proof: in the uniform free prefix, a failure in the top row occurs precisely when the first w+1 steps are all E. For row y=r-j with j>=1, a violation on the wedge can occur only if y>R/sqrt(2), which implies j<r/3. Put x_j=floor(sqrt(R^2-y^2))+1. To violate the row requires x_j<=y and x_j+1 east steps before south step j+1. That entails at least x_j+1 east steps among the first t=x_j+1+j letters, with t<=r+1. Since x_j>sqrt(2rj-j^2)>=2j and t>=sqrt r, a binomial tail is at most exp(-c sqrt r). Sum over the remaining rows. In particular the quarter-disk rule removes asymptotically one in four of the square's symmetric states at integer radii, not an exponential fraction. Almost all of the information available for this **monotone** model is in the frontier, with about R bits; the free-paint model has order R^2 bits. The original disk itself is just one maximal state in either model.

## 3. The prime-transport metagraph at fixed radius

Use integer squared radius n>0 and identify Gaussian lattice points up to quarter-turns (Gaussian units). Write the nonempty-shell factorization
\[
n=2^a\prod_{p\equiv1(4)}p^{e_p}\prod_{q\equiv3(4)}q^{2f_q}.
\]
An inert prime at odd exponent empties the shell. Choose one Gaussian prime pi_p above each split p. Unique factorization writes each oriented point up to unit as (1+i)^a times the real inert factors times the product of pi_p^{j_p} conjugate(pi_p)^{e_p-j_p}. Its address j lives in the box product of {0,...,e_p}. The one-step move of color p sends j_p to j_p±1, multiplying the complex point by pi_p/conjugate(pi_p) or its inverse; the resulting point is still integral exactly when the move stays in the box. Conjugation acts by the global reflection J:j_p→e_p-j_p. Quotient by it to get the closed eighth-wedge metagraph. Parallel prime-colored edges and loops must be retained.

Let b be the number of odd exponents e_p and P=product(e_p+1). Before folding the shell has P vertices (4P actual lattice points). The folded graph has (P+[b=0])/2 vertices. A fixed vertex occurs exactly when b=0, and is on the axis if a is even and the diagonal if a is odd. A reflection-fixed edge occurs exactly when b=1, and becomes a single loop in the quotient. Indeed an edge can meet its mirror as the same unordered edge only when its endpoints are exchanged, so they must agree with the reflecting center in every other coordinate.

**Shortest odd return theorem.** With loops counted as length one, the folded graph is bipartite when b is even, and has odd girth exactly b when b is odd. The product graph has bipartition by sum of coordinates; J preserves parity iff b is even. For odd b an odd return lifts from j to Jj. Their distance is sum |2j_p-e_p|>=b. At the central coordinates choose the two adjacent values in each odd direction and one value in each even direction. Change the b odd coordinates one at a time: the projected path closes and has no repeated interior vertex. This is a sharp marker for when reflection creates an odd cycle that was not in the unfurled product.

Examples:
* n=5: one wedge vertex with a reflection loop.
* n=25: axis point (0,5) and interior (3,4), joined by an edge.
* n=65: (1,8) and (4,7), with parallel colors 5 and 13.
* n=125: two vertices, one loop and one ordinary edge.
* n=1105=5·13·17: a cube folds to K4, with the three color classes the three perfect matchings. The four closed-wedge points are (4,33),(9,32),(12,31),(23,24). The angle-order graph on the four points alone cannot see this wiring.

The radii with a reflected edge are exactly n=p t^2 or 2p t^2, p=1 mod 4 prime, t>=1. This is a complete classification, with no larger bound needed. In contrast the wedge point at n=25 remembers a marked fixed vertex, not a fixed edge. Adding a new split prime adds a cube bit; increasing a previous split exponent lengthens one path. Multiplication by pi and its conjugate embeds the old path at the two ends of the new one. Their overlap is the interior, and there is one new bridging edge not in either image at the first split. Multiplication by 1+i instead rotates by 45 degrees and switches the axis/diagonal wall type without adding any address. This recovers the archived [Gaussian doubling proof](https://github.com/eliottcassidy2000/math/commit/9985d0e6838fe6b39e6726bfac0dde104609ceff).

**Exact and inexact tournament dictionary.** On a squarefree split shell with as many primes as free chords of a fixed Hamiltonian path, assign one different split prime to each chord. This identifies the labelled cube, single-coordinate edits, and global complement of chord bits with named prime transfers and Gaussian conjugation. The path-grid reflection can also be imposed as an abstract permutation of the prime positions. But the Euclidean shell cannot enact that extra permutation in general: any Euclidean isometry preserving a nonempty shell fixes its centroid 0; a rotation has ratio z'/z in Q(i) and finite order, hence is multiplication by ±1 or ±i. Composing a reflection with conjugation reduces to that rotation case. Thus **D4 is the exact geometric symmetry** even when the abstract prime box has many more automorphisms. The dictionary does not descend to tournament isomorphism classes for free. Compare the [archived tournament quarter-fold](https://github.com/eliottcassidy2000/math/commit/d29af70278f7e36179da471a11776ca76d6bef38).

One can keep a spectral reading as well. For the combinatorial path Laplacian on {0,...,e}, eigenvalues are 2−2 cos(pi k/(e+1)) with k=0,...,e, and reflection acts on the k-th eigenvector by (-1)^k. Tensor products give the box spectrum; selecting even sum k gives the J-invariant spectrum. This is the spectrum on the folded graph **with inherited orbit masses and edge multiplicities**, not an unweighted simple graph Laplacian.

For directional geometry, [Kurlberg–Wigman](https://arxiv.org/abs/1501.01995) give the convolution reading of Gaussian shells. The 4k-th angular Fourier coefficient at each nonempty shell, k>=1, is a nonzero ramified phase times geometric-series factors over prime coordinates. No factor can vanish: if a nontrivial power of pi_p/conjugate(pi_p) were a root of unity in Q(i), unique factorization would identify inequivalent primes. Thus no individual nonempty shell has exactly vanishing fourfold harmonics. Furthermore the boundary-weight-adjusted power sums in cos(4theta) recover all wedge angles via Newton identities: cos(4theta) is injective on [0,pi/4], and the known fixed wall contributes only half the usual wedge mass. This illustrates the difference between counting and reconstructing the angular arrangement.

## 4. Three simultaneous readings and a sharp invisible edit

Take wedge masks A={(9,28),(17,32),(23,24)} and B={(9,32),(17,24),(23,28)}. They have exactly the same labelled row totals, column totals, and squared-norm totals. The occupied radii squared are 865,1105,1313 in both. At 1105 the masks select different vertices of the prime-transport K4 from Section 3.

This is not an isolated coincidence. Take three x_i,y_i with y_i^2-x_i^2=D and all x_i<all y_j, with distinct increasing x_i and y_i. The two opposite cyclic matchings select each unordered pair {i,j} exactly once, keeping its squared shell x_i^2+x_j^2+D. D=495 gives (9,24),(17,28),(23,32) via three odd divisor pairs of 495. Scaling gives arbitrarily large invisible edits. The edit is minimal: after canceling common sites, a two-point-versus-two-point edit keeping rows and columns must be the opposite diagonals of a rectangle. The unique smallest squared norm on that rectangle lies on only one side, so its shell reading changes. Thus the first invisible move uses three cells on each side. This is for unconstrained masks; a monotone Ferrers ideal is already determined by its row lengths, and cannot support this move.

The [older fixed-moment Pollock cards](../pollock_gauss_circle_gap_spectrum_20261129/README.md) explain a reader that can distinguish the switched points: it reads the pair product uv alongside the shell u^2+v^2, which reconstructs u and v in one wedge. In those physical cards only positive odd u,v are allowed; the general masks above do not assert that extra guard. The separation between radius, coordinate product, and ownership is structurally the same as counting a tournament's paths without keeping the marked ports.

## 5. What this does to the Gauss circle problem

Putting N(X)=# of all lattice points of norm <=X, the boundary-corrected disk wedge count W(X) over 0<x<y satisfies N(X)=1+8W(X)+4 floor(sqrt X)+4 floor(sqrt(X/2)). The prime boxes give N(X)=1+4 sum_{n<=X, nonempty} product(e_p+1). These are exact projections from the two models. Neither proves the needed cancellation relative to pi X. In particular phase, frontier, and divisor labels disappear when passing to the single radius count, and the angular moments are not the radial error. The [Lester–Wigman paper](https://arxiv.org/abs/2305.03549) is a reference for the sharp circle error question. A constructive next target is a cancellation pairing between different radii that respects the recorded prime or frontier move; counting more states at one radius does not answer it.

Replay: node verify.cjs; node verify_switches.cjs.
