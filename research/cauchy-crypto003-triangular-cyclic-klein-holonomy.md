# Directed triangular face orientations, orientation class, and ternary coloring holonomy

Ordered session 44/223, 000003 overview only (implementation-oriented source; not examined further). Independent topology extending Kaczynski's live cyclic-face law [0f303984](https://github.com/eliottcassidy2000/math/commit/0f303984f52774ef832f5b8386c1ee889966e92b), which handles orientable triangulations.

Let K be a finite connected closed triangulated surface (possibly nonorientable), with each edge incident to two faces. We ask whether one can orient its physical edges so EVERY triangular face is a directed cycle. Any extension by orienting nonedges is a tournament but may have other cyclic/noncyclic triangles; only the named faces are constrained.

**Exact orientation-class criterion.** Choose an arbitrary cyclic boundary direction for each face. On the dual graph put w_e=0 if the two chosen face boundaries traverse their shared edge in opposite directions, 1 if in the same direction. The cochain w represents the orientation character w_1 in H¹(K;F2), since transporting a local surface orientation across a shared edge changes sign precisely when the arbitrary choices agree on that edge. It is closed on the dual two-cells around primal vertices. Changing an arbitrary face choice adds a coboundary. Let l be the dual cochain identically 1 on edges. A fully cyclic orientation exists iff

1. every primal vertex degree is even (so l is closed);
2. [l]=w_1 in H¹(K;F2).

Proof: let f_v∈F2 choose whether to reverse the initially chosen direction on face v. To traverse the physical edge in the SAME direction after this choice, the two bits have xor 1+w_e. So exactly the system δ f=l+w must be solvable. Necessarily l+w is closed; evaluating around a primal vertex says its degree is even. Once closed, solvability iff the cohomology class vanishes, which proves the criterion. Connectivity of the dual implies exactly two choices (global reversal) when it is solvable. Orientable case w_1=0 recovers the peer dual-bipartiteness criterion; on a torus even vertex degrees alone can leave a global parity obstruction.

## Ternary coloring is a second independent holonomy

When all named faces are cyclic, assign a(e)=+1 in F3 along an arrow and −1 against it. Each triangle sum is ±3=0 mod3, making a an edge 1-cocycle. Conversely any F3 edge 1-cocycle nonzero on every edge gives cyclic triangular boundaries (sums of three signs are 0 mod3 precisely if all are the same along the chosen traversal). A proper 3-coloring of the vertices exists iff [a]=0 in H¹(K;F3). If exact, choose potential labels with their differences equal to a; these give three colorings, plus three from global reversal. Conversely a proper 3-coloring gives a cyclic orientation by ordering colors 0→1→2→0, and uniqueness up to global reversal identifies its cochain with ±a. Thus there are exactly six vertex 3-colorings when both obstructions vanish and none when the ternary class is nonzero, even though all faces can be cyclic.

Barycentric subdivision of any triangulated surface admits the dimension coloring 0,1,2 and hence an all-cyclic orientation with zero ternary class. It can therefore remove both obstructions, without implying every coarser surface admits either property.

## Literal Klein bottle examples, including size 24

Triangulate the infinite integer grid with edges in directions e1=(1,0), e2=(0,1), e1+e2=(1,1); each square is split along the latter diagonal. Orient both axial directions positively and the diagonal negatively. Both triangles in every square are cyclic, and their F3 potential on the infinite grid is x+y mod3 (diagonal displacement +2≡−1).

For integers L,m>=3 use translations A:(x,y)->(x+L,y−L) and glide G:(x,y)->(y+m,x+m). Then G² is translation (2m,2m), and G A G^(-1)=A^(-1). The quotient of the plane by A,G is a Klein bottle, with orientable torus double cover from A,G². The action is free: in sum/difference coordinates s=x+y,d=x−y the translations act by (0,2L),(4m,0), and glide by (s+2m,−d), so no odd glide power has a fixed point modulo the translations. All nontrivial translation displacements and glide displacements exceed a length-two grid walk when L,m>=3; the quotient is a simple genuine triangulation (no loops, merged edge directions or face degenerations).

The lattice action preserves the arrow orientation: translation preserves all three directions, glide swaps e1,e2 and fixes the diagonal. Thus the quotient always admits all-face cyclic orientation despite w_1 nonzero. The vertex count is 2Lm (torus count 4Lm, divide by the free involution), edge count 6Lm, face count 4Lm. On translation A the color cocycle has period 0, on glide G period 2m mod3. Thus proper 3-colorability holds iff 3 divides m. If m is not divisible by3 the all-face cyclic orientation cannot descend from a 3-coloring: the ternary obstruction is nontrivial although the orientation obstruction vanishes. In particular L=3,m=4 gives a **24-vertex Klein bottle** with 72 edges, 48 cyclic faces, and NO proper 3-coloring. L=m=3 gives 18 vertices, all cyclic faces and six proper colorings.

For comparison, the ordinary triangular torus with periods (a,0),(0,b), a,b>=3, has the same directed face orientation, with proper coloring iff a,b are both divisible by3. The torus obstruction reads two named periods, whereas the Klein bottle reads essentially the glide. This is a genuine topological difference not a repeated numerical coincidence.

Exact replay: all 36 pairs L,m=3..8, use representatives s∈[0,2m), d∈[0,2L), s≡d mod2; reduce s modulo4m and when s>=2m apply inverse glide changing the sign of d. Form the two triangles per site, check every physical edge orientation, degree6, exact E=3V and F=2V, and propagate ternary labels across the graph. All colorability outcomes agree with m divisibility. No assertion about arbitrary triangulation on the same order.

## Three historical roots and peer
- [Triangular quotient contact deletion bound](https://github.com/eliottcassidy2000/math/commit/1142222164dfcdabfb748eb29808e91d145ac0c9): planar lift obstruction is a different global class from cyclic-face orientability.
- [Exact marked triangular-torus seam count](https://github.com/eliottcassidy2000/math/commit/61279d1c53c65ed9ed77915ccdbf8ab83c4a5e8b): names the actual translation periods; our ternary cochain evaluates on these rather than total sites.
- [Dodecahedral face-gluing pentagon holonomy](https://github.com/eliottcassidy2000/math/commit/45e7e5a50073ae5003c5af4e8fbf8bf19929987d): actual orientation transport across shared face seams is the relevant nonlocal datum.
- [Peer joint cyclic-triangle law](https://github.com/eliottcassidy2000/math/commit/0f303984f52774ef832f5b8386c1ee889966e92b), Slack 1798001071.270599, gives the orientable dual condition and Platonic contrasts. The extra orientation character and ternary class extend it to nonorientable surfaces and distinguish cyclic faces from proper coloring. No Collatz, Pollock, Moore57 or cryptographic implementation theorem follows.
