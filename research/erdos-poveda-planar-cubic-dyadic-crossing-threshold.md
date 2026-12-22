# The missing planar cubic dyadic carry threshold: a four-vertex switch

2026-12-22. We close the b=2 planar case left open in Kaczynski's [planar bipartite pure-radix hardness](https://github.com/eliottcassidy2000/math/blob/a3c4953523b6f602aeaa96eed0adb7df4b5ce2e7/research/kaczynski-planar-bipartite-pure-radix-width-three-hardness.md). This is the weighted balance relaxation of tournament two-port reconstruction, not a claim of realizability by tournament J data or proof of a broader conjecture.

**Theorem.** For pure powers of two, deciding whether a simple directed graph has a nonempty balanced selected-arc subset is NP-complete even when the undirected graph is planar, bipartite, subcubic, the ordinary region interface width is at most three, weights are polynomially bounded, and deleting one named edge leaves a DAG. Thus the first carry degree really is three even with these simultaneous restrictions. Below degree three the earlier monochromatic-cycle criterion applies.

## 1. A cubic planar equal-weight switch (NOT independently transmitting)

Place four vertices a,b,c,d in cyclic order around a disk. The input terminals enter a,b; the output terminals leave c,d. Every arc, including the four cycle-side internal arcs, has the same weight w. Orient the internal edges

    a -> b -> c -> d,
    a -> d.

This is a DAG with all four vertices degree three counting terminal arcs. Denote input bits x,y and output bits X,Y, in order a,b,c,d. With internal bits A,B,C,D for a→b,b→c,c→d,a→d, the equations after dividing by w are

    x=A+D, y+A=B, B=X+C, D+C=Y.

There are exactly seven internal assignments with any feasible boundary word, as the following exhaustive list of 4-bit masks (A least significant) shows:

    00 -> 00 : 0
    01 -> 01 : 6
    01 -> 10 : 2
    10 -> 01 : 7,8
    10 -> 10 : 3
    11 -> 11 : 10

In particular every bit pair admits a lift with X=x,Y=y. For 10 use path a→b→c, for 01 use b→c→d, for 11 use a→d and b→c, for 00 use nothing. In the double-active state we deliberately use a *different routing*, not two disjoint crossed paths. Swapped words are possible, so this is NOT an isolated Boolean equality crossover. Its role is to supply all four required terminal states while remaining subcubic. The independent constraint will come from the unequal outside weights.

The directed drawing can be made x-monotone in a narrow box: a,b are on the input/left side, c,d on the output/right, assign a<b<c<d in the horizontal coordinate while keeping the four vertices in cyclic order. The two long edges a→d,b→c run on the opposite boundary sides; a→b and c→d run near the two ends.

## 2. An independent unequal-weight crossover

Given two distinct powers of two U>V, make a binary split tree on the U-wire, giving N=U/V parallel strands each of weight V, and a reverse merge tree on its output. The two equal-halves rule at each split or merge forces all leaves equal to the corresponding root bit. Draw the N parallel strands going left to right. Send the other V-wire across the N strands, replacing each of its N crossings by the four-vertex equal-weight switch in §1. Each switch has adjacent input terminals and adjacent output terminals, and its two opposite input/output pairs follow the two original crossing strands (rename vertices to match this pairing). The disk is planar with four external ports in alternating wire order, and its internal graph is a DAG, by a left-to-right layout of the strands and switch sequence. Degree never exceeds three, including the two trees.

**Every intended crossing word lifts:** set each U-strand to the U input bit, and every segment of the V-wire to the V input bit. At each switch use its corresponding straight-terminal lift above. Trees reconstruct both roots.

**Every arbitrary lift preserves both separate external bits:** sum conservation over all internal vertices; all internal edges cancel. If x,y are the two external input bits and X,Y the corresponding external output bits, then

    U(x-X)+V(y-Y)=0.

Since U,V are distinct positive numbers and each difference is -1,0,1, both differences must vanish. We never need to know whether internal routes swapped. A zero external word forces no active internal arcs because the gadget is acyclic and weights are positive (use the first active vertex in a topological order). This construction has O(U/V) vertices and arcs. The source reduction has polynomially bounded U/V, so no exponential blow-up.

## 3. Equal outside weight crossover

Scale every source weight by two first so weights are at least two. To cross two wires of equal weight W, split one into two W/2 strands, cross each of those against the undivided W-wire with the unequal crossover in §2 (ratio 2), and merge the two halves. Each unequal box passes its marked input bits to its corresponding output bits. Thus both external equal-weight wires are now independently transmitted. Every correct external word lifts, and zero external word cannot hide a nonzero internal circulation. This is a constant-size subcubic planar DAG gadget. A naive direct equal-weight degree-four replacement would permit the undesired swap; the half-weight detour is what eliminates it.

## 4. Global reduction, including all side restrictions

Use the exact-cover graph compiler in Kaczynski's [first carry degree proof](https://github.com/eliottcassidy2000/math/commit/48d42e97a035db0ceb203def5aaf0075c3b727f7) with b=2. In that construction weights are at most the padded universe size, all vertices have degree at most three, and the sole feedback edge returns from collector to supply. Draw the forward DAG with x-monotone arcs and finitely many transverse pairwise crossings (polynomial many by straight-line drawing after a generic choice of coordinates); draw the return edge outside. All internal vertices are separate. Scale weights by two, then replace each crossing with §2 or §3 as appropriate. Since largest-to-smallest weight ratio is polynomial, the resulting graph has polynomial size. Each box is a planar subcubic forward DAG and its input/output bit relation is exact at the four ports. Therefore balanced subsets project to balanced original subsets, every original subset lifts, and a nonzero new subset cannot project to zero. This last claim follows from the zero-external-word property, not a claimed bijection of internal routings. The sole exterior return edge is still a feedback edge. All weights remain pure powers of two.

Next apply the [width-three wire buffer](https://github.com/eliottcassidy2000/math/commit/52e065c660c36e021afd2844a0c4812b041d0fc0) to every edge: scale by two, split each weight-W wire into two W/2 routes (one direct, one privately subdivided), remerge. The buffer fits a narrow edge strip, is subcubic and forward, and transmits the single bit exactly. Once mixed carry gates are deleted, every old ordinary vertex is isolated in each weight layer, with at most three gate ports, and the buffer's ordinary vertices have at most two. Finally subdivide every edge once (retain weight and orientation), making the graph bipartite and preserving feasibility and degree. After gate deletion each isolated ordinary region is merely expanded by its incident subdivision stubs; the number of distinct gate components touching it is bounded by its prior number of ports, at most three. Former gate-to-gate arcs create only two-port subdivision sites. Removing one high-weight segment at the start of the buffered return wire leaves a DAG: every forward box is already acyclic, and the now broken return wire has no cycle. All constructions preserve simplicity and polynomially bounded weights. A nonempty circulation exists iff the original exact-cover instance has a cover. Membership in NP follows from direct local verification of the binary arc set.

Combined with the existing radix >=3 result, this gives the exact planar bipartite threshold at degree b+1 for every fixed radix b>=2; width <=2 still has the prior polynomial algorithm. Under Euler's planar face-height dictionary, this proves NP-completeness of the intersection of the nested congruence constraints and ordinary difference inequalities even in the dyadic cubic case. Each constraint separately is easy; the required common nonzero lift is the obstruction.

## Fresh archive splices

- [June S16 dyadic-1 tower and lonely-runner mouth](https://github.com/eliottcassidy2000/math/commit/59e34dae8410ca71f3650bb0baedf2ccfbcb3d07) uses Glaisher expansion of a 2^a denomination into 2^a units within one marked odd shell. Our split tree is this action at actual ports; unlike isolated denomination counts, it forces all-or-none bits.
- [Cross-shell Gale tail condition](https://github.com/eliottcassidy2000/math/commit/534e6960ff7698217fe0b14fd8523c7d5a418d49) distinguishes allowed forward reassignment from demanding each degree-resolved row stay fixed. The four-vertex switch likewise uses genuinely different internal routes in the double-active case while its outer marks are retained by a weighted cut.
- [June Erdős 592 bi-dyadic seam](https://github.com/eliottcassidy2000/math/commit/6d98da8e6f05c7e251d969e03e842274141cedbe) singles out the binary valuation grading and the binary subgrid. The missing b=2 geometry is repaired by binary division and the four-vertex routing square, whereas forcing two disjoint crossing paths would create a false obstruction.

This closes the stated finite relaxation problem left open in the preceding proof. It does not resolve Erdős #592, #151, Moore degree 57, or actual tournament split-table realizability.
