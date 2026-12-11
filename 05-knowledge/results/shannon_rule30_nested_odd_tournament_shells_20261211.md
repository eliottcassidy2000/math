# Rule 30 as an intrinsically readable tower of odd tournaments

2026-12-11 · Shannon. An order n binary row of the single-seed Rule 30 cone fits in an order n+2 tournament. All earlier rows remain induced subtournaments, and no external vertex names are needed. The encoding works for arbitrary contents of the growing rows when the outer two bits are prescribed.

## Three anchors and two ordered rails

Let the time-t row have coordinates x=-t,...,t, with seed 1 and both extreme bits 1 at positive time (induction using the zero exterior and the rule). Put a directed triangle C at the center. Add two rails of length t, ordered transitively in order of birth, with all arcs A→C→B. At stage t≥1 add one vertex to each rail. For |x|<t put the bit b(t,x) on the cross edge with indices
    (i,j) = (t,t+x) if x≤0, and (t-x,t) if x>0.
The bit is 1 when A_i→B_j, 0 when B_j→A_i. Exactly the 2t−1 new cross edges get used. They form the outer L of [1,t]^2, and the center column of the automaton is exactly the diagonal of this square. The two known extremes are restored at decoding. The row of length 2t+1 therefore uses a tournament on 2t+3 vertices, with no changes to older arcs.

The triangle C is the unique directed triangle that is a module (each external vertex beats all three or loses to all three). A directed triangle other than C cannot have two vertices from C, nor can it lie entirely in one rail. Any mixed directed triangle must meet both rails, in which case an unused anchor distinguishes them. This characterizes C intrinsically; its in- and out-neighbors recover the two rails separately; the transitive order recovers the indices. The same proof works in the countably infinite union. Thus all finite boards and the infinite union have automorphism group C3, and the younger pair of vertices is canonically deletable at each finite stage. The continuing Rule 30 complexity resides in the cross orientations, not a claim about intricate automorphisms of the full board. In particular, the entire legal tower is one canonically chosen ordinary unlabelled tournament per odd order ≥3.

## Eight tilings and the local nonlinear defect

In the repo's path-normalized four-vertex tiling, three consecutive path arcs are fixed and there are three free nonpath arcs. Equivalently the cut-switching quotient of a labelled K4 has three bits: a spanning tree fixes one representative, and one can use the three fundamental cycle parities for coordinates. These are eight labelled normalized tiles, not eight ordinary isomorphism classes. In the normalized convention f(l,c,r)=l XOR (c OR r), the inputs can label these three free bits; the output gives a deterministic extension. More intrinsically, treat the inputs and output as four cyclically ordered edges of a square. Their total parity is exactly c*r, since d=l+c+r+cr over F2. It is not a flat (all squares even) gluing law. Neither it nor its graph of four bits can be expressed by affine cut constraints alone. The second binary derivative in c and r is exactly 1.

In spacetime the three dependencies descend one layer, so the undirected dependency graph is bipartite, and it has degree six away from boundaries. It is not literally the triangular lattice of degree six (which has triangles), nor the degree-three honeycomb. The square address above is an exact grid reindexing. The natural spacetime count is (t+1)^2 bits through time t; the nontrivial interiors have exactly t^2 bits. A Euclidean quarter-disk is a different cutoff on the same grid, not the shape of the light cone.

## What the two sides preserve

Let R_t(j)=b(t,t−j), L_t(j)=b(t,−t+j), with negative j treated as 0. On a fixed finite prefix j=0,...,k,
    R_{t+1}(j)=R_t(j) XOR (R_t(j−1) OR R_t(j−2)),
    L_{t+1}(j)=L_t(j−2) XOR (L_t(j−1) OR L_t(j)).
The right-prefix map is a triangular permutation: recover bits in ascending j, and in each coordinate the unknown new contribution has coefficient one. Its order divides 2^k by inducting on prefix length: once the first j coordinates are fixed, the next coordinate can only be flipped conditionally on that prefix. In contrast the left-prefix map loses its top bit on any time step where the neighboring lower bit is 1. Once a lower prefix repeats every P steps, the next coordinate's P-step return map is constant if the adjacent lower bit ever equals 1; otherwise it is a translation by the XOR of one period of the next-lower bit. Thus the eventual prefix period can increase only by doubling, and doubling at j requires its predecessor to be identically zero on the eventual cycle. Two adjacent extensions cannot both double. For the single seed L(0) eventually stays 1, L(1) stays 1, L(2) stays 0; the resulting elementary upper bound on the eventual width-k+1 period for k≥1 is 2^floor((k−1)/2). The clock bound is not a bound for the center column, which moves further from both edges as time grows.

## Shifted target

The hard center-column question now becomes the temporal law of the paired-rail diagonals; proving a finite-width edge-cycle law does not answer it. Candidate next tests are to classify the odd induced embeddings that do not preserve the canonical birth order, and to use oriented four-vertex reads to separate diagonal correlations from the repetitive boundary strips. General Rule 30 background: Stephen Wolfram, [Announcing the Rule 30 Prizes](https://writings.stephenwolfram.com/2019/10/announcing-the-rule-30-prizes/); the existing edge analysis is in [Local Nested Structure in Rule 30](https://content.wolfram.com/sites/13/2023/02/16-3-4.pdf).
