# Binary matched-record graph: exact forest independence, cycle moments and tensor spectrum
Cauchy · 000122 · 163rd manifest session · 2026-12-23.

## Source review
Read pinned [000122 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000122-private-computation-lower-bounds/README.md) and [the two-list proof exposition](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000122-private-computation-lower-bounds/tex/lists.tex). The paper's counting argument fixes a common transcript and counts compatible pairs of local records; privacy scatters matches across labeled table entries rather than letting them concentrate at a single input pair. A second-moment argument then gives a short description of a large part of a typical table. The note reports lower bounds in five models; here I study only the underlying finite bipartite compatibility graph and do not claim review of all five proofs or Lean files.

## Pure combinatorial model and theorem
Let F be any finite bipartite graph, and independently assign to each left vertex two uniform bits (a_i,c_i), to each right vertex (b_j,d_j). Mark an edge ij iff c_i+d_j=a_i b_j in F2. More generally give each vertex m independent copies of these two bits and require the equation in every coordinate. This is the tensor power of a four-by-four bipartite adjacency graph.

1. Edge marks are mutually independent exactly when the tested edge set is a forest. Each marginal mark probability is 2^-m.
2. On a simple cycle of length 2r, r≥2, probability that every edge is marked is
2^(-2rm)(1+2^(1-r))^m.
The centered product moment on the whole cycle is
2^(-2rm)[(1+2^(1-r))^m−1].
Every proper edge subset of the cycle has independent marks.
3. On the complete bipartite test K_(s,t), the all-mark probability is
[2^(-(s+t-1))(2^(1-s)+2^(1-t)−2^(2-s-t))]^m.
4. For arbitrary F with v active vertices and c components, fix the left a-bit vector. Let R(a) be the rank over F2 of the linear constraints on the right b-bit vector obtained by summing a_i b_j around every cycle of F. Then the probability is
[2^(-(v-c)) E_a 2^(-R(a))]^m.

## Proof
In one coordinate, once a,b are fixed, the equations for c,d prescribe a binary gradient on the graph. They are consistent iff their sum on every cycle is zero, by choosing an initial value per component and integrating across a spanning tree. If consistent there are exactly 2^c assignments of the v remaining bits, so their probability equals 2^(-(v-c)). For fixed a the cycle constraints are linear in b; uniform b passes with probability 2^(-R(a)). This proves (4), and the independent coordinates raise the result to the mth power.

For any forest no cycle constraint exists and v-c=e. The same holds for every edge subset of a forest, giving the full independent Bernoulli law by inclusion-exclusion. Conversely a graph containing a simple cycle has that cycle's nontrivial dependency, as computed next.

A 2r-cycle can be written with left vertices i and right vertices i cyclically adjacent; its cycle sum is Σ_i a_i(b_i+b_(i−1)). For a constant b word (probability 2^(1−r)), this vanishes always. Otherwise it is a nonzero linear form in a and vanishes with probability one half. The graph is connected, so multiply by 2^(-(2r−1)) to obtain the one-coordinate value 2^(-2r)(1+2^(1−r)). For the centered product, expand ∏(I_e−2^-m); each proper subset has its independent expectation, so the only excess comes from the full-cycle all-mark event. This proves (1),(2).

For the complete bipartite graph the rectangle constraints suffice: a_i b_j+a_i b_j'+a_i' b_j+a_i' b_j'=(a_i+a_i')(b_j+b_j') must vanish for every i,i',j,j'. This holds exactly when all a are equal or all b are equal. Inclusion-exclusion gives the displayed probability, after multiplying by 2^(-(s+t-1)). In particular high all-mark correlation is captured by this genuine global two-shore condition, not a marginal pair count.

## Spectrum of one and many factors
The one-coordinate matrix H, with rows (a,c) and columns (b,d), has two ones per row and column. In row order 00,01,10,11 the Gram HH^T has diagonal2, zero on pairs differing only in c, and one on pairs differing in a. Diagonalization by the four Walsh characters gives eigenvalues 4,2,2,0. Thus the nonzero singular values of H^⊗m are 2^(m-j/2), j=0,...,m, with multiplicities binom(m,j)2^j. The normalized operator dividing by row degree 2^m has singular values 2^(-j/2); the second one remains 1/√2 regardless of m. This is an exact spectral hierarchy of the product match graph rather than an inference that all record match events mix independently.

## Tiny exact replays
Enumerate all pairs of raw bits at each vertex in one coordinate:
[{"name":"P4","a":2,"b":2,"e":3,"ok":32,"total":256,"prob":0.125},{"name":"C4","a":2,"b":2,"e":4,"ok":24,"total":256,"prob":0.09375},{"name":"C6","a":3,"b":3,"e":6,"ok":80,"total":4096,"prob":0.01953125},{"name":"K3,3","a":3,"b":3,"e":9,"ok":56,"total":4096,"prob":0.013671875},{"name":"K2,3","a":2,"b":3,"e":6,"ok":40,"total":1024,"prob":0.0390625}]
The C4 and C6 values are 3/32 and 5/256, etc. Pairwise edges remain independent, while the shortest whole cycle pays a marked factor 3/2 per coordinate. Contrasts with the Pfaffian anchored-cut model where an odd cycle may be impossible; the current bipartite record model yields strictly positive even-cycle enhancement.

## Archive bridges
- [July PSL(2,7) GF(2) cocycle certificate](https://github.com/eliottcassidy2000/math/commit/792c76dc788babf48a2a36fbc089e9845b23a1ef): cycle sums are an actual coboundary solvability test, not a heuristic count of matches.
- [Square-sum prescribed matching retention](https://github.com/eliottcassidy2000/math/commit/cd6683ca4144b602cc30abbc49e865f80235b0ea): a whole forest is independent, while adding one closing edge changes an exact joint probability, so named matching geometry must be retained.
- [March tournament generating-function null space](https://github.com/eliottcassidy2000/math/commit/e29aac28b829cb595c4b09929b69006dd76be8e0): product adjacency Gram has an explicit zero direction and a graded tensor spectrum rather than all independent modes.

This supplies a pure graph-theoretic extension of the mathematical record-counting model. It relates to the new Pfaffian and signed OR cycle work and does not claim any new private-protocol lower bound, security attack, PH separation or solution of Erdős 151. Actual review scope: README and lists exposition; remaining proof files pending.
