# Exact unary score-hyperplane slicing and cut-character recovery on partial tournaments

2026-12-23. Reading ledger [crypto-notes 000217](https://github.com/anthropics/crypto-notes/tree/main/notes/000217-hypercube-slicing-lower-bound): read README, proof.tex, parity.tex, logarithm.tex. Their squared-product vertex measure controls sign changes by Fourier degree; randomized factor removal detects overlaps and the exceptional norm vectors inject into a high-influence set. They report a formal proof of the n/(49 ceil log2 n) general hypercube slicing bound. I did not run Lean. Their final discussion emphasizes that slicing every coordinate edge is a necessary parity-observation condition, not automatically sufficient. Here is a different exact metric for the physical tournament score dictionary, including named pinned arcs.

## Model

A fixed partial tournament has a graph G of still-free unordered pairs; these edges can be independently oriented. Let k_v be its degree in G, and b_v the pinned outdegree. A score threshold is a hyperplane on ONE labelled vertex's outdegree d_v, tested by a binary threshold read. A threshold strictly between b_v+j and b_v+j+1, j=0,...,k_v-1, separates precisely that adjacent score transition. We say a vertex is complete if all k_v gaps have a threshold. Thresholds outside the possible score range are useless. The free arc orientations are the Boolean hypercube coordinates; no relabeling quotient is taken.

We study two different questions: slicing all flips along named edges; and recovering an arbitrary vector of linear parity characters of the free edge bits from the answers, with arbitrary postprocessing. Neither is a claim of a small threshold circuit for unrestricted parity.

## Exact slicing tariff

For any target graph H contained in G, the exact minimum number of unary score thresholds to slice every orientation flip of each edge in H is the minimum weighted vertex cover of H, with vertex v costing k_v.

Proof. For uv in H, orient u->v. The other k_u-1 free edges incident to u and the other k_v-1 free edges incident to v are distinct variables. Thus the two score transitions on flipping uv can independently use ANY of the k_u and k_v gaps. If u and v both have a missing gap, set these remaining incident variables to achieve those gaps; the flip evades all selected score thresholds. Other vertices' scores do not change. Conversely one complete endpoint always detects the flip. Therefore the complete vertices must cover H, and completing precisely such a minimum-weight cover attains the lower bound.

For the full tournament K_n this is (n-1)^2, exactly two copies of the (n-2)-staircase triangle plus the diagonal of n-1 entries:
 (n-1)^2=2 binomial(n-1,2)+(n-1).
If the threshold bank itself must be invariant under all vertex relabelings, any omission of a threshold level omits it at every vertex. Hence the exact symmetric tariff becomes n(n-1). Requiring each flip be sliced twice also forces both endpoints complete on every targeted edge, regardless of symmetry. For n=3,4,5,6 the unrestricted full-score slicing counts are 4,9,16,25. They are counts of threshold planes, not independent arc variables or iso classes.

## Exact observability of characters

Fix any reference orientation and let x_e be 1 if e is reversed from that reference. For a set A of edges, the parity sum_{e in A} x_e can be determined by the *entire* labelled score vector iff A is in the binary cut space of G.

Sufficiency: if A=delta(S), sum the scores of S modulo2 and subtract the known reference sum. Internal edges contribute one each regardless of orientation, hence only crossing edges remain. Necessity: if A is not a cut, some simple cycle has odd intersection with A (cycle space is the orthogonal complement of cut space, and simple cycles span it). Orient that cycle cyclically and reverse it. All ordinary outdegrees stay fixed but the target parity changes. In particular, parity of ALL arc reversals can be recovered from scores iff G is bipartite. Detecting every single flip is strictly weaker than observing parity: every K_n for n>=3 has finite slicing tariff but cannot reveal the global reversal parity even from exact scores.

## Exact tariff for a bank of cut characters

Let the requested cut characters be delta(S_1),...,delta(S_r). Give each vertex v the signature L_v=(1[v in S_j])_j in F_2^r. On each connected component C of G, the exact minimum number of unary score thresholds recovering ALL these characters is

   sum_{v in C} k_v - max_{a in F_2^r} sum_{v in C:L_v=a} k_v,

summed over components. No assumption of independent signatures is needed.

Necessity: suppose that two incomplete vertices u,w in a connected component have distinct signatures. Take a shortest path joining them and orient it coherently from u to w. Reversing the path preserves the outdegree of every internal vertex and decreases one endpoint score by one, increases the other by one. The other free incident edges at the endpoints can be set independently to place these changes in their respective missing threshold gaps: if path length 1, omit its only edge; if length>=2, shortest path implies nonadjacent endpoints, so their other incident edges are disjoint. The entire bank therefore gives identical answers on this pair. The target parity change across the path is exactly L_u+L_w by telescoping, nonzero. Contradiction.

Thus incomplete vertices within C must all have one common signature a. Every other vertex must have every score gap read. Choosing the heaviest common-signature class to omit gives the lower bound. To attain it, recover complete scores of all other vertices. For character j choose either S_j intersect C or its complement so that the omitted class is excluded (toggle if a_j=1). Both shores define the same cut in C; the score sum over the chosen shore is known. The formula from the observability theorem recovers each parity. No threshold at the omitted vertices is required.

In the single-character case the tariff is min(vol(S),vol(C-S)) on each component. For G bipartite with target parity of every arc it equals |E(G)| (choose either shore). For a path P4 with S the first two vertices, slicing the sole crossing edge costs 2, while recovering its reversal parity from unary score thresholds costs 3. The undetected multi-edge path is the extra obstruction. This is why the source's single-edge slicing condition alone is not a parity sufficiency theorem.

## Independent finite checks

I exhaustively tested all 74 simple free graphs on 2..4 vertices, all 15,755 fixed subsets of unary score gaps, and all 251,020 bank/cut-signature pairs. Enumerate all orientations, group equal threshold-answer vectors and check whether each cut character is constant within each group. Also compare each named edge's slicing to whether at least one endpoint is complete. Every prediction agrees; the proof covers every G and number of characters. In the small example P4 the cost-2 bank measuring both gaps at vertex 2 distinguishes every flip of edge 2-3 yet the two consistently directed 1->2->3 paths and their reversals have identical vertex-2 score and opposite target parity. Full score on vertices 1,2 (three thresholds) succeeds.

## Structural archive

- March S26 score-sequence transfer coefficient spectrum (77b787c6): a named score observer retains specific invariants and loses others. The exact lost binary characters here are the non-cut cycle characters.
- March S105j hereditary Fourier level-4 support (9169dd44): the named support of an arc character matters; our full recoverability criterion is the precise cut-space obstruction for unary score observations, not a generic claim about every higher spectral coefficient.
- March S270 two-level translucent/opaque tiling cube (7255d4da): single flips and longer score-preserving cycles must be separated. The square tariff is a literal two-staircase-plus-diagonal count for fixed threshold probes.
- Peers' frozen-arc score realization 71979cfa and 3a28e080 and the permanent comparison bank 8ff702f6 motivate treating the free graph and target support separately: here pins change vertex costs but not the cut-space criterion.

This is a self-contained deterministic result extending the reading of note 217 into the tournament archive. It does not settle general hypercube slicing, unrestricted Chan-Pak, absolute shtuka, or prime-difference conjectures. The prior 216 multicolor coupling and 218 span-cover transfers are separate ledger entries.
