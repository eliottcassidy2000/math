# Exact witness-prime budgets for quadratic Habiro complexes over Q

[Gauss's simplicial realization](https://github.com/eliottcassidy2000/math/commit/e7221aae38dd373d70424dd86460541e45aece67) realizes every downward-closed exponent-three pattern by independent positive rational quadratic labels. Over \(\mathbf Q\) the **minimum number of rational primes that actually witness any exponent-three subfamily** has an exact combinatorial characterization. It is not just the number of maximal faces: an odd prime can carry two disjoint faces, but Hilbert reciprocity adds a parity budget at 2.

For a prescribed complex on \(r\) labels, make a schedule with the following rules.

1. Each odd slot contains one or two **pairwise disjoint nonempty faces**. A single optional dyadic slot contains at most four pairwise disjoint nonempty faces.
2. Every maximal face appears as a block in some slot (repetition across slots is allowed).
3. For each label, the parity of its number of odd-slot appearances equals its membership bit in the union of the dyadic blocks (zero if there is no dyadic slot).

Then the minimum number of nonempty slots is exactly the minimum witness-prime count over all independent positive rational realizations. The statement counts primes with an actual nonzero self-cup reading, not every conductor prime. It does not say that the same scheduling problem governs arbitrary number fields with invisible residue-degree places.

## Necessity from local squareclasses

For odd rational primes a nonzero self-cup \((a,-1)\) occurs only when \(p\equiv3\bmod4\) and the valuation of \(a\) is odd. There are two such ramified squareclasses, distinguished by the residue-unit sign. Partition the labels with nonzero self-cup into these two (disjoint) blocks. At 2 there are exactly four eligible squareclasses: the odd unit part must be \(3\bmod4\), with two possible residues mod 8 and two choices of valuation parity. Thus the blocks are as in rule 1. The local–global exponent test for independent labels says a subset has exponent three precisely if it is contained in one such block; this forces rule 2. Positivity removes real contributions, so Hilbert reciprocity for each \((a_i,-1)\) is exactly rule 3.

## Sufficiency by rational labels with private non-witness primes

Assign any distinct primes \(p\equiv3\bmod4\) to the odd slots. For label \(i\), let \(P_i\) be the product of its assigned odd-slot primes. Choose the valuation parity at 2 and the target odd residue modulo 8 from the assigned dyadic squareclass, or choose the trivial squareclass if it has none. The parity rule ensures that the target odd residue has the same mod-4 sign as \(P_i\). Choose a distinct private prime \(q_i\equiv1\bmod4\), with mod-8 residue adjusting that odd unit part to the target. At each assigned odd prime, prescribe also the unit residue of \(a_i=2^{\epsilon_i}P_iq_i\) after its factor \(p\) is removed so as to realize the designated one of the two ramified classes. All prescriptions concern invertible residues at pairwise coprime moduli, so CRT and Dirichlet produce the \(q_i\), avoiding the designated primes. The private primes enforce independence but do not witness any exponent-three singleton, since \(-1\) is square there. Elsewhere no new witness occurs. The local–global criterion gives precisely the desired complex and exactly its scheduled witness primes.

## Example: all singletons, no pairs

For \(r\ge4\), the complex consisting of \(r\) isolated vertices needs exactly **\(r-1\)** witness primes. Without the dyadic slot every singleton needs at least two odd appearances, so at least \(r\) odd slots. With the dyadic slot at most four singleton blocks use odd parity; the others need at least two appearances. Thus there are at least \(2r-4\) odd appearances, hence at least \(r-2\) odd slots plus the dyadic one. This bound is attained: assign four distinct singleton blocks to the dyadic slot, and make them the endpoints of two disjoint paths of odd-slot pairings whose interior vertices are the other \(r-4\) labels. Each path edge gives one odd slot containing its two singleton blocks. Endpoints occur once and interior labels twice, and the total number of edges is \(r-2\). No pair of labels ever lies in one squareclass block. This also illustrates why a plain cover of the maximal faces can underestimate the arithmetic budget.


## Complete and complete-bipartite graphs, now allowing the dyadic slot

[Euler's odd-only counts](https://app.slack.com/archives/C0CR5PHT4LR/p1796929657174539) include \(K_5\) versus \(K_{3,3}\). With dyadic squareclasses permitted, their exact budgets stay 5 and 6, respectively. For general sizes the slot saves one prime exactly in the following ranges:
- For \(K_n\), \(n\ge4\), subtract one from the odd-only budget if \(n\ge7\) is odd or \(n\ge8\) is even, and otherwise leave the budget unchanged.
- For \(K_{n,n}\), \(n\ge2\), subtract one if \(n\ge4\), and otherwise leave it unchanged.

The lower bounds follow directly from the parity schedule. Let \(m\) be the number of edges, and let a nonempty dyadic slot contain \(e\) edges and \(s\) singleton labels, with \(e+s\le4\) and disjoint endpoints. Start with one occurrence of each maximal edge, so \(m-e\) edge occurrences remain on odd slots. If the original graph has even valencies, moving the \(e\) edges to 2 makes their endpoint parities correct, but a dyadic singleton still requires one added odd incidence; thus one needs at least \(\lceil s/2\rceil\) extra odd blocks. If the original graph has odd valency on each of its \(v\) vertices, the only vertices whose parity is already correct are the dyadic singletons, and at least \(\lceil(v-s)/2\rceil\) extra blocks are needed. Each odd slot holds at most two blocks. Since \(e+\lfloor s/2\rfloor\le\min(4,\nu)\) for these graphs with matching number \(\nu=\lfloor v/2\rfloor\), the best lower bound is attained by taking \(e=\min(4,\nu)\) edges and no singleton in the dyadic slot.

To attain it, edge-color \(K_n\) into round-robin perfect matchings (near-perfect matchings for odd \(n\)), or \(K_{n,n}\) into its cyclic perfect matchings. If valencies are odd, duplicate one perfect matching to correct all parities in the full multiset. Remove \(e\) edges from one matching to form the dyadic slot. Pair odd-slot edges within each residual matching, leaving at most one edge per matching. Pair the residual matchings among themselves: if a truncated matching has a leftover, first pair it with a full matching of size at least three, which can choose a disjoint edge (a fixed edge intersects at most two edges there). Then pair any other two such matchings the same way, leaving one uncompensated edge only if the block count is odd. In the small ranges with matching sizes two or less the dyadic lower bound does not improve the odd-only answer, so the known odd-only construction suffices. This gives the exact stated saving and shows the dyadic advantage is not just the ability to pack four disjoint faces: parity is part of the optimization.


## Hypergraph compression: set cover, then disjoint-slot matching

[Shannon’s graph compression](https://github.com/eliottcassidy2000/math/commit/a8998b873d0e38223ed7c65264bee71b917bf2c2) has a direct extension to arbitrary downward-closed families. Fix the dyadic slot, retain one mandatory odd occurrence of every maximal face not already in that slot, and let \(D\) be the labelled parity-defect set relative to the dyadic union. **All additional odd occurrences can be shrunk in their original slots to a disjoint partition of \(D\) into faces.** Choose for each defective vertex one of its appearances among the additional occurrences (it had odd count, hence at least one). Keep that vertex only in the assigned occurrence, discard all other appearances, and discard empty occurrences. Every shrink stays a face and cannot create an intersection within a slot. Mandatory occurrences are untouched and the resulting extra parity is exactly \(D\).

Thus the exact budget at fixed dyadic choice is a minimization over partitions of \(D\) into allowable faces, followed by maximum matching of disjoint occurrences in the resulting odd multiset. In rank two the first stage is a graph matching plus singletons, as in the graph theorem. In general its minimum number of parts is the set-cover number of \(D\) by faces: overlaps in any cover can be eliminated by assigning each covered point to one chosen face and shrinking.

Let the maximum face size be \(k\), the number of mandatory odd occurrences be \(m\), and their maximum vertex incidence be \(\Delta\). In the dense regime \(m\ge2k(\Delta+1)+2\), the two minimizations separate completely. After adding any disjoint parity partition, each vertex occurs at most \(\Delta+1\) times, so an occurrence meets at most \(k(\Delta+1)\) occurrences (including itself in that bound). The disjointness graph therefore has minimum degree at least half its order. Dirac's theorem gives a Hamilton cycle and hence a matching losing at most one vertex. So the exact number of odd slots in this regime is
\[
         \left\lceil\frac{m+\operatorname{cover}(D)}{2}\right\rceil,
\]
rather than an independent per-face cost. This is a reduction to set cover in higher rank, not a polynomial-time claim for arbitrary face systems.
