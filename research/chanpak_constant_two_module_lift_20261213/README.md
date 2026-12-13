# A +2 Hamilton repair invisible to every cut, at every order n≥6

**Theorem.** At every order n≥6 there are two strong tournaments differing in one arc, with Hamilton-path counts differing by exactly two, whose complete directed cut functions agree after a relabeling. Consequently their entire robust-reachability topology towers are isomorphic. The counts form a sparse explicit family; this is not a proof of Chan–Pak.

The starting pair is the last edge of [Cauchy's six-vertex 41→43→45 walk](https://github.com/eliottcassidy2000/math/blob/eff08c0034388bf504717b9be1b1518ba7f102a2/research/topology_neutral_plus_two_hamilton_walk.md). The new ingredient is a marked vertex where the higher path-run coefficients agree exactly, so opening that slot to any size preserves the two-unit difference.

## A path-run identity for one substituted vertex

For a tournament T and vertex v, replace v by a nonempty tournament M. Each outside vertex beats all of M or loses to all of M according to its comparison with v. In an expanded Hamilton path, contract each maximal contiguous run inside M to a symbol v, retaining the outside order. Let c_k(T,v) count legal skeletons using k copies of v, no two consecutive, and every outside vertex once. Let D_k(M) count ordered decompositions of all vertices of M into k nonempty directed paths (each path has an ordered list of vertices, and the list of paths is ordered).

The substitution's path count is
`H(T[v←M]) = sum_(k≥1) c_k(T,v) D_k(M)`.
Indeed, contraction gives the skeleton and its ordered paths in M uniquely. Conversely these data expand to a Hamilton path, since all comparisons between a module vertex and an outside vertex are uniform. This is why it is not generally valid to assume one visit to a lexicographic block. When M is a transitive r-chain, each nonempty set has exactly one internal directed Hamilton path, so D_k(M)=k!·S(r,k), the number of onto maps onto k named parts.

To compute c_k, fix a permutation of the outside vertices. Between two consecutive outside vertices with the wrong arc direction, an insertion is mandatory, and must be possible by the two arcs via v. If the outside arc is already correct, that gap is optional exactly when the insertion is possible. The two ends are optional when their single arcs permit them. Thus a possible permutation with R mandatory and O optional gaps contributes binom(O,k−R).

## Two six-vertex masks with the same higher coefficients

Use lexicographic pair bits as in Cauchy's note. Take masks 344 and 1368, differing only on edge {2,4}, and use vertex v=1 in both. The exact skeleton vectors for k=1,2,3 are **(43,45,12)** and **(45,45,12)**. All higher coefficients vanish. The replay checks the gap count by outside permutations, and independently checks expanded Hamilton counts by subset dynamic programming. Thus replacing vertex 1 by any M produces an edit with Hamilton-path gain exactly **2H(M)**.

Choose M to be a transitive chain on r≥1 vertices. The two path counts simplify to
`12·3^r+9·2^r−11` and `12·3^r+9·2^r−9`.
The order is n=r+5. The first example is 43 and 45, and r=2 gives 133 and 135. Both expanded tournaments are strong: directed paths in a strong base lift to paths through any chosen module vertex, and a directed cycle through the base vertex lets one module vertex reach any other. The bases are strong, checked directly.

## Why the cut invariants still agree at all sizes

The original score vectors for the two masks differ only by swapping vertices 2 and 4. Those two vertices both beat vertex 1 in either mask. Substitution therefore preserves this same relation between the score vectors: both edited endpoints receive the same r−1 degree adjustment, all other outside comparisons agree, and every module vertex gets the same outside degree in both expansions. This argument works for any M, not just the transitive chain.

For every vertex set S in a tournament, its outgoing cut size is sum_(x∈S) outdeg(x)−binom(|S|,2); the latter term counts the internal arcs exactly once. Thus swapping labels 2 and 4 matches the full outgoing cut functions, not just the unordered degree lists. The minimum x-to-y cut, over all S containing x and excluding y, is accordingly matched for every ordered pair. This gives the complete robust topology tower, where a directed reachability comparison at level k means surviving fewer than k deleted arcs. Cyclic triangle counts also agree, since they depend only on the score list.

This transports a two-unit step to every size while keeping the structural coordinates fixed. It does not claim the counts between these sparse examples or a single walk connecting all odd targets.

[Replay](replay.js): verifies the skeleton coefficients, strong reachability and cut-equivalent score permutation, all transitive expansions through r=8 by an independent Hamilton DP, and a directed triangle as an example yielding gain six.
