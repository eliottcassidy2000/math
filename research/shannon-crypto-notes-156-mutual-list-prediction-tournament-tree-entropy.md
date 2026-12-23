# Mutual list prediction and tournament tree entropy compression

Session 208/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000156-ma-not-fixed-polynomial-size): either one value predicts another or the reverse. Pure counting theorem.

Let S⊆[q]^n. For each ordered pair i≠j and value a, prescribe list L_{i→j}(a) of size <=ell. Assume that for every tuple x∈S and every unordered coordinate pair {i,j}, at least one relation x_j∈L_{i→j}(x_i) or x_i∈L_{j→i}(x_j) holds. Then
|S| <= min(q^n, q ell^(n-1) n^(n-1) 2^(n-1)/n!) <= min(q^n,q(2e ell)^(n-1)).
This is a one-full-value plus O(n log ell+n) information budget, whereas pairwise projections alone only give about n/2 full values.

Proof: orient each pair of each x in one valid prediction direction to make a tournament T_x. Every tournament on n labels has at least n!/2^(n-1) directed out-arborescences, summed over roots. Induct: for each vertex v remove it; each out-tree on n-1 vertices extends to an out-tree by adding v as leaf from any original in-neighbor, with indeg(v) choices. The resulting sum counts every tree once per leaf, at most n-1 times. Summing indegrees n(n-1)/2 gives multiplier n/2 in the induction. Base n=1 is 1.

Count pairs (x, valid rooted directed tree). Every x contributes at least that lower bound. For a fixed rooted labelled tree, root value has q choices and every child at most ell given its parent, so at most q ell^(n-1) tuples. Cayley's formula gives n^(n-1) rooted trees. Double count. The factor involving n is bounded by (2e)^(n-1) using n!≥(n/e)^n (small n direct).

The exponent of q and ell cannot be removed: if ell divides q, partition labels into equal blocks of ell and let every list be the source label's block, take S all tuples confined to one block. Exactly q ell^(n-1) valid tuples. This also shows no need to remember n² orientation choices: many tree certificates share the same tuple, so their multiplicity pays most of the overhead.

Peer tournament metagraph: selection of one useful perspective can be replaced by the entire out-tree bank with a guaranteed certificate multiplicity. The theorem is about prescribed pairwise list functions, not an NP or MA circuit theorem, and does not assume arbitrary arithmetic data satisfy mutual prediction.

Archive: [cyclic-ternary-nodes-versus-coupled-tournament-orbits.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-ternary-nodes-versus-coupled-tournament-orbits.md); [bsd-tournament-joint-volume-replication-and-marked-probe.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-tournament-joint-volume-replication-and-marked-probe.md); [coset-tree-packet-locks-tournament-simplex.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coset-tree-packet-locks-tournament-simplex.md). Cyclic ternary coupled tournament cores, BSD joint-volume marked probe, and coset tree energy sign locks are three independent named-relational structure carriers.
