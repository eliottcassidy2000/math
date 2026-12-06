# The four-vertex pentagon and what four-vertex pieces can assemble

## 1. Literal wiring before geometry

Fix the marked Hamilton path 1→2→3→4. The three free arcs are 13,14,24, with reversal bits (a,b,c) relative to increasing order. Line complement toggles all bits and reflected converse interchanges a,c. This is the [earlier pair-of-pants coordinate system](../pair_of_pants_four_vertex_tilings_20261127/README.md).

| Complement line | Colour | Endpoints |
|---|---|---|
| 000 ↔ 111 | blue | transitive ↔ strong |
| 010 ↔ 101 | blue | strong ↔ strong (a loop on the class) |
| 001 ↔ 110 | black | triangle with source ↔ strong |
| 100 ↔ 011 | black | triangle with sink ↔ strong |

The last two literal lines form one reflection pair. They become one paired-black line after the two chiral classes merge. The central class has exactly five marked-path tilings and the exterior has one from each of the other three classes. This is the exact 5+3 reading. The [old F=U+S divisor chart](../metagraph_trijections_reset_session17_20261020.md) has the three genuine paired fibres p↔p², q↔p²q, r↔p²r and the four fixed proper divisors pq,pr,qr,pqr. The divisor graph and this metagraph both distinguish three exterior labels, but their actual counts are 10 divisor sites vs 8 tilings. The marked transitive-to-strong blue line is a reasonable p/p² analogue; q and r correspond to the two reflected black lines only as a choice of marking, not a claim of a divisor/metagraph isomorphism.

In representative 010 the strong tournament has a unique directed four-cycle, and deleting one arc of that cycle gives four of the five Hamilton paths: 1234,2341,3412,4123. The fifth path is the splice 2413. Thus four cyclic cuts plus one splice give another exact reading of the central pentagon, independently of its drawing. The five tilings are not literally a cycle of five complement edges. With the separate relocation operation restored, there are [exactly two actual pentagons](TWO-PENTAGONS.md), exchanged by reflection. A metric that makes the orthogonality exact is also available: use the diagonal quadratic form da²+2db²+dc² on the bit chart, weighting the fixed middle arc twice. The two blue diagonals have directions (1,1,1),(1,−1,1) and are orthogonal; the two black diagonals (1,1,−1),(−1,1,1) are also orthogonal. Among positive diagonal metrics invariant under a↔c, this ratio is forced if the blue diagonals are orthogonal. In the ordinary equal-weight bit cube they are not orthogonal. The metagraph alone does not pick a metric.

## 2. Three precise meanings of assembling from quartets

**Overlapping charts, every tournament.** For n≥4 choose two marked vertices s,t. For every other pair {u,v}, retain the actual labelled directed quartet on {s,t,u,v}. On overlaps require equality of every shared arc. This is necessary and sufficient for a unique tournament: every unordered pair occurs, and the gluing procedure simply assigns the common direction. The two anchors are shared ports, not interchangeable classes. Within this two-anchor scheme no quartet can be dropped, since only that quartet reads u↔v. Count the genuinely independent choices by storing one anchor bit, two contact bits per other vertex, and one bit per pair of other vertices. This is exactly binom(n,2) bits, so exact local assembly is not itself a compression of arbitrary orientations.

**Arc-disjoint pieces when available.** A decomposition into directed induced 4-vertex cards sharing no arcs is exactly a 2-(n,4,1) design on the vertex set: blocks may share one vertex but every pair is in one block. Existence depends only on n, not on the orientations. The necessary divisibilities are 3|(n−1) and 6|binom(n,2); Hanani's theorem gives sufficiency for n≡1 or 4 mod12 (n≥4). See [the original balanced-design construction literature](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/51A9B326152BDF20E3366E46EA34ADD3/S0008414X0004668Xa.pdf/on-balanced-incomplete-block-designs-with-large-number-of-elements.pdf) and [the exact existence condition in the recent nesting paper](https://arxiv.org/abs/2404.02666). At those orders the cards can be oriented independently and every labelled tournament appears. For all other sizes pad with vertices to the next admissible order, and then restrict; boundary cards can shrink.


**A literal recursive design of quartets.** Replace each old vertex by four labelled sites in F₄. Inside each cluster put one four-card. For every ordered old four-card (A,B,C,D), create sixteen transversal four-cards with labels

    (x, y, x+y, x+ωy),    (x,y)∈F₄², ω²+ω+1=0.

Every two of the four linear coordinates are independent over F₄, so the sixteen new cards cover every cross pair of those four clusters exactly once. Thus an arbitrary old pair-cover on n sites expands to a pair-cover on 4n. Starting from one four-card produces exact covers at 4,16,64,…, with a recursion of one card inside each cluster and sixteen out of each old card. Each new card can carry an arbitrary oriented tournament, including arbitrary disagreements between cross-cluster directions. If the cross directions are constant then this specializes to modular substitution, but uniformity is not needed for the line-cover recursion. This explicitly separates the universal orientation freedom of the edge-based construction from the prime obstruction for vertex-module substitution.

**Recursive substitution is not universal.** Replacing each vertex of a quotient by a smaller tournament demands that every outsider see each block in just one direction. The regular cyclic five-tournament, arcs +1,+2 modulo 5, has no nontrivial such module: outside a set of size 3 or 4 a vertex cannot dominate or lose to every member since it has two wins/two losses. For pairs, by rotation and choice of order it suffices to examine {0,1} and {0,2}, distinguished by vertices 3 and 1 respectively. Therefore arbitrary tournaments cannot be built recursively by substitutions whose quotients have at most four vertices. The prime obstruction begins one order after our central card.

## 3. The actual tournament *of* two-pair quartets

Apply the [mirror-pair normal form](../marked_mirror_pair_metagraph_growth_20261204/README.md). A finite self-converse tournament admits a converse involution (an anti-automorphism of order two), with at most one fixed vertex. Arrange each of its pairs as i+→i−. For the union of two pairs i,j, all directions are fixed by the two bits

    U_ij = [i+→j+],  G_ij = [i+→j−] = [j+→i−].

Two independent bits per unordered pair, not six. G=1 gives a transitive four-card (one orientation of its two plus vertices or the other), while G=0 gives the strong card in either U orientation. No triangle-with-source or triangle-with-sink card occurs on a union of two involution pairs, because those types are mutual converses, not self-converse. Assemble given marked cards by assigning the two bits independently on each pair of pairs; an odd order adds one extra contact bit per pair for the fixed point. This is a literal structured four-card decomposition, not uniform modular substitution.

Every ordinary tournament V embeds in this world via its **converse double** V⇒V*, pairing each vertex with its copy. In this double every invariant two-pair card is transitive. Despite that, the U bits on their marks read the original arbitrary V, and the Hamilton count of the double is H(V)^2 by ordered join. Thus a deck of transitive marks can conceal an arbitrary tournament and a genuine square of its path count. This gives p² a precise role when H(V)=p, independently of whether the labels in a proposed figure refer to this construction.

## 4. The order-five information loss and its recovery

[Follow-up: the named quartet deck determines the count from order six onward.](TRIANGLE-DECK.md) From order seven it recovers all cyclic triples and hence the full orientation fibre, but not the marked endpoint counts throughout that fibre.


On sites 0,...,4 start from increasing orientation. Reverse the edges listed (equivalently use the lexicographic increasing-pair masks shown):

| mask | reversed pairs | all five indexed quartet classes in lexicographic subset order | triangles | directed pentagons | H |
|---|---|---|---:|---:|---:|
| 107 | 01,02,04,13,14 | strong, sink, strong, source, strong | 4 | 2 | 13 |
| 220 | 03,04,12,14,23 | strong, sink, strong, source, strong | 4 | 3 | 15 |

Here sink/source is joined to a directed triangle. Even **keeping the names of the four sites** but forgetting the orientation of each arc in the card cannot distinguish the two. At n=4 the sole card is the whole tournament, so this is the earliest possible order. The extra two paths are exactly the odd-cycle-packing contribution of one extra directed pentagon. The [Rédei–Berge formula](https://arxiv.org/abs/2307.05569) reduces at order five to H=1+2(c₃+c₅). More generally the counts of the four classes determine c₃: a class contains respectively 0,1,1,2 directed triangles, and each triangle appears in n−3 quartets. But they cannot determine the pentagon term. Compare the [older subset-deck hierarchy](../tournament_subset_deck_hierarchy_scout_codex_20260821.out) and the [different physical arc replacement](../chanpak_reflected_converse_20261129/PENTAGON.md), which isolates a signed pentagon while keeping the triangle count.

This *histogram* collision propagates to every larger order by adjoining the same ordered-join block to both. Each k-card histogram for k≤3 already agrees (for k=3 use the triangle count); 4-cards on a join combine induced card classes of the two factors in their fixed left-to-right order. H multiplies by the common other count. This is about the histogram, not a claim that the labelled four-class collision persists under that padding.

For Chan–Pak the practical position is clear: four-card wiring can carry the source and its literal marked orientations, but an invariant that forgets them before counting long returns loses the first new correction at exactly five vertices. No general exact-target selection follows.

Run `node replay.js` for the [literal checks](replay.js), including the first three orders of the recursive F₄ refinement.
