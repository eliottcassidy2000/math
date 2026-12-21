# Half-address Moore repair: twenty-eight higher bits cannot suffice in the +7 leg

Extend [Hadamard's mod-four support-lift bound](https://github.com/eliottcassidy2000/math/blob/5954c8dd1833387855b48ef31ea34e2dc191d106/research/hadamard-moore-half-address-parity-lift.md). All statements are conditional on the existence of the Moore graph, and on a binary +7 eigenword of weight58. We sharpen the +7 lower bound from 28 to **29 additional nonzero even sites**.

Let S be the 58 odd sites. As in Hadamard's argument it induces a perfect matching. T indexes the 1624 nonadjacent pairs of S; every T site sees two marks, and every Z site sees none. The T neighbors of a Z vertex form a perfect matching of S, with 29 pair labels. A T vertex sees 27 other T vertices: their pair labels are disjoint and also avoid its own two endpoints, because triangles and four-cycles are forbidden. The missing diagonal in A−7I means one even repair at T toggles the 27 other pair labels plus its own, a matching of 28 pairs. An even repair at Z toggles 29 pair labels. In particular every repair, of either type, can toggle at most floor(a/2) same-sign pair labels in a sign shore of cardinality a.

Suppose exactly R=28 repair sites suffice. Write sign shores a=29+k,b=29−k, a>=b, where the signs are the two odd residues modulo4. Sum-zero modulo4 requires k+R=0 mod2, so k even. If a>=31, the number of same-sign nonadjacent pairs in the larger shore is at least binom(a,2)−floor(a/2), while 28 repairs cover at most 28 floor(a/2) of them. This is impossible for a>=31 (for a odd the required repair number is at least a−1 or stronger; directly at a=31, 450>420, and the inequality only increases). Thus a<=30; even k forces a=b=29.

Each shore has at least binom(29,2)−14=392 same-sign nonadjacent pairs, while 28 repairs can toggle at most 14 such pairs in each shore, exactly392. Equality forces the internal S matching to remove 14 same-sign pairs per shore, with the remaining one S-matching edge crossing the shores. Every repair toggles exactly 14 same-sign pair labels in each shore; every defective T label is toggled exactly once. A T repair's own label must be within one sign shore, since its 28 toggles are all used by these required internal pairs.

Now inspect the original odd sites: modulo4, the uncorrected value of (A−7I)x at a mark v is x_v+x_w where w is its mate. It is 2 at the 56 marks with a same-sign mate, and 0 at the two marks with the crossing mate. Only T repairs can toggle these tests, each at two marks. To supply at least56 toggles with R=28, **every repair is in T**, the 28 repaired pair labels form a perfect matching on those 56 marks and avoid the crossing-mate endpoints. In particular distinct repairs share no S neighbor.

Call their vertex set R. It is independent: if two repairs were adjacent, the own-label toggle of each plus the incoming toggle from the other would give two repairs at an already exactly-once defective label. Further, no T vertex sees two repair vertices: every same-sign T label has total toggle count one (including its own if repaired), and every cross-sign T label has no toggles, because all 784 available toggles were used by same-sign labels. Thus each unordered pair of distinct repairs, being nonadjacent and having no common neighbor in S or T, has its unique common neighbor in Z.

Each repair has 57 neighbors, of which 2 lie in S and 27 in T. Thus it sees exactly28 Z vertices. Put d_z=number of repair neighbors at z∈Z. The eigen-equation modulo4 at z (which originally sees no odd site and itself has no repair) requires d_z even. The two counts are

    sum_(z∈Z) d_z = 28*28 = 784,
    sum_(z∈Z) binom(d_z,2) = binom(28,2) = 378.

But binom(d,2)>=d/2 for every nonnegative even d. The second sum must be at least392. Contradiction.

Hence 28 repairs cannot suffice. Together with Hadamard's previous bounds, both −8 and +7 legs require at least 29 added nonzero even residues for such a weight58 shadow: total mod-four support at least87. This equalizes the currently proved lower bound, not necessarily the true optimum. The marked same-sign pair split is indispensable: a scalar mass count alone could not force all repairs into T or prevent T common neighbors.

The proof uses the two-shore half-address identity to exhaust the same-sign budget and then uses a second-moment integer parity test on Z. It is a graph-geometric obstruction for this specific integral lift, not a proof of Moore nonexistence or an extension to arbitrary binary shadow weights.
