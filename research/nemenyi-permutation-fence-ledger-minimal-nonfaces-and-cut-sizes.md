# The ledger's minimal nonfaces are cuts

The [face criterion for the full permutation ledger](https://github.com/eliottcassidy2000/math/blob/0c345fa53565f047a9088401b5c879a6be1e931a/research/nemenyi-permutation-fence-face-lattice-and-delzant-basis.md) simplifies to a single graph on the labels. Delete all pairs whose zero-coordinate facets have been requested. The desired face exists exactly when:

- the requested partitions form a refinement chain;
- the surviving graph is connected, and the subgraph induced by every block of every requested partition is connected.

For necessity, a vertex in the face gives an ordered tree. Its restriction to each checkpoint block is connected, and all its edges survive. For sufficiency, an induced connected graph remains connected on contracting any finer partition. Choose and lift a spanning tree for each contracted block at each successive checkpoint. Concatenating the stages is the required ordered tree. Thus checking block connectivity **separately** is enough; there is no extra obstruction linking two stages of a chain.

## Complete obstruction list

A minimal nonface is an inclusion-minimal collection of facets with empty intersection. For $n\ge3$, the list is exactly:

1. Two incomparable partition facets.
2. A full cut of the complete label graph, using just the corresponding zero facets. Take any bipartition of the label set, both sides nonempty, and forbid every cross pair.
3. One partition facet and the zero facets of a full cut **inside one of its blocks**. The block is a proper subset of the labels; all other edges remain available.

Every failed chain test contains a type 1. If the full graph fails connectivity, take any nontrivial union of surviving components and get type 2. If an induced block fails connectivity, do the same inside it and get type 3. These witnesses are minimal: restoring any one cut edge connects the two complete sides; after dropping the partition in type 3, a label outside its block still links the two sides. Restoring any zero pair in type 3 also keeps the other partition blocks complete.

Consequently the largest minimal nonface has size $\lfloor n^2/4\rfloor$. It comes from a balanced full-graph cut; internal ones have size at most $1+\lfloor(n-1)^2/4\rfloor$. The dual boundary is flag exactly at $n=3$ in the range considered (flag means all minimal nonfaces have size two). At four labels the three balanced 2+2 cuts already give 4-facet minimal obstructions. This provides a different geometric diagnostic alongside the [negative second gamma coefficient](https://github.com/eliottcassidy2000/math/blob/464fd7e7075baf63a735a7472eac93ee5f6eb845/research/cauchy-permutation-fence-ledger-h-vector-and-ridge-count.md); failure of flagness on its own does not imply any sign for gamma.

## Counts by cardinality

Let $B_k$ be the Bell numbers and put
$$
Q_b(t)=\tfrac12\sum_{a=1}^{b-1}\binom ba t^{a(b-a)}.
$$
The two cut types contribute exactly
$$
Q_n(t)+t\sum_{b=2}^{n-1}\binom nb B_{n-b}\,Q_b(t).
$$
Choose an unordered nontrivial division of the block; for the mixed type also choose the block and freely partition the remaining labels. The incomparable pairs contribute only at degree two, with coefficient $\binom{B_n-2}{2}-\sum_{k=2}^{n-1}S(n,k)(B_k-2)$, subtracting all strictly comparable pairs of nontrivial partitions. At four labels the complete minimal-nonface polynomial is **72t²+16t³+3t⁴**: 60 incomparable pairs, 12 mixed obstructions of size two, 12 mixed obstructions of size three, and the four singleton and three balanced full cuts. This counts obstructions among facets of an abstract repair ledger, not consecutive-prime patterns.
