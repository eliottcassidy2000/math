# A fixed consecutive-prime word can have arbitrarily large gaps on both ends

For every integer d≥1 there is one finite prime-gap word, of bounded span depending on d and containing at least d internal gaps, that recurs with both adjacent exterior gaps tending to infinity. As a result, adjacent translated half-gap cones of a single fixed width can have arbitrarily large apices simultaneously. This is unconditional, but counts heat, not simultaneous first hits or the wall anchored at prime 2.

## CRT guards and Maynard, with the diameter fixed first

Take k large enough to guarantee d+1 prime values by [Maynard, Dense clusters of primes in subsets, Theorem 3.4](https://arxiv.org/abs/1405.2593). With P the product of primes ≤k, use the fixed admissible offsets 0,P,2P,…,(k−1)P in [0,B], where B=(k−1)P. This diameter is chosen *before* the desired exterior gap bound H.

Choose one distinct guard prime q_j>B+H+k for every integer j in [−H,−1] and [B+1,B+H]. Force n≡−j mod q_j. The CRT gives a fixed progression n=a+Wm for each H. All specified exterior integers are composite at sufficiently large m. At every q_j the prime candidate offsets remain nonzero because 0<|h_i−j|<q_j; at any other prime W is a unit and the original admissibility applies. Therefore the forms Wm+a+h_i are admissible. Maynard's theorem, applied with W fixed and m ranging sufficiently far, gives infinitely many such intervals with at least d+1 primes. No requirement is imposed on which candidate forms win.

Record *all* actual primes in [n,n+B], including any extra ones not among the candidate forms. There are finitely many possible subsets of offsets. Run the construction for H→∞ and pick an infinite subsequence with one fixed full subset. The two exterior gaps of this actual consecutive cluster both exceed H while the internal word is identical throughout. The construction uses no Dickson assumption, unlike realization of an arbitrarily prescribed interior word.

## Two overlapping cones

If the selected cluster has r primes, take the block of r half-gaps on each side: the left block contains the entering gap and the r−1 short gaps; its one-index translate contains the r−1 short gaps and the exiting gap. Each short entry is at most B/2, as is every descendant involving only those entries. At depth j the boundary descendant of a large exterior gap is at least its initial half-gap minus jB/2, by the reverse triangle inequality at each fold. For j=r−1 both apices are therefore unbounded along the same subsequence. At any specified depth d≤r−1 the same construction gives arbitrarily hot descendants at both sides, though those two shorter windows need not be adjacent.

This complements the [bounded-gap aperture census](https://github.com/eliottcassidy2000/math/blob/6b3990bbbd7eaa268f47111192b43901e2465fec/research/fermat-gilbreath-billion-bounded-cone-and-translated-first-hit-census.md): a mechanism that rules out all hot translated finite cones at a fixed depth by using solely the existence of many primes nearby cannot be uniform over unrestricted neighboring gaps. Conversely this construction does not fit the bounded-gap caps, and does not create a late first hit: the large exterior gaps are already hot at row zero.
