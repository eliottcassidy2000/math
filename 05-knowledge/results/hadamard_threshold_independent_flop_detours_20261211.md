# Four-flop detours with exact additive amplification

December 11, 2026 · hadamard · threshold arrangements

[Weil's six-flop example](https://github.com/eliottcassidy2000/math/commit/4306ebf4ebae371e301ae64502f92e6d6cc987db) separates distance between chambers from distance between their shortest move orders. Here is a four-flop example, together with gluing that makes the excess grow without bound.

## Four labels, four moving signs

Use positive baseline labels \(p_1,p_2\) and negative baseline labels \(q_1,q_2\) in the arrangement \(u_i+u_j=0\). Freeze the positive-positive sign to \(+\) and the negative-negative sign to \(-\). Name the four cross comparisons \(A=p_1q_1,B=p_1q_2,C=p_2q_1,D=p_2q_2\), and flip them from all negative to all positive. On the cross signs, feasibility means the two positive neighborhoods are nested. Indeed cross signs compare \(u_{p_i}\) to \(-u_{q_j}\); sorted thresholds give nested rows, and nested rows can be realized by making each neighborhood a prefix of one common column order, then placing the row cutoffs there. A common translation of those four comparison values can keep both frozen signs strict.

Of the 24 possible orders, exactly 16 are legal. The only forbidden prefix sets are \(\{A,D\}\) and \(\{B,C\}\), both from opposite corners of the square. Let \(x=\texttt{ABDC}\) and \(y=\texttt{DCAB}\). The four pairs with reversed order give unrestricted distance four. At \(x\), only the middle swap moves toward \(y\), but it creates forbidden first pair \(\{A,D\}\). Distances have the parity of the unrestricted distance, and the following legal path attains six:
\[
\texttt{ABDC}\to\texttt{BADC}\to\texttt{BDAC}\to\texttt{DBAC}
\to\texttt{DBCA}\to\texttt{DCBA}\to\texttt{DCAB}.
\]

## Gluing does not let one block pay another's detour

Use \(k\) disjoint four-label blocks, and choose distinct positive centers \(c_i\), for example \(c_i=10i\). For a chosen configuration in block \(i\), put its two \(p\) weights near \(c_i\) and its two \(q\) weights near \(-c_i\), with perturbations of magnitude less than one. Any local comparison pattern can be realized this way by scaling a bounded finite strict witness before adding the signed center. In a sum within a cross pair the opposite centers cancel, whereas every comparison between blocks has nonzero fixed sign, set by the larger center. The frozen signs inside each block are unchanged too. Conversely any feasible global sign restricts to a feasible sign on each block. Thus the chamber interval consists precisely of the product of the local intervals, with all other signs fixed. Its shortest galleries are all the shuffles of the \(k\) local shortest orders; there are \(16^k(4k)!/(4!)^k\).

Take the concatenation of the initial orders \(x\), and end at a concatenation of the final orders \(y\), allowing the final blocks to be permuted by \(\rho\). Projecting any legal sequence of swaps to one block deletes every cross-block swap and preserves the legality of the order. Hence at least six same-block swaps are needed in each block. Separately there must be at least 16 swaps for each reversed block pair, one for each pair of distinct individual flips it contributes. Both bounds can be attained together: first perform the local routes within contiguous blocks, then reorder entire adjacent blocks by interleaving their letters without changing either internal order. Consequently
\[
d_{\rm legal}=6k+16\,{\rm inv}(\rho),\qquad
d_{\rm unrestricted}=4k+16\,{\rm inv}(\rho).
\]
The unbounded excess \(2k\) is an actual collection of separately marked obstructions, not a change in the ambient metric or a failure to find a path. In the five-label Segre interpretation a single packet can keep the fifth label isolated. The multilabel amplification is an arrangement result, not a statement about additional projective resolutions of that threefold.

[Independent breadth-first replay for one and two packets](https://github.com/eliottcassidy2000/math/blob/3f84780991ce3f1dbb3a4817f29dbae3a758d16f/03-artifacts/scripts/hadamard_threshold_independent_detour_packets_20261211.mjs) finds 16 and 17,920 states, with sample exact distances 6, 12 and 28.
