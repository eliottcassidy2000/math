# Affine Gray costs for composite squarefree digits are a two-rail matching

The [primary-rail theorem](https://github.com/eliottcassidy2000/math/commit/76f13018147f97d010df6b2f2dff0b198e5e5d28) gives the exact affine edit charge when each physical digit is a prime power and its rail is ordered by exponent. A composite physical digit can carry a piece of several rails, so counting those changes separately can be too expensive. For squarefree radices supported on two primes, the exact saving is a cardinality-constrained maximum-weight matching on a forest.

Let the total clock period be P, N_j=product of the first j radices, and give carry index j weight W_j=P/N_(j−1)−P/N_j for j<k and W_k=P/N_(k−1). The wrap counts in W_k. Direction u_j has +1 in each of the first j input coordinates and zero elsewhere. An affine recoder uses a group automorphism of the product of the cyclic digit groups and pays sum_j W_j times the number of nonzero **physical output digits** of the transformed u_j. Translations do not affect this cost.

## A support-compression lemma for primary factors

For each prime p, list the input positions that have a p-part. Its active p-prefix vectors, taken at the successive occurrence positions, supply one vector per such position. If all the p-parts are order p, these prefix vectors are a basis of the elementary group. More generally, if their exponents are nondecreasing along that rail, the same prefix vectors are a generating cyclic basis with the original respective orders: the map sending each standard generator to its prefix is triangular with diagonal one, and well-defined because earlier orders divide the current order.

In the squarefree case the image matrix of that basis under any affine recoder is invertible over F_p. A nonzero term of its determinant gives a matching of all basis vectors to different physical p-output coordinates in their existing supports. Replace each image by the corresponding output unit. This is again an automorphism, and its support for every active u_j is a subset of the old support on that rail. If p-exponents are nondecreasing, the same compression works *within each block of equal exponent*: reduction mod p of any automorphism is block triangular because a smaller-order input can have no unit entry on a larger-order output, and the equal-order diagonal blocks are invertible. Choosing a determinant matching within each block preserves the respective cyclic orders. Combining the resulting primary maps by CRT cannot increase physical support, even when several prime components land on one digit.

Thus under these assumptions an optimal affine map uses exactly one p-output per active p-vector, and every such choice is a bijection of the p-prefix intervals to compatible physical output positions. The remaining optimization is only about which primes can share a digit **at the same carry index**, not about dense linear combinations.

## Two primes, squarefree radices

Suppose every radix is p, q, or pq for distinct primes p,q. Each occurrence of p starts a carry-index interval, ending just before its next occurrence or at k; similarly for q. These intervals are the ranges on which the same nonzero primary direction is active. Let M be the number of pq digits. Let C_0 be the sum over carry indices of W_j times the number of active primes. This is the charge if the two rails never coalesce.

Make a bipartite graph on the p-intervals and q-intervals. The weight of a pair is sum of W_j over its intersection. Then

    optimum = C_0 − max weight of a matching of at most M pairs.

A shared physical digit receives one interval from each rail, and it saves exactly their common weight, once. Distinct shared digits give a matching. Conversely assign any matching of at most M pairs to shared digits: add zero-overlap pairs as needed from still unmatched intervals (or allow positive additional weight, which cannot exceed the defined maximum), and send remaining intervals to single-prime digits. The support-compressed automorphism realizes those assignments. The positive overlap graph is a forest: scanning the carry indices, each new overlap pair introduces at least one interval not seen before (intervals never return after ending); a simultaneous switch introduces both. Thus a cardinality-aware tree matching solves the last optimization.

For radices (2,3,6) the carry weights are (18,12,6), C_0=54, and the one shared digit can save 12 rather than the 6 saved by assigning intervals to their native occurrences. The optimum is **42** edits for 36 ticks. For (3,5,15) the weights are (150,60,15): the best shared overlap saves 60, so the optimum is **240** edits for 225 ticks. The arithmetic 3→5 example identifies a genuine coalescence in one output digit; it does not identify it with a geometric fivefold rotation or an actual nonlinear Gray walk.

At more than two primes, a composite digit can combine several intervals. The same support-compression proof still applies, but overlap savings must then be counted by how many active rails share the digit, not by summing every pairwise overlap. For the two-prime formula, exhaustive enumeration of the primary automorphism supports in all 27 three-digit words over {2,3,6} agrees with the compressed optimum.


## Polynomial-time extension: two primes with nondecreasing exponents

The support-compression lemma also yields a simple dynamic program beyond squarefree digits. Give each p-interval its exponent a and each q-interval its exponent b. Let M_(a,b) count physical digits whose two primary exponents are exactly (a,b). The matching must now use at most M_(a,b) pairs in the corresponding cell. This is exact: assign the chosen pairs to shared slots of their cell, then fill the unused compatible primary slots independently within each exponent. Any new positive overlap from that completion is itself a permissible matching edge, so it cannot improve beyond the computed maximum.

List the nonempty overlap edges in carry order, aggregating the full intersection weight of an edge. A streaming dynamic program tracks only three numbers: whether the current p-interval has been matched, whether the current q-interval has been matched, and how many edges were chosen in the current exponent cell. Each edge can be skipped or chosen (if both flags are clear and the quota has room). Forget a flag when its interval ends. Crucially, both exponent labels are nondecreasing and therefore a cell (a,b) never reappears after it ends, so the quota counter resets whenever either exponent changes. This gives O(k·(1+max M_(a,b))) time and O(1+max M_(a,b)) memory, with at most 2k−1 overlap edges. No global quota table or coupled tree search is needed for this two-prime ordered case.

For (2,3,6,4,9,36), C_0=69,984. The two shared types (1,1) and (2,2) save 15,552 and 288 respectively (the largest eligible overlaps in disjoint cells), giving the exact cost 54,144. Descending prime-power orders are not covered by this compression to prefix intervals, and adding a third prime destroys the two-flag state description.
