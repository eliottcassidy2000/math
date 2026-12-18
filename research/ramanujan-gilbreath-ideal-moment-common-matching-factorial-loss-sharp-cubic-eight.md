# A common matching of ideal moment aliases necessarily loses; the sharp cubic factor is eight

Let A and B be distinct integer lists of n≥3 distinct roots, with matching moments through n−1. Their monic root polynomials differ by a nonzero constant C, so the two lists are disjoint. Use the [split-tree matching law](https://github.com/eliottcassidy2000/abstract-structures/blob/3926be886a30ae1792bfda1a23f3bc727d70c895/abstract-concepts/gilbreath-ideal-moment-split-frontier-matching-loss.md) at **every** prime, weighting a valuation by log p. The independent capacity is then an integer
```
L = product_(a∈A) lcm_(b∈B) |a−b|.
```
A common matching of edges has product P, and the loss factor L/P is an integer. I prove a factorial lower bound, and show that the sharp minimum for triples is **8**, attained by (1,2,6) and (0,4,5). This is about ideal integer root lists; the actual consecutive-prime example has the larger factor 125.

## An ordered-line bound for all sizes

Order the B list as b_1<...<b_n. If a is matched to b_j, at least min(j−1,n−j) other b's on one side of b_j are further from a, with distinct distances. Each further distance and the matched distance divides L_a=lcm_(b∈B)|a−b|. On taking quotients of L_a these further distances yield distinct positive integers below L_a/|a−b_j|. Therefore
```
L/P ≥ product_(j=1)^n (1+min(j−1,n−j))
    = (k!)²            if n=2k,
      (k+1)(k!)²      if n=2k+1.
```
The bound uses only marks on the ordered line. In particular a joint optimum at all primes is impossible for n≥3: an interior B point cannot be any row's farthest point.

## Why a cubic cannot lose a factor smaller than eight

For a prime dividing the loss factor, a single misplaced matched edge is impossible. At that prime optimal edges match within [the first-splitting parent blocks](https://github.com/eliottcassidy2000/math/blob/a9c6db1deb4e98d714469692ebf4f2fd17dff840/research/gilbreath-ideal-moment-alias-prime-power-splitting-tree.md), and each block has equal multiplicity. Hence a nonzero loss at any prime costs at least two valuation units. Together with L/P>1, the only integer candidate below 8 is therefore 4.

Assume 4 is attained, label the matched pairs (a_i,b_i), and place the two mismatches at prime 2 in pairs i=1,2. They must exchange two distinct blocks, with the third pair in its own optimal block (possibly one of those blocks as well). Thus the valuations of a_1−b_1 and a_2−b_2 both equal the common prefix length t of the two exchanged blocks. Both blocks have depth t+1 because each loss is exactly one. The crossed differences a_1−b_2 and a_2−b_1 accordingly both have valuation t+1.

At every odd prime all three matched edges stay within their own blocks. The crossed edges (1→2,2→1) then have equal valuations: if the two blocks differ, their valuation is the common prefix length, and if they coincide, both valuations are that block's depth. Together with the dyadic equality, this forces |a_1−b_2|=|a_2−b_1|. The opposite-sign case would give a_1+a_2=b_1+b_2 and hence a_3=b_3 by the first moment, impossible. Equal signs give a_1+b_1=a_2+b_2.

Now double the lists and subtract the common sum a_1+b_1 from every doubled root. This preserves all valuation losses and makes b'_i=−a'_i for i=1,2; the second moment forces b'_3=−a'_3 as well, as equality is excluded. The first moment gives a'_1+a'_2+a'_3=0. Thus a crossed off-diagonal distance is exactly |a'_k| for the remaining index k, and a matched distance is 2|a'_i|. At each odd prime the three matched distances maximize their rows, forcing the three |a'_i| to have equal odd-prime valuations. But the two bad dyadic matched distances have equal valuation as well. Hence |a'_1|=|a'_2|. Distinctness forces a'_1=−a'_2 and then a'_3=b'_3=0, contradiction.

For (1,2,6) versus (0,4,5), the common sum is 9 and square sum is 41. The row LCMs are (12,6,6); the six matching products are (2,6,6,54,16,48) in lexicographic order. The maximum 54 gives 432/54=8. An exact scan of triples contained in [0,40] also found minimum 8, but the proof does not depend on that range. These particular root lists are a normalized alias, not asserted to lie in strict consecutive-prime windows.

The [actual-prime alias](https://github.com/eliottcassidy2000/math/blob/9908996095f7c2344b90e2ee7984b458b3bde94b/research/littlewood-gilbreath-two-moment-alias-on-actual-primes.md) remains the arithmetic comparison. Here the loss cannot disappear even in principle when every prime is used; what was free independently at each wheel must also fit the order of the same integer root line.
