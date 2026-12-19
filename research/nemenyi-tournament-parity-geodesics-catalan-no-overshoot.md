# Catalan geodesics in the labeled tournament parity metagraph

The [Petersen two-flip split](https://github.com/eliottcassidy2000/math/blob/2eea7a69eea598e1ccb72e48cbaa9208ed4d3172/research/tournament-odd-even-parity-metagraph-petersen-two-flip-shell.md) extends to any constant-weight parity layer. Keep arc labels and count ordered minimum-length flip lists from a fixed labeled tournament, not just unlabeled endpoint classes.

Let two parity vectors have the same weight, and let 2r coordinates differ. Of these, r need to turn on and r need to turn off. A minimal list has r flips. The exact counts are

| Constraint on the intermediate parity weights | Shortest ordered flip lists |
| --- | --- |
| unrestricted | (2r)! / 2^r |
| always equal to the endpoint weight | (r!)² |
| never above the endpoint weight | (r!)² Catalan_{r+1} / 2^r |

The last fraction among all shortest routes is Catalan_{r+1}/binom(2r,r) = 2(2r+1)/((r+1)(r+2)). It is asymptotic to 4/r. By contrast staying on the weight layer throughout has fraction 2^r/binom(2r,r). For the Petersen move r=2, the counts are 6,4,5, respectively; the excluded route is exactly the weight-four overshoot in the known 1+4+1 split.

## Proof

Every differing coordinate must be touched at least once; a shortest list touches each exactly once and no other coordinate. Give each of the r pairs of coordinates in the list an artificial order. The resulting permutation of the 2r distinct coordinate names determines a word of r plus signs and r minus signs; each sign word has exactly (r!)² fillings with names. Every genuine move list is represented by exactly 2^r such permutations. Replacing each successive pair of signs by its sum gives the actual change of weight at that step. There are 2^r sign words in which every pair sums to zero, proving the flat count.

For the ceiling count, the sign word has all even-time partial sums at most zero. The odd-time sums are then at most one. Prepend a minus sign and append a plus sign: the resulting bridge has every partial sum nonpositive. Conversely deleting the first and last signs of a nonpositive bridge of length 2r+2 yields a bridge with even partial sums at most zero, since those partial sums are even. Reflection of the signs gives an ordinary Dyck path, so the count is Catalan_{r+1}. The artificial order factor is the same for the restricted lists since all restrictions read only whole pairs.

More generally after t of the r flips, the number A of turned-on coordinates is hypergeometric: Pr(A=a)=binom(r,a)binom(r,2t−a)/binom(2r,2t) under a uniformly sampled shortest list. The intermediate weight is the initial weight plus 2a−2t. This gives the original Petersen split without a separate census.

## Converse folds the metric only at even order

At odd order global converse does not move parity at all. At even order n it identifies p with its complement, so relative to any fixed lift of the initial parity the shortest length to a target orbit is min(r,n/2−r), where now 2r is its Hamming distance to one target representative (equal weights are unnecessary for this distance statement). Only when n is divisible by four can both representatives be equally close. At that midpoint both distinct terminal parity representatives contribute their own (2r)!/2^r lift lists, with no overlap. For n=4 this includes the two opposite-arc choices from the [four-state score quotient](https://github.com/eliottcassidy2000/math/blob/eb0fbdc7e27af096923d28d6e2a6dd79ae274a95/research/nemenyi-tournament-score-parity-three-plus-one-cubic-lattices.md). The weight ceiling is a named-lift constraint and does not itself descend under complement, which swaps low and high.

This is a metric and counting statement for labeled flips, not an A000568 enumeration, a Hamilton-path count, or a Fermat-prime cutoff.
