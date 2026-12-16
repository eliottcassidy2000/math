# Near-saturated affine Gilbreath dyadic blocks have density at most one half

Assume RH and the normalization in the [dyadic prefix-sieve calculation](https://github.com/eliottcassidy2000/math/blob/1cd97c1ca6be760f8cfc8de0c90e9b2b0fa4f6d5/research/gilbreath-first-moment-subtwelve-on-dyadic-blocks.md). The affine statistic M_Y on the block [Y,2Y] satisfies M_Y≤4+4√K_Y+o(1), where K_Y is the second moment of its normalized medium-band read B_Y. The cited calculation bounds the *prefix* second moment (with the kernel frozen at the prefix endpoint X) by 3.40+o(1).

Two consequences, without assuming a localized pair sieve:
* Of any three consecutive large dyadic blocks at least one has M≤4+4√(131/35)+o(1)<11.739+o(1).
* For every fixed ε>0, the blocks with M≥4+4√(257/65)+ε have upper density at most one half in any dyadic chain. The threshold before ε is about 11.953712. More concretely, among N successive sufficiently large dyadic blocks there are at most N/2+O(1) such blocks.

## Charge against baseline one, not baseline zero

For any fixed number of adjacent dyadic blocks making up the top of a prefix, the second moments of the frozen kernel and each block's native kernel differ by o(1), as in the cited calculation. On all fixed-fraction dyadic subblocks and on a remaining prefix of fixed positive relative length, the frozen kernel still has mean 1+o(1) in the fixed mod-8 phase. Indeed for each even offset the prime number theorem in the four fixed odd classes modulo 8 gives prime probability (2+o(1))/log X, uniformly for offsets O(log² X); moving an endpoint costs only O(log² X) integers. Sum the nonnegative normalized kernel coefficients, whose total is (log X)/2·(1+o(1)). Jensen now gives lower second moment 1−o(1) on each leftover piece.

Index blocks from the latest downwards by j=1,2,…, so the j-th has relative prefix mass 2^(−j). Every fixed set of these blocks therefore satisfies the excess ledger
```
       Σ_j 2^(−j)(K_j−1) ≤ 2.40+o(1).
```
This comes from the prefix upper bound and lower bounds on the rest, not by subtracting upper bounds. Charging all three top blocks yields min K_j≤1+(12/5)/(7/8)+o(1)=131/35+o(1).

For the density statement a high block has K≥257/65+δ for some δ>0 depending on ε and all sufficiently large starts. In newest-to-oldest order the ledger forbids both `111` and `1101` in the high/low word. The latter would put charged weight 1/2+1/4+1/16=13/16 on high blocks, and (13/16)(257/65−1)=12/5; the former charges still more. In chronological order a maximal run of two highs must therefore be immediately preceded by at least two lows, and any run of one high must be preceded by at least one low. Charge those lows to that run. Different runs have disjoint charged predecessors, except for at most one run touching the initial boundary, proving the density bound.

The high-block exclusion leaves room for infinitely many individual high blocks and does not improve the all-block limsup 12. This concerns the affine first moment, not an individual consecutive-prime gap or Gilbreath's wall.
