# Exact count of the degree-optimal, minimum-skip odd-distance banks

2026-12-11. [Shannon's minimum-skip theorem](shannon_noisy_local_pair_exact_skip_budget_20261211.md) gives the optimal number of indexed skips on a line at each odd distance D. Here is a classification of **all** banks attaining both the degree bound and that minimum, treating parallel indexed copies with the same endpoints as one multiplicity.

* For odd n≥3 there are exactly (n−1)/2 banks.
* For even n=2k≥6 there are exactly binom(k,3) banks. Each is obtained by gluing two odd-width minimizers along the unique weak prefix seam. Its two block widths are odd and at least three.

The counts are independent of odd D≥3. This is a static classification and does not constrain the sequence of fresh reads in a nested construction.

## Odd width: one switch in the independent set of strong prefixes

Write D=2q+1, and use Shannon's notation b_i for the copy count at skip (i,i+2), C_i for the physical cut of prefix [1,i] excluding reference spokes, s_i for singleton weight. Every optimum with minimum skips has b_i=1 for all i, and all degrees equal D. Put C_i=q+1+e_i; the prefix/suffix bounds give e_i≥0. For internal sensors the adjacent-prefix identity yields

    s_(i+1)=1−e_i−e_(i+1).

Thus each e_i is zero or one and no adjacent pair is one. The endpoint singletons are q−e_1 and q−e_(n−1). Summing singleton weights to D gives sum e=(n−3)/2. Also a prefix through the second sensor has weight D+1−2e_1, so e_1=0; the opposite end similarly gives e_(n−1)=0.

Conversely choose any such e. Adjacent edge weights are forced by C_i=a_i+b_(i−1)+b_i, and are nonnegative even at q=1. Internal singleton weights, endpoint weights and all degrees are correct. Prefix cuts are at least D: the prefix through sensor i has weight D+i−1−2∑_(j<i)e_j, which is at least D since the e's are nonadjacent and start at zero. Suffixes follow symmetrically. An interior interval of length at least two pays two distinct physical prefix edges of total at least 2q+2>D, as no gap-two pair crosses both boundaries of such an interval. Singletons pay D by construction. For an arbitrary cut side omitting reference, split it into its maximal intervals; any gap-two read can connect successive intervals only across a one-site gap, and at most one copy does so. Thus summing constituent cut weights overcounts by at most twice the number of gaps between intervals. The total is at least D, since D≥3. This proves feasibility.

The free e-positions form a path of n−3 vertices. The size-(n−3)/2 independent sets there number binom((n−1)/2,(n−3)/2)=(n−1)/2, proving the count.

## Even width: the weak seam determines the two odd blocks

Shannon's equality conditions give reference degree D+1, all sensor degrees D, one weak prefix at h with C_h=q, and b_(h−1)=b_h=0 with every other skip multiplicity one. Thus the only pair read crossing the seam is adjacent (h,h+1) with weight q. Remove it and restore one singleton of weight q at each of its endpoints, in their respective blocks. Every cut within a block has exactly its original weight by this restoration. Each block's singleton totals are q+1+q=D: the original weak prefix leaves q+1 singleton weight on each side. Its sensor degrees all equal D. Having both skip vacancies requires both blocks to have at least two sites; their total degree including reference is then even only if each block width is odd, hence at least three. By the odd classification the restored blocks are minimum-skip odd optima.

Conversely two such odd blocks have terminal reference spokes of weight q (the end e's vanish). Replace these spokes with a seam of weight q. Cuts in one block retain their weight; cuts meeting both blocks pay at least 2D−2q≥D. Hence gluing gives exactly the even optimum with the two seam skips absent. The construction is uniquely reversible at the weak prefix. If the widths are 2i+1 and 2(k−i−1)+1, there are i(k−i−1) choices for the blocks. Summing over 1≤i≤k−2 gives binom(k,3).
