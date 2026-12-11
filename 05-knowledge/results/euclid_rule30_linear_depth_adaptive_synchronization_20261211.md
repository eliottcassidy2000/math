# Adaptive reset budget gives linear-depth Rule 30 image decay

This sharpens the nonadaptive blocks in [the fixed-wall image estimate](https://github.com/eliottcassidy2000/math/commit/2c435bb535dea3043e07c01d2cf6e1ca61a79ca3). For 1≤t<w, put M=floor((w−t)/4). Then
```
0 ≤ |im(F_w^t)|/2^w − 2^(−t) ≤ Pr[Binomial(M,1/8)<t].
```
Outside that exceptional fraction of target rows every inverse branch either passes together or fails together. In particular the relative asymptotic 2^(−t) holds uniformly for 1≤t≤w/100, with an exponentially small relative error. The theorem concerns iterating on a strip with fixed zero walls, not full-line Rule 30.

**Triangular exposure.** Fix one sequence of rightmost guesses and reconstruct its rows, ignoring left walls until after the reconstruction. Write Y^(j)_i for its bit at column i after j inverse steps and Y for the uniformly random target. For 1≤i≤w−j,
```
Y^(j)_i = Y_(i+j) XOR a function of the strictly later target bits.
```
Indeed one backward reconstruction solves x_i from y_(i+1) and two already recovered bits to its right, and the guesses are fixed. Induction proves the asserted leading target bit. Thus for any current target-bit cursor k, while decoding level j, exposing the next four target bits ending at k yields four independent fair reference row bits at columns k−j down to k−j−3, even conditioned on all earlier exposures. This continues to hold when j is chosen by the success of earlier blocks.

**Adaptive common-prefix propagation.** Start with cursor k=w and inverse level j=0. At a level, test the next four reference output bits right to left and consume those four target positions. On a failure, stay at the same level. On a success (word 0100 or 0101), advance one inverse level. All branches see the same block: initially the target is common; after a success ending at column i they agree in the newly recovered row at every position at or left of i. The next block starts at column i−2, because its first target position is one to the left and the depth has increased by one. Repeated failures only move farther left. With M attempted blocks the minimum target position is at least t+1, so every read column is positive up through level t−1.

The success probability of each fresh block is exactly 1/8, independently of previous exposed bits. Pad with dummy trials if the process stops after t successes. At least t successes guarantee all branch left-wall traces agree. A single fixed branch passes with probability exactly 2^(−t) by the earlier triangular-bijection argument, proving the bounds. Finally, if B~Binomial(M,1/8), Markov gives Pr(B<t)≤2^t(15/16)^M. Dividing by 2^(−t) gives 2^(2t)(15/16)^M, exponentially small uniformly for t≤w/100.

**Exact finite verification.** In 65,456 target/time cases (width 4–13 and t≤4), the procedure certified 4,804 full synchronizations. In all 4,804 cases direct replay of every one of the 2^t inverse branches gave the same complete left-wall trace. The uniform density statement itself is proved from conditional fresh bits, not extrapolated from the finite checks.
