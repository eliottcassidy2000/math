# Biased hot bits keep a 2-adic clock in the cap-two cooling window

The [fair-hot compound-Poisson law](https://github.com/eliottcassidy2000/math/blob/f2a95d782fba60f9cca339e86719dae24dd3c2cc/research/gilbreath-cap-two-critical-window-compound-poisson-hot-count.md) is robust in its survival probability, but the full count changes when the conditional hot coin is biased. Let the iid entrance heights have Pr(1)=p∈(0,1), Pr(2|even)=b, and use a constant-one moving boundary. Work in the critical window n·2^(−t)→s>0.

## One cluster retains the truncated Pascal transform

Let a bulk maximal zero run of the time-t parity word start at a after a one, and end at j. Its eligible positions are a+t,…,j; write K for their number (zero if the run is too short). The final hot vector on this run is
```
hot_out = L_K^t hot_in,
```
over F₂, with L_K the lower triangular prefix-XOR matrix and hot_in the K entrance hot bits at the same eligible addresses. In particular, conditional on the entrance parity these are independent Bernoulli(b) bits, and different clusters use disjoint such bits.

To see the transform, undo s parity sweeps by the s-th Pascal difference. At time t−s the same run starts at a+s: its preceding bit is one (the highest-coefficient term reaches the original one), and its bits through j are zero. At every intermediate time the eligible part of that run still starts at a+t, by the [zero-history criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/134e891a66a312a97f73868c4d955458431027a0/abstract-concepts/gilbreath-cap-two-sparse-clock-all-iterate-fibers.md). Thus the position just before a+t is not hot at any intermediate time. On the eligible part both parents are even; their hot bits combine by XOR, with zero hot boundary, giving one prefix XOR per sweep. The left endpoint remains named throughout.

## Limit with, and without, the clock phase

The parity blocking argument in the fair-hot proof does not depend on b. Potential cluster starts have Poisson mean sp, and each eligible run length K has the geometric law Pr(K=k)=p(1−p)^k, k≥0. Conditional on K, the cluster count mark is the Hamming weight of L_K^t applied to K independent Bernoulli(b) bits.

This gives an exact survival limit **for all b**, since L_K^t is invertible and a cluster is cold exactly when all K entrance hot bits are zero:
```
Pr(any hot output) → 1 − exp(−s · p(1−p)b / [p+(1−p)b]).
```
But the full count retains the 2-adic phase. For a subsequence with t→τ in Z₂, use L_K^τ, defined by t modulo the least power of two at least K. This is well defined because L_K is the inverse of I+S_K, where S_K is the lower shift; raising to that power gives the identity in characteristic two. Geometric decay of K lets one first truncate K and then pass to the phase limit. The resulting compound-Poisson law has rate sp and size transform E[z^|L_K^τ ξ|]. Fair b=1/2 gives the same mark law at every phase.

For genuinely biased b∉{0,1/2,1}, different phases really can give different count laws even though the zero probability is unchanged. Along t powers of two, L_K^t is eventually identity for every fixed K. Along t=2^r+1 it is eventually L_K. For K=2 its second output now XORs two input bits, whose mean is 2b(1−b) rather than b. More generally each prefix XOR of d≥1 bits has mean (1−(1−2b)^d)/2. All these means are at least b when b<1/2 and at most b when b>1/2, strictly so for d=2. Thus the geometric averaging cannot cancel the difference, and the two limiting compound-Poisson means differ.

This is a synthetic entrance distribution, not an assumption on prime gaps.
