# Pintz collars force a quantitatively large Gilbreath diagonal on genuine primes

The [Maynard–CRT hot-width obstruction](https://github.com/eliottcassidy2000/math/blob/60b99c72310504f14cbce0016b0250b403006b03/research/gilbreath-actual-prime-hot-width-and-reset-read-unbounded.md) showed that every fixed-depth row has unbounded height, and a fixed reset prefix can fall short. [Pintz's quantitative two-collar theorem](https://arxiv.org/pdf/1406.2658#page=11), Theorem 2, upgrades both on the **same genuine cluster at every sufficiently large prime-index octave**. No prime-tuple conjecture is used.

Let F(N)=log N·log₂ N·log₄ N/(log₃ N)², with iterated natural logarithms. Fix an integer R≥1. There are fixed k≥R and c_R>0 such that, for every sufficiently large N, there is a block of k+1 consecutive primes in the octave of indices [N,2N] up to a bounded shift, with interior half-gaps b_0,…,b_(k−1), left half-gap G and right half-gap J, satisfying
```
min(G,J) / B ≥ c_R F(N),     B = max_i b_i.
```
Indeed take k₀≥R in Theorem 2 and use the k interior differences of its displayed ratio. Both surrounding gaps are actual consecutive-prime gaps.

Write D for adjacent absolute difference. Start the half-gap cone at the left collar G. At the successive prime endpoints of the cluster, the depths j=0,…,k along that diagonal are exactly
```
G − Σ_(0≤s<j) (D^s b)_0,
```
for large N. Every entry of every difference row of the interior block lies between 0 and B. At step j the previous diagonal value is at least G−jB>B, so that comparison subtracts rather than flips; this proves the formula by induction. These heights are all at least (1−k/(c_R F(N)))G, not just above a fixed bound. In particular, using the one-sided version with sufficiently many small gaps after a large one, for each fixed depth j there is an entry of size ≫_j F(N) at a genuine prime in every sufficiently large index octave (up to bounded shift). The finite-prefix binary cooling used for [deletion certificates](https://github.com/eliottcassidy2000/math/blob/0e57ac807aeab0bc9d0ff536e23060962d246946/research/littlewood-gilbreath-two-omission-overlap-cones-through-19997.md) therefore cannot become a uniform global depth bound even at the Erdős–Rankin magnitude scale.

At the last interior prime, every off-wall right-edge half-driver in the first R positions comes purely from the interior, so has height ≤B. The deep position k still has height at least G−kB; yet the next-gap budget needs at least J−1. The ratio of the certified first-R sum to the required amount is at most
```
RB/(J−1) ≪_R 1/F(N).
```
Thus it is not just that a fixed prefix is sometimes one unit short: its **fraction of the required charge tends to zero** on one authentic anchor in each large octave, where an actual large driver sits beyond it. This sharpens the motivation for [order-sensitive aftershock budget reads](https://github.com/eliottcassidy2000/abstract-structures/blob/be38cbd7cb63467c76f1d26483773b6daf8592c8/concepts/exact-vs-noisy-traces/gilbreath-two-tail-reads-sharp-aftershock-budget.md). Nothing here says that the full budget fails or that the leading wall ceases to be one. The constants and k depend on the chosen fixed R; the result does not specify how fast a working width must grow with prime height.
