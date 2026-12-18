# An adjacent-XOR detector for the Mersenne histogram transition

The [sharp two-block mixing window](https://github.com/eliottcassidy2000/math/blob/12d384c6bebaa796b314dd7f91a2bd40bef2ed37/research/hardy-littlewood-two-block-mersenne-sharp-histogram-window.md) uses a Fourier rotation test to separate the residue law from uniform beyond L^(3/4). There is another detector: just count adjacent bit disagreements in the *output* residue. It sees the same transition in the near-central regime and is the nearest-neighbor analogue of the [named lag reads in Gilbreath](https://github.com/eliottcassidy2000/abstract-structures/blob/74987b8872acf26295e8015f39eaefec52a59507/concepts/exact-vs-noisy-traces/gilbreath-fixed-residue-lag-extrema-and-variance.md).

Choose a uniform binary word of length 2L with weight L+Δ. Reduce modulo 2^L−1, write the canonical residue as an L-bit cyclic word, and let R be its number of adjacent disagreements. Set δ=Δ/(2L), p=1/2+δ and h=p(1−p). Uniformly in the input weight,
```
E R = L (4h−6h²−4h³/(1−2h)) + O(log²(L+2)),
Var(R) = O(L).
```
Near δ=0 the factor is 1/2+δ²+O(δ⁴). Uniform residues have mean L/2+O(L·2^(−L)) and variance O(L). Thus if Δ=o(L) but |Δ|≫L^(3/4), a threshold on R alone separates the two laws with both errors tending to zero. At Δ∼c L^(3/4), c≠0, the standardized means of this one statistic differ by c²/4+o(1), with bounded second moments, so its own laws already have total variation bounded away from zero.

## Carry calculation

A folded column S_i is the sum of the two input bits at address i. The cyclic carry obeys e_(i+1)=floor((S_i+e_i)/2), and the output is (S_i+e_i) mod 2. A column with S=0 or 2 resets the carry. If all columns are mixed, the two constant carries give all-zero and all-one outputs, identical for R and for the residue. Otherwise the carry is uniquely determined by the most recent reset.

For independent Bernoulli(p) input, the column probabilities are a=(1−p)², b=2p(1−p), c=p². In the stationary infinite carry chain the probability row vector for carries is (a,c)/(a+c). The matrices of transitions emitting output 0 and output 1, respectively, are
```
B0=[[a,c],[0,b]],    B1=[[b,0],[a,c]].
```
Apply B0 B1+B1 B0 to the all-ones column and average against (a,c)/(a+c). The result is 2b(a²+ac+c²)/(a+c)+2ac, which is the factor displayed above. Expanding at h=1/4 gives its derivative −1 with respect to h, hence the positive δ² effect.

To pass to the prescribed-count fiber, expose O(log L) consecutive folded columns ending at a tested neighboring pair. Except when its backward segment has only mixed columns, the pair is determined by this local read. In the exact histogram, the probability that k specified disjoint columns are all mixed is at most 2(2/3)^k: reveal the pairs sequentially, and with N remaining bits the conditional probability of opposite labels is at most N/(2(N−1)), at most 2/3 for N≥4, with at most one final exception. In the iid model this probability is at most 2^(−k). Taking the segment length a sufficiently large multiple of log(L+2) makes the missed-reset probability O(L^(-2)). Couple the exposed labels to iid Bernoulli(p) by sampling positions with replacement instead of without, at cost O(log²(L+2)/L). Sum over the L pairs. For comparison to the infinite stationary iid model the same backward-reset estimate handles the missing past.

## Variance without a logarithmic loss

Swap two input labels. At most two folded columns change. The difference in the two output words is confined to their affected columns and the forward stretches up to the next unchanged reset after each one (if there is no reset, take the whole circle). The squared number of affected neighboring links has bounded expectation, uniformly in the two named positions and in the histogram. Indeed one can skip the two changed columns, and a stretch of length k then requires k−2 specified columns to be mixed in the original word. The above geometric estimate applies, and also includes the all-mixed ambiguity since R is zero on the two constant choices. The random-transposition Poincaré inequality on a fixed-weight slice gives Var(R)≤(1/(2N)) Σ_(i<j) E[(R−R∘(ij))²], N=2L (the unnormalized Johnson-graph Laplacian has gap N). Thus Var(R)=O(L), even though its worst-case change under a swap need not be bounded. At weights 0 or N the assertion is immediate. Uniform cyclic bits have O(L) variance by local dependence; excluding the all-one word to get uniform canonical residues changes the mean exponentially little and preserves the variance bound.

At critical c, a bounded-second-moment statistic with an order-one mean difference rules out convergence in total variation: truncate it at a sufficiently large fixed level or apply Cauchy–Schwarz to a maximal coupling. In the supercritical near-central regime the means separate by ≫sqrt L and Chebyshev gives a consistent test. This is not a new upper-mixing theorem, and there is no independence hypothesis about actual consecutive primes. The low-order output test shows precisely where the adjacent-XOR analogy works without needing a full Fourier bank.
