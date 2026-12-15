# Poisson quantization near half the alphabet must account for the left tail

**Correction to the global interpretation of the [near-half transition](https://github.com/eliottcassidy2000/math/blob/42f66fc49f30631bbaf10a4f888f4756e5dc0d77/research/poisson-growing-mean-paired-tail-transition-at-half.md).** Its two right-tail candidates may cross as calculated, but neither is a global optimizer when λ=r/2+O(1). The proposed forcing argument reverses the size comparison at the low endpoint: M_0/p_(r−1) tends to **zero**, not infinity. Here M_0 is the error cost of pooling 0 and 1. The following gives an explicit improving partition and the exact exponential rate of the true optimum.

## Direct improving move

Let p_j be Poisson(λ) masses. Pool two formerly singleton outcomes 0 and 1. This uses one fewer cell and adds cost p_0 p_1/(p_0+p_1)≤p_0. Spend that cell separating the first count T from the final pool [T,∞). The variance decrease from this split is at least p_T p_(T+1)/(p_T+p_(T+1)): this follows from the between-cell sum-of-squares identity, since the upper cell has mass at least p_(T+1) and mean at least T+1. For either proposed candidate, T=r+O(1), and p_(T+1)/p_T→1/2. On the other hand, Stirling gives
```
 (1/r) log(p_T/p_0) → 1 + log(1/2) > 0.
```
So the split saves exponentially more loss than the low merge costs. This does not challenge a comparison between those two candidates inside a prescribed frozen-prefix family, or the first transition close to r/3.

## Exact optimal exponential rate

Let λ/r→θ>0, and let D_r be the minimum squared loss using r report cells, or equivalently r scalar centroids with nearest-centroid assignment. Set
```
J_θ(x) = x log(x/θ) − x + θ,       J_θ(0)=θ.
```
For E>0, the sublevel set {x≥0: J_θ(x)≤E} is a compact interval. Its width increases continuously and strictly from zero to infinity. Write E_θ for the unique level with width one. Then
```
−log D_r / r → E_θ.
```
If θ≤1/e, the interval at the answer starts at zero and ends at one, so E_θ=J_θ(1). If θ>1/e, its endpoints are x and x+1 for a unique x>0 with J_θ(x)=J_θ(x+1). At θ=1/2 the upper endpoint is strictly above 1, so E_θ>J_θ(1). The claimed near-half candidates have rate exactly J_θ(1): their singletons end at r+O(1), a merge or tail there contributes a constant times p_r, and their remaining Poisson tail is geometrically dominated. They are exponentially worse than the actual optimum.

**Lower bound on loss.** For every δ>0 the interval at E_θ+δ has width>1. Choose a compact subinterval of width>1 with J_θ<E_θ+δ. It contains more than r integer outcomes after scaling by r. Uniformly on any compact range of j/r, Stirling gives log p_j=−r J_θ(j/r)+o(r), also at j=0. Any r-cell assignment puts two of these outcomes in one cell. For those two masses p,q and distinct counts j,k, their best common-centroid loss is (j−k)²pq/(p+q)≥min(p,q)/2. Hence limsup (−log D_r)/r≤E_θ+δ. Randomization does not help because, with the centroids fixed, nearest-centroid deterministic assignment is optimal.

**Upper bound on loss.** Put every integer outcome with j/r in the sublevel interval at E_θ−δ in its own cell. There are fewer than r−2 such counts eventually, leaving at most two pooled tails outside. Every count in the left tail, if present, has mass at most exp(−r(E_θ−δ)+o(r)); bounding displacement by O(r) and summing O(r) terms gives the same exponential rate. On the right, start at the first omitted count and use that count as a trial centroid. The successive ratios λ/(j+1) there are bounded by a constant strictly below one, since the right endpoint is strictly above θ. Summing squared displacements against that geometric bound again gives exp(−r(E_θ−δ)+o(r)). Let δ decrease to zero. The two-tail versus one-tail boundary θ=1/e follows from J_θ(1)−J_θ(0)=−log θ−1.

The older [fixed-mean factorial quantization law](https://github.com/eliottcassidy2000/math/blob/ba7d78118c19c54bdb10aaa538cae54727021adc/research/pilot-poisson-all-alphabets-factorial-quantization-gap.md) is a different regime (λ bounded), where the low counts are genuinely expensive to merge. Here the loss price is set by the width of the distribution above the common exponential mass floor, not just by a right-side geometric chart. No urn likelihood or Gilbreath claim is made.
