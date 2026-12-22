# Huffman rounding is universal for diffuse unimodal triangle counts

The [binomial rounding theorem](https://github.com/eliottcassidy2000/math/blob/21060c02f3e269895d63a79f2f3273ddda641f85/research/shannon-gilbreath-1440-huffman-rounding-constant.md) extends to any sequence of unimodal triangle-count laws with largest atom q tending to zero. No independence of positions, concentration around a prescribed mean, or binomial ratio asymptotics is required. Work in the [weighted nested erasure model](https://github.com/eliottcassidy2000/math/blob/95b0322eb391810090460d29e276b132fa688f5f/research/hadamard-gilbreath-1440-joint-erasure-optimal-average.md), with full positive support on the nested labels in use.

Let p be the count law, r=3/2, R_b=2^m r^b, and B the band of the optimal nested label. Its law u is that of max(0,T−L), with independent geometric L of ratio 2/3. Before clipping, the law of T−L is a convolution and its distance in total variation to its unit translate is at most q: convolution contracts this distance, and the unit shift of a unimodal law has distance q. Clipping modifies the law by total variation at most 2q, by summing p_t(2/3)^(t+1). Thus sum_b |u_(b+1)−u_b|≤10q when extended by zero. Also u_0≤3q.

For b≥1, the band has size R_b/3, and each label in it has information I_b=m+b log2 r−log2(3u_b). For fixed nonzero integer k, its contribution to the Fourier coefficient of fractional information is
```
   exp(2πik(m−log2 3)) · sum_(b>=1) exp(2πik b log2 r) f_k(u_b),
   f_k(x)=x exp(−2πik log2 x), f_k(0)=0.
```
The function f_k is Lipschitz on the nonnegative real line, with constant at most 1+2π|k|/ln 2 by differentiating on x>0 and extending continuously. The sequence of its values therefore has total variation O_k(q), including its two zero boundaries (the b=1 atom is O(q)). Multiply the Fourier sum by 1−exp(2πik log2 r) and telescope: its magnitude is O_k(q), since log2 r is irrational. The omitted band b=0 adds O(q). By the Fourier criterion the fractional information tends to uniform as q goes to zero.

Apply the same floor-and-Kraft argument as in the binomial theorem: rounded lengths floor(I+c) have asymptotic Kraft sum 2^(−c)/ln 2 and mean minus entropy c−1/2. Taking c just above log2(1/ln 2) gives the upper bound, and taking the associated Lagrange multiplier in the integer length objective gives the matching lower bound. Hence the optimal prefix redundancy tends to log2(1/ln 2)−1/2. Combined with the [quantitative framing bound](https://github.com/eliottcassidy2000/math/blob/9e95c1c77e18eb7b8b39f21844924c573eb39bce/research/gilbreath-joint-erasure-framing-quantitative-unimodal.md), the optimum expected length is
```
 m + E[T] log2(3/2) + H(T) − (3 log2 3−2)
   + log2(1/ln 2)−1/2 + o(1).
```
The diffuse unimodal input covers uniform counts on growing intervals as well as binomials. It is the small variation of the entire count law, not a local ratio near its maximum, that drives the rounding result. This is optimal storage for the finite phase witness only.
