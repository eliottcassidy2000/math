# One exact quartic probe is cheap in query count, not in samples

The [sharp quartic partition budget](https://github.com/eliottcassidy2000/math/blob/3da68c946c780444eea802e5558aca83d0069abf/research/hadamard-palette-quartic-one-probe-partition-budget.md) assumes exact access to one probability. Suppose instead the only data are independent pass/fail outcomes of the same fixed two-relator bank. The bank can have any number of named generators, is chosen before identifying the palette, and must identify every class with error at most 1/3. Let B be the exact partition budget in eight-generator units, M=(p+1)/2, and D the common palette parameter. Uniformly for p→∞ the optimal number of samples S satisfies
[
 log_p S=(16+o(1))DB .
]
In particular, allowing arbitrarily many generators in that one bank cannot avoid the exponential sampling barrier. This is a statement about the explicitly defined finite palette experiment.

## Lower bound, even without a generator cap

Let the generic alternating pencil rank be 2r and let H be the sum of positive half-drops over all irreducible quartics. Any identifying bank has H≥B and r≥4H. Sort the M class costs, physical partition weights, in increasing order. The second-smallest is at most H/(M−1), since all but the smallest are at least that weight. The corresponding two small-cost classes have all their special ranks at least 2r−2H/(M−1). All dependent-coefficient terms agree. In the normalized Fourier average, the entire deviation of either class above the generic baseline is therefore at most
[
 p^{-D(2r-2H/(M-1))}.
]
It follows that these two Bernoulli parameters differ by at most p^[-D(8−2/(M−1))B], since both deviations are nonnegative.

All pass probabilities are at least p^(−4) by the zero Fourier tuple. They are also at most 1/2: keeping just one nonzero relator gives probability p^(−2)[1+(p²−1)p^(−D·rank R)], with rank R≥2. The KL divergence between the two Bernoulli laws is at most 2p^4 times their squared difference. Product additivity and Pinsker's inequality now imply a lower bound c p^[2D(8−2/(M−1))B−4] samples, since otherwise the two distributions cannot both be classified with error≤1/3.

## Upper bound from the smallest exact bank

Use the companion block pencil attaining the exact budget B, so r=4B. Every pass probability is an integer multiple of p^(−4−8DB), directly from the Fourier terms and the maximum generic rank. Distinct class probabilities therefore differ by at least p^(−4−8DB). Estimating one frequency to less than half that spacing has constant error with O(p^(8+16DB)) samples by Hoeffding, and nearest-probability decoding distinguishes all the classes without a union bound. The lower and upper logarithms agree to relative o(1) as M→∞. They do not identify sharp finite-p sampling constants or the best strategy when several different banks may be sampled.
