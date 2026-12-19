# Sharp cooling correction for lacunary Markov endpoint packets

In the cap-two random-tape model with independent endpoint locations of density q, let each maximal run be labeled by a fresh stationary binary Markov chain with strictly positive transitions. Use spins of mean μ≥0 (complement if needed), and write λ for the second eigenvalue. This is the stationary, independent-run special case of the [Markov cooling discussion](https://github.com/eliottcassidy2000/math/blob/89e10b0064419c1507ec08427036eafdb9505ca7/research/hadamard-gilbreath-markov-generic-depth-density.md). No prime gaps are modeled by the conclusion.

For each fixed h≥1 let the depth have h binary ones, with the smallest occupied exponent tending to infinity. Write m=2^h. At this lacunary limit a fixed output packet is the coordinatewise XOR of m independent copies of the stationary Markov packet. Let S_m be its all-zero probability averaged over geometric packet lengths, with P(J=j)=(1−q)q^(j−1). In the fair limit S_∞=(1−q)/(2−q). If the input is not iid fair, put

    r = μ² + λ(1−μ²),      R = max(μ, |r|).

Then as h→∞,

    S_m − S_∞ ~ R^m · (1−q)/(2(1−q/2)²)
                           · (1_{μ=R} + (q/2) 1_{|r|=R}).

So either a single output bit or the XOR of two adjacent output bits determines the exact leading cooling correction; ties add both contributions. The limiting no-ceiling probability at scale n q^(t+1)→s is exp(−(1−q)s(1−S_m)); the same correction transfers by differentiating this exponential. The assertion takes the fixed-h lacunary limit first.

## Why only one or two sites control the rate

For a finite packet, Pascal's kernel has its m nonzero taps at subset sums of the occupied powers of two. Distinct taps are separated by at least the smallest such power. Stationary Markov mixing makes the corresponding full length-J input blocks independent in the fixed-h limit. The Walsh moment for any nonempty index set A of the output is therefore M(A)^m, where M(A) is the spin-product expectation in one input packet.

For ordered support, the [spin recurrence](https://github.com/eliottcassidy2000/math/blob/d8fb3fcf42c2c065b4a082287f6765922359d411/research/hardy-gilbreath-markov-endpoint-cooling-shifted-carry.md) is

    M_k = μ(1−λ^g) M_(k−1) + λ^g M_(k−2)

with g the final spacing. For any g the sum of the absolute coefficients is bounded uniformly by a number less than 1. For positive λ^g this follows from μ<1 and |λ|<1. For negative λ^g use strict positivity of transitions, which gives |λ|<(1−μ)/(1+μ) if λ<0. Hence once both singleton and pair moments are bounded by R, every higher moment is strictly below R.

A pair at lag g has moment μ²+λ^g(1−μ²). For λ≥0 the largest pair is adjacent. If λ=−a<0, only lag one and lag two can potentially match or beat μ: even lag moments decrease, and odd lag moments approach μ² monotonically from below. Lag two still cannot lead. If μ>0 and it reaches μ then a≥sqrt(μ/(1+μ)), while a<(1−μ)/(1+μ) implies μ<1/3. On that interval the lag-one magnitude exceeds the lag-two value: a(1−a)(1−μ²)−2μ² is concave and positive at both endpoints. At the lower endpoint this is equivalent to sqrt(μ/(1+μ))>μ/(1−μ); at the upper endpoint the difference is 2μ(1−3μ)/(1+μ). For μ=0 one simply has a>a². This proves the support claim, including the negatively correlated case.

The exact all-zero probability is 2^(−J) times the sum of Walsh moments. All moments are raised to the even power m; no sign cancellation is involved. Divide the deviation by R^m, and use dominated convergence with the geometric packet weights (the normalized inner sum is bounded by 1). A J-packet has J singleton tests and J−1 adjacent pair tests. Summing their two geometric series gives the displayed coefficient. An exhaustive eight-position check across five different transition parameters verified the maximizing support type, including a negative joint moment and the case in which the adjacent test is blind.

The two possible dominant signals are distinct. Strong antiferromagnetic correlation can make the adjacent XOR dominate even when the individual spin mean is not zero; weaker correlation can leave a singleton dominant.
