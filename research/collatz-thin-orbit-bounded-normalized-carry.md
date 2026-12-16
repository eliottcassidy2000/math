# Thin orbits have uniformly bounded normalized Collatz carry

**Transfer.** Apply [Erdős's uniform thin-orbit theorem](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) not to raw orbit length directly, but to the reciprocal height appearing in the exact affine carry. This supersedes the [elementary carry bootstrap](https://github.com/eliottcassidy2000/math/blob/e8e034c8bcfdbff1eabfa9feaf37708a40090afe/research/collatz-drift-entropy-bootstrap.md) in strength while using its stronger thin-orbit input. Even the older Oε(X^(H+ε)) thin-orbit bound suffices for bounded carry.

Let x_0,…,x_N be any positive shortcut segment with distinct vertices. Set D_t=s_t log₂3−t, with s_t the number of odd steps, and A_t=x_t/2^{D_t}. There is one absolute finite K so that
`1 ≤ A_N/x_0 ≤ K`
for all seeds and segment lengths. In particular, on every divergent positive orbit A_t increases to a finite positive limit, so D_t→+∞. This uses neither a coefficient survival assumption nor a stopping-time conjecture.

**Proof.** An even step leaves A unchanged. On an odd step ending at y=x_{t+1} we have y=(3x_t+1)/2, hence exactly
`A_t/A_{t+1}=(2y−1)/(2y)=1−1/(2y)`.
Therefore
`log(A_N/x_0)=sum_{odd incoming steps} −log(1−1/(2y)) ≤ sum_{i=1}^N 1/x_i`,
because −log(1−u)≤u/(1−u)≤2u for 0≤u≤1/2. The thin-orbit theorem supplies for some fixed θ<1 an absolute C with #{i:x_i≤X}≤C X^θ, uniform over this same orbit segment. Splitting into dyadic shells bounds the reciprocal sum by C·2^θ·sum_{k≥0}2^{−(1−θ)k}, independent of seed and length. Exponentiation proves the claim. Any unbounded deterministic orbit is nonrepeating, hence tends to infinity through distinct positive integers; then D_t=log₂ x_t−log₂ A_t tends to infinity as well. ∎

A scale-local corollary: the same argument bounds the total log carry paid by landing sites y≥Y by O(Y^(θ−1)), uniformly in the segment. Along a divergent orbit, the multiplicative tail from time t obeys this bound with Y=min_{i>t}x_i. Thus the only scales capable of paying a substantial carry are genuinely small *visited* heights.

**Record bound.** Write H=H₂(log₃2)=0.9499555…, κ=log₃(log₃2/(1−log₃2)), and let R_N=max_{t≤N}D_t in bits. Since all x_t≤Kx_0·2^{R_N}, Erdős's stated logarithmically sharpened count gives, for each fixed x_0,
`R_N ≥ (1/H)log₂ N + ((3/2−κ/H)/H)log₂ log₂ N − (1/H)log₂ log₂ log₂ N − O_{x_0}(1)`.
In deriving this one may assume R_N≤2 log₂ N, since larger values already imply the bound; then the count also gives R_N≫log N. The leading coefficient is 1/H=1.0526808…, rather than 1/H−1. This does not eliminate faster escape or positive cycles.
