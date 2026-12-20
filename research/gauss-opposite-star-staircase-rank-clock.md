# The opposite-star interval has an exact binary rank clock

The [shifted staircase geodesic interval](https://github.com/eliottcassidy2000/math/blob/d14e45da745e87322391d745354f4b0baf2dfce7/research/gauss-opposite-star-geodesics-shifted-staircase.md) has m=n−1 rows. Choose a vertex uniformly *from the interval*, not a step of a uniformly sampled geodesic. The distance R from the source has generating polynomial
```
E[z^R] = 2^(−m) product_(j=1)^m (1+z^j).
```
Indeed nonempty row lengths of a shifted-staircase ideal are strictly decreasing and can be any subset of 1,…,m. Rank is the sum of those lengths. This gives independent fair indicators for the named row lengths, even though successive moves along a geodesic are constrained by the staircase.

For any positive integer b, the rank is **exactly uniform modulo b iff b is a power of two at most 2m** (including b=1). For a primitive b-th root z with b>1, the product can vanish only if some j gives z^j=−1. If b has an odd factor greater than one, use instead a character of that odd order and no factor can vanish. If b is a power of two, the primitive root needs j≥b/2. Conversely every nontrivial character then has order a power of two at most b, so the required half-order j is available. In particular the largest information-free dyadic read is 2^floor(log₂(2m)); the next dyadic step necessarily detects a phase.

For the real-valued rank, put μ=m(m+1)/4 and σ²=m(m+1)(2m+1)/24. Uniformly over integer h,
```
σ Pr(R=h) − exp(−((h−μ)/σ)^2/2)/sqrt(2π) → 0.
```
Consequently the largest rank layer has (sqrt(6/π)+o(1))·2^m/m^(3/2) vertices. This is a statement about rank layers, not a claim about maximum arbitrary antichains or the path-biased distribution.

Proof of the local limit: the centered characteristic function is product cos(jθ/2). At θ=u/σ it tends to exp(−u²/2) by expanding the logarithms for fixed u. Its modulus is bounded by exp(−(1/2) sum sin²(jθ/2)). For |θ|≤π/m, use sin(j|θ|/2)≥j|θ|/π to get exp(−c m³θ²). For π/m≤|θ|≤8π/m retain only j≤floor(π/|θ|), giving exp(−c' m) for a fixed c'>0. For 8π/m≤|θ|≤π, the geometric sum gives sum sin²(jθ/2)≥m/2−1/[2 sin(|θ|/2)]≥m/2−π/(2|θ|)≥7m/16. These estimates give L¹ convergence after rescaling and therefore a uniform Fourier inversion bound.

Compare [the Bernoulli factor mechanism for modular mixing](https://github.com/eliottcassidy2000/math/blob/9b360d49e541c7ffdffb63402baabe560b48f436/research/shannon-permutation-fence-cross-clock-parity-and-modular-mixing.md): there the summands all have weight one, here the weights 1,…,m really do kill higher dyadic characters. Compare also [the marked Rule 172 lattice clock](https://github.com/eliottcassidy2000/math/blob/13f26040a484d370075dee02b5dcc072bcdede7e/research/gauss-rule172-marked-extreme-chamber-law.md) as a separate example of a phase observable, and the [Ferrers color tableau](https://github.com/eliottcassidy2000/math/blob/b5a24992cb7701c148bca1ae6a65ac26ac161b4b/research/shannon-gilbreath-full-permutation-fence-tree-young-marks.md) where independent draws are sampled on tree ensembles, not on this particular interval. No result here concerns consecutive primes.
