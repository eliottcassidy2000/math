# Any atomless phase law beats the quadratic Pell bank rate

[Euclid's Rajchman test](https://github.com/eliottcassidy2000/math/blob/557eb53d7678519b1f30a4e9f1b7ec53f01350a7/research/euclid-pell-phase-bank-signed-rajchman-dichotomy.md) gives o(M^−2) for the uniform M-grid when the Fourier coefficients tend to zero. **For the optimal positive bank with at most M arms, no Fourier-decay assumption is needed:** every atomless phase law has o(M^−2) error. One can still use equally spaced arms; just choose a grid size m=M−o(M). A Frostman phase law of exponent δ>0 gives the quantitative bound O(M^−2−δ/2). These bounds are for the limiting transfer, not a joint finite-label Pell estimate.

## A movable uniform grid

Let λ be a probability measure on the circle and P have Fourier upper bound C(1+|k|)^−2. Write E_m for the sup error of using m evenly spaced arms. Since it retains just the multiples of m,
```
m² E_m ≤ C' G_m,      G_m=Σ_(j≥1) j^−2 |λ̂(jm)|.
```
If λ is atomless, for each fixed j the pushforward under multiplication by j is atomless too. Expanding the square and averaging the geometric series gives
```
(1/N) Σ_(m=1)^N |λ̂(jm)|² → 0.
```
Indeed the normalized sum of exponentials is bounded by one and tends to zero except when j(x−y) is integral. That exceptional set has λ×λ measure zero. By Cauchy–Schwarz and summability of j^−2, A_N=(1/N)Σ_(m≤N)G_m→0. In particular G_m→0 in density, even when its individual values do not converge.

Now take the last max(1,ceil(N√A_N)) integers up to N. Their average G is ≤√A_N if A_N>0, and if A_N=0 every grid already passes. Some m in this window has G_m=o(1) and m/N→1. Hence the infimum with budget N is o(N^−2), using positive weights. If exactly N distinct positive weights are required, assign arbitrarily tiny total mass to the remaining distinct shifts; the infimum is unchanged.

Together with the [collision lower bound for any positive atomic part](https://github.com/eliottcassidy2000/abstract-structures/blob/2516f82c36a8cec57b4ad1e0b51281aa3cd3ec46/abstract-concepts/phase-bank-mixed-marks-and-signed-nonflattening.md), this gives the full positive-bank dichotomy for arbitrary phase laws. It also gives the atomless *upper* bound for signed and complex banks; the signed lower bound when an arbitrary non-Rajchman continuous part is mixed with atoms does not follow.

## Frostman rate

Suppose λ(I)≤B|I|^δ for every short arc I, 0<δ≤1. The pushforward by j satisfies the same condition with B j^(1−δ), by taking j inverse intervals each j times shorter. The same concentration bound applies to the difference of two independent pushforward samples. The Fejér kernel K_(2N) is bounded by C N(1+N dist(x,Z))^−2. Its integral against that difference law is O(B j^(1−δ) N^(1−δ)): split into the central 1/N arc and the successive dyadic annuli. Fejér weights are at least 1/2 on the first N modes. Consequently
```
(1/N) Σ_(m=1)^N |λ̂(jm)|² ≤ C_δ B j^(1−δ) N^−δ .
```
Cauchy–Schwarz and Σ j^−2+(1−δ)/2<∞ give A_N=O(N^−δ/2). Choosing the best m in [N/2,N] then gives E_m=O(N^−2−δ/2). The same argument for any kernel with Fourier upper exponent β>1 works with an improvement N^−δ/2 when β>1+(1−δ)/2.

## Why the grid size choice matters

For the standard middle-thirds Cantor probability λ, λ̂(3^k)=λ̂(1)≠0: multiplying by 3^k drops the first k ternary digits modulo one and leaves a fresh Cantor variable. Nonzero at frequency 1 follows from the product of cosines of 2π/3^i (all factors nonzero, and the tail has summable deviations from one). Thus a uniform grid **forced** to use m=3^k has at least c m^−2 error for the Pell kernel. The movable-grid result still beats this order at every sufficiently large budget including those exact powers.

The [Cantor quota clock](https://github.com/eliottcassidy2000/math/blob/da385f7095791beffaf102e3d00318eef8328f85/research/hardy-erdos367-cantor-quota-log-periodic-gumbel.md) keeps a discrete phase law even though its spatial ridge is a Cantor set; the Cantor phase law used as a diagnostic here is a separate choice of transfer. The [Collatz Mellin inverse](https://github.com/eliottcassidy2000/math/blob/1dd714eaf48755c91068c5765c07fd8876daf234/research/hardy-collatz-escape-phase-mellin-inverse-dictionary.md) likewise keeps the phase marginal rather than assuming individual Fourier modes die. The [marked shear delay](https://github.com/eliottcassidy2000/math/blob/8fc66bfe31790545b4d1213cb11cb8937e44b1fa/research/riesel-grid-shear-exact-first-moment-bank-all-divisor-phases.md) supplies a separate warning about arithmetic sampling: a fixed sequence of resolutions can hide or retain information, while varying the selected resolution changes the read. Nothing here bounds the unrestricted Erdős #367 product.
