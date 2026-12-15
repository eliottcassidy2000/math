# A rare top-occupancy flag has a first vanishing reinforcement bias

The [pilot overflow limit](https://github.com/eliottcassidy2000/math/blob/488e8c8c9978513855cb070e756253b3c4061e41/research/reconnection-pilot-alphabet-overflow-independent-of-likelihood.md) shows that rare occupancy is asymptotically ancillary at the critical scale. Its detection advantage is not identically zero. With q labels, n/q→λ∈(0,∞), and symmetric initial mass a per label with a/√q→c∈(0,∞), choose b→∞ such that q·Pr(Poisson(n/q)=b)→θ∈(0,∞). Let E_b be the flag that at least one label occurs b times. The fixed-size multinomial null I and the fixed-size Pólya model R satisfy
```
Pr_R(E_b) − Pr_I(E_b) ~ θ exp(−θ) · b²/(2a).
```
The same result holds for the flag that at least one label occurs **at least** b times. It is also the TV of the single flag, which vanishes. This resolves a scale below the first-order joint Poisson/Gaussian limit. It does not identify the finer asymptotic for the number of *distinct* occupied levels, whose event additionally depends on missing lower levels.

## A tilted factorial moment with a fixed-size pilot

Put δ=b²/(2a). For t specified labels with occupancy vector j=(j_1,…,j_t), J the sum of its entries, write
```
L(m,A)=Σ_(i=0)^(m−1) log(1+i/A).
```
Deleting the fixed labels leaves one aggregate cell. The exact log ratio of the Pólya and iid probabilities of these specified occupancies is
```
Σ_i L(j_i,a) + L(n−J,(q−t)a) − L(n,qa).
```
For t≤ceil(log q) and j_i in [b,2b), the last two terms differ by O((J+t)/a): deleting J summands costs O(J/a), and varying the total mass by ta costs O(t/a) using the mass derivative bound O(n²/(qa)²). The first sum is Σ j_i(j_i−1)/(2a) plus O(t b³/a²). In particular if all j_i=b, the ratio is 1+tδ plus a uniform error O(tδ/b + t b³/a² + t²δ²).

For the at-least-b flag, first restrict the specified occupancies to [b,2b). The probability ratio of the true iid joint occupancies to independent Poisson(n/q) occupancies is 1+O((tb)²/q), uniformly in this range. This follows directly from the falling factorial (n)_J and the remaining-cell factor (1−t/q)^(n−J). Under the conditioned truncated Poisson tails, j_i=b+O_P(1) and E[(j_i/b)²]=1+O(1/b), by successive probability ratios at most O(1/b). Averaging the previous expansion therefore gives the same 1+tδ multiplicative change and a uniform o(tδ)+O(t²δ²) error. The truncation misses either model with probability at most q·Pr(N_1≥2b)=q^(−1+o(1))=o(δ). At 2b this follows from Stirling and the exact t=1 probability ratio; beyond 2b the ratio of successive beta-binomial probabilities is bounded by C/(j+1)+C/a<1/2 for large q, and the iid bound is simpler.

In both versions let Z count labels passing the respective (possibly truncated) condition. The iid factorial moments through t≤ceil(log q) are bounded by C^t by the same comparison with independent Poisson occupancies, and for fixed t tend to θ^t. The reinforcement changes them by the factor just computed.

## Inclusion–exclusion at the scale of the bias

Apply the two consecutive Bonferroni bounds for Pr(Z=0) truncated at order ceil(log q). Their errors are bounded by a corresponding factorial moment divided by its factorial, which is o(δ) in both models. Subtract the expansions. Uniform errors sum to o(δ), since Σ C^t(t+t²)/t! is finite. The leading difference in the zero-count probabilities is
```
δ Σ_(t≥1) (−1)^t t θ^t/t! = −δ θ exp(−θ).
```
Taking complements yields the positive flag shift. The key distinction from the limiting TV statement is that a fixed-order Poisson approximation alone does not control errors on this smaller scale. No Poissonization of the draw total has been used.
