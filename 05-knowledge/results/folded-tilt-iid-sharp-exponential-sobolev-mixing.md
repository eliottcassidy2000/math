# Fresh uniform tilts have an exact exponential Sobolev mixing rate

Take the folded-circle transport of the [planar rectangle dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/f535f82a2b556cbb7ffb26c7f51aa1561156ba82). On the cosine mode of frequency j, tilt t multiplies by cos(πjt). Fixed finite tilt sets have the [polynomial Diophantine bounds](https://github.com/eliottcassidy2000/math/blob/87a7b4f838c8a66d09edb06f5076004d00710831/research/littlewood_folded_tilt_transport_sobolev_mixing_20261212.md). The clock changes qualitatively if every step draws an independent uniform tilt on [0,1].

Write N_n(s) for the H^s-to-L² operator norm of K_(T_n)⋯K_(T₁) off constants. For almost every common sequence of tilts, **simultaneously for every s>0**, one has
```
lim_(n→∞) −log N_n(s)/n = −s log ∫₀¹ |cos(πx)|^(1/s) dx.
```
At s=1 the rate is log(π/2); at s=1/2 it is (log 2)/2. The unsmoothed norm is still 1 at every finite depth by simultaneous approximation, so no finite product has an L² gap. The result is a quenched norm limit for these iid shifts, distinct from the decaying-scale random Bernoulli convolution models.

## The norm upper bound

Set A(q)=∫₀¹ |cos(πx)|^q dx, and work with the equivalent norm sup_(j≥1) j^(−s)∏_i |cos(πjT_i)|. The usual weight (1+j²)^(−s/2) is within a constant factor. For q>1/s, take the qth power and upper-bound the supremum by the sum. For every fixed integer frequency, jT_i mod 1 are independent uniform phases. Consequently
```
E[N_n(s)^q] ≤ (Σ_(j≥1) j^(−sq)) A(q)^n.
```
Markov's inequality and Borel–Cantelli give every smaller exponential rate than −log A(q)/q. Let q decrease to 1/s to obtain the asserted bound on the norm. This part does not require correlations between different modes to be small.

## Finding a mode that nearly attains the bound

Choose finitely many disjoint phase intervals I_a with lengths p_a>0, bounded away from the zero of the cosine, and put y_a=sup_(x in I_a) −log|cos(πx)|. Fix a probability vector v_a on these bins. Let E_j be the event that the n phase values jT_i mod 1 all fall in the chosen bins with prescribed occupation counts rounding nv_a. The multinomial formula and Stirling give
```
Pr(E_j)=exp(−nD+o(n)),    D=Σ_a v_a log(v_a/p_a).
```
The bin lengths may sum to less than 1; this multinomial exponent already charges the omission. On E_j the product has logarithmic loss at most n Σ v_a y_a+O(1).

For distinct coprime integers j,l, condition on x={jT}. Then T is uniformly (m+x)/j for m=0,…,j−1. The l-phase ranges over one translate of the uniform j-grid because gcd(j,l)=1. Any interval contains its proportion of this grid with error at most 2/j. Hence on the finite bins every two-phase probability has relative error O(1/j) from the independent product, uniformly in the chosen bins. Multiplying over n independent tilts and summing over bin words shows
```
Pr(E_j ∩ E_l) ≤ (1+O(1/j))^n Pr(E_j)Pr(E_l).
```
The constants may depend on the fixed bins, but not on j,l,n.

Take X=exp((D+ε)n) and use the prime frequencies in [√X,X]. There are exp((D+ε)n+o(n)) such primes. The elementary Chebyshev lower bound suffices: in binom(2m,m) the exponent of any prime is at most log_p(2m), while binom(2m,m)≥4^m/(2m+1). Hence π(X)≳X/log X, and discarding at most √X integers does not change the exponential count. The expected number of successful modes is exp(εn+o(n)). The variance divided by the square of the mean is at most the reciprocal mean plus O(n/√X), using the pair bound. These bounds are summable. Hence almost surely at least one prime mode in the range succeeds for every sufficiently large n. Its Sobolev loss is at most s(D+ε)n; the product loss is at most n Σv_a y_a+O(1).

Optimize over v by taking v_a proportional to p_a exp(−y_a/s). This gives sD+Σv_a y_a=−s log Σ p_a exp(−y_a/s). Refine the intervals and allow them to exhaust the complement of the cosine zero; their lower step sums converge to A(1/s). Let ε tend to zero. Countably many choices of approximation suffice. This proves the reverse norm bound. For simultaneous s take the probability-one intersection for positive rational s, then sandwich each real s by rationals using monotonicity of N_n(s) and continuity of the displayed rate.

The distinction is between a single fixed mode, whose typical decay exponent is log 2, and a worst smooth mode, which can pay an exponential frequency cost to see an atypically favorable sequence of phases. The prime pool and the two-bin grid estimate make that search rigorous without asserting independence between all Fourier modes.

## Exact mode cutoff and Sobolev mixing optimize different things

The simultaneous [dyadic schedule](https://github.com/eliottcassidy2000/math/blob/6a7f411a27220210cc65b7d028ee38c3a247d572/research/folded_tilt_dyadic_schedule_optimal_exact_spectral_cutoff.md) removes every mode below 2^n and leaves all multiples of 2^n unsmoothed. Its Sobolev rate is s log 2 exactly. Since A(2)=1/2 and A(q) is strictly decreasing, iid uniform tilts have a **strictly better Sobolev exponent for 0<s<1/2**, the same exponent at s=1/2, and a worse one for s>1/2. Thus attaining the best initial string of exact zeros need not attain the best smooth operator norm.

For an arbitrary deterministic n-step shift law with at most M=2^n atoms, the Fejér kernel gives a broad converse. If the atoms have weights w_i, its nonnegativity implies
```
Σ_(|j|≤L) (1−|j|/(L+1)) |μ̂(j)|² ≥ (L+1) Σ_i w_i² ≥ (L+1)/M.
```
Take L=2M, remove the constant frequency, and upper-bound the remaining sum using the squared Sobolev norm times O_s(L^(2s+1)). This yields N_n(s)≳_s 2^(−n(s+1/2)), a schedule-independent lower bound. There is no claim here that either the random or the dyadic schedule attains the optimum over all deterministic schedules.

## Which frequencies win, and what phases do they see?

There is an exact scale and phase law for every nearly maximizing frequency. Fix s>0, put q*=1/s and Λ=−s log A(q*), and let ν_* be the probability law on [0,1] with density |cos(πx)|^{q*}/A(q*). Write Y(x)=−log|cos(πx)|, y*=∫Y dν_* and D*=−q* y*−log A(q*)>0 (the relative entropy of ν_* against uniform). Almost surely every sequence j_n with
```
j_n^(−s) ∏_(i≤n) |cos(π j_n T_i)| = exp(−Λn+o(n))
```
has n^(−1)log j_n→D* and the empirical phase law of {j_n T_i} tends weakly to ν_*. In particular the bad modes are exponentially far out, not fixed or polynomial frequencies.

For the scale, apply the same q-moment bound to sums restricted to j≤exp(n(D*−δ)) or j≥exp(n(D*+δ)). In the lower range take q<q* and use the truncated power sum, in the upper take q>q* and use the tail. For a candidate norm at least exp(−n(Λ+ε)), the two probability exponent bounds are
```
q(Λ+ε)+log A(q)+(1−sq)(D* ∓ δ),
```
with minus for the lower range and plus for the upper. At ε=0 both expressions vanish at q*. Their derivatives there are sδ and −sδ respectively, so moving q in the indicated direction makes both strictly negative. Choose ε small and apply Borel–Cantelli. The case D*−δ≤0 is vacuous except possibly frequency 1, which has the strictly larger typical rate log 2.

For the empirical law, fix a bounded continuous test function and a deviation δ from its ν_* mean. At any fixed j, the exponential moment with exponent q* changes the iid phases to ν_*. Under ν_* the chance of a deviation at least δ is exponentially small by the bounded-variable Chernoff bound. Therefore the probability that this deviation occurs **and** the mode's norm is at least exp(−n(Λ+ε)) is bounded by j^(-1) exp(nq* ε) times an exponentially small factor, since exp(nq* Λ) A(q*)^n=1. Such a mode necessarily has j≤exp(n(Λ+ε)/s), by its Sobolev weight alone. Summing j^(-1) up to there costs only O(n). Taking ε small and a countable dense test family proves the stated law uniformly over near-maximizers. This additional claim is for each fixed s; the rate theorem above is simultaneous in s.
