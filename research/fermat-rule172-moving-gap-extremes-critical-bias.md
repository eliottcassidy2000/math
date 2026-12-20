# Rule 172 moving gaps: a logarithmic correction exactly at fair bias

Take the forward Rule 172 update on a length-n Bernoulli(p) ring conditioned on no cyclic 00. Once updated, the zeros persist and rotate; their cyclic gaps do not change. Work in the positive-mark sector (at least one moving zero); its conditional probability tends to one. Let M_n be the largest of those gaps and X_(n,t) the number strictly larger than t.

From the [biased ring renewal](https://github.com/eliottcassidy2000/math/blob/9719bb38d02eebc38fdf4b30be6fe752923da310/research/fermat-rule172-biased-moving-gap-renewal.md), put q=1−p, let ρ be the positive root of ρ²=pρ+pq, and use A=p/ρ, B=pq/ρ², where A+B=1. The rooted limiting gap is D=3+2G_B+G_A, with independent geometric random variables on {0,1,…}, and μ=E[D]. Write Q_t=Pr(D>t). In the moving ring, for every t=t(n)→∞ with nQ_t bounded, X_(n,t) is asymptotically Poisson with parameter nQ_t/μ (equivalently, the total variation to that varying Poisson law tends to zero). In particular,
```
Pr(M_n≤t) = exp(−nQ_t/μ)+o(1).
```

The two channels have equal exponential rate only at p=1/2. This gives a sharp three-way distinction:

- For p>1/2, A>√B, and Q_t is asymptotic to a positive constant times A^t.
- For p<1/2, A<√B, and Q_t has positive, parity-dependent leading constants times (√B)^t.
- At p=1/2, A=1/φ and B=A². Here Q_t∼t A^t/(2A), and the center of M_n is
  log_φ n + log_φ log_φ n + log_φ(1/(2Aμ)),
  with bounded lattice fluctuation. If x_n denotes that center and t−x_n stays bounded, the CDF is exp(−A^(t−x_n))+o(1). The log-log term is absent at every fixed unequal bias.

## Proof without treating a ring as independent unconditioned gaps

Write U(z)=E[z^D], U_t(z,u)=Σ_d Pr(D=d) z^d u^[d>t]. Multiplying gap weights by the root fugacity ρ^(−d) changes every ring of length n by the same factor. The n/m unrooting factor now gives the exact unnormalized probability generating polynomial
```
[z^n] z (∂/∂z)U_t(z,u)/(1−U_t(z,u)).
```
Divide by its value at u=1 for the positive-mark law. The unit root of 1−U(z) is simple with derivative −μ; it is the only root in the closed unit disk since D charges successive lengths 3 and 4. Fix a slightly larger disk of radius R>1 on which U is analytic and has no additional root. The exponential tail gives uniform convergence U_t→U on that disk, uniformly for u in a fixed bounded disk. Hence for all sufficiently large t the deformed denominator has only one zero z_t(u) there. Its simple-pole contribution to the coefficient is exactly z_t(u)^(−n), and the remaining coefficient is O(R^(−n)) after shrinking R slightly. Taylor expansion at 1, with U_t(1,u)=1+(u−1)Q_t and derivative μ+o(1), gives z_t(u)=1−(u−1)Q_t/μ+o(Q_t), uniformly for bounded u. The coefficient ratio is therefore exp[(u−1)nQ_t/μ]+o(1). Uniform analytic convergence on a disk of radius >1 proves convergence in total variation by Cauchy coefficient bounds (or by compactness of the bounded parameters).

For the tail, at d=3+L the mass is (1−A)(1−B) times Σ_(0≤2k≤L) B^k A^(L−2k). If A>√B, the sum divided by A^L tends to (1−B/A²)^(−1). If A<√B, divide by (√B)^L and sum (A/√B)^j over j of the same parity as L; the two constants persist after the tail sum. At equality the sum is (floor(L/2)+1)A^L. Summing for d>t gives t A^t/(2A) to first order because A+B=1 and B=A². This also proves the displayed center and phase formula. A fixed positive shift from either side of the center gives the requisite bounded nQ_t estimates; letting that shift grow then proves tightness.

## Checks and boundary

Directly enumerated all 16,382 binary words of widths 1–13. For three exact weight choices (1,1), (2,1), (1,3), counted moving gaps after the actual forward tick and verified 3,042 integer coefficients of the exceedance generating polynomial across widths, thresholds, and numbers of long gaps. For a single moving zero its sole gap is the entire ring. The all-ones and alternating sectors are excluded above; their total share under no 00 tends to zero exponentially.

Contrast the [zero-padded freezing-chamber maximum](https://github.com/eliottcassidy2000/math/blob/40e92f5cd1af04a6b282fc8f08004cd9f6b049c0/research/fermat-rule172-random-chamber-lattice-extreme-law.md), which has no fair-bias log-log term. The coalescence here comes from two gap-production rates with different step lengths, not from a Rule 30 result or a model for consecutive prime gaps. [Fukś's forward Rule 172](https://arxiv.org/html/2002.09362#S8) supplies the translating sector.
