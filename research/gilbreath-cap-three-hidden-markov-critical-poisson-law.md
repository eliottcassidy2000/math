# Critical Poisson law for robust cap-three walls with hidden Markov marks

The [two-state Markov threshold](https://github.com/eliottcassidy2000/math/blob/8b2915c1de061ca56e0ee8a654711f7668d22f32/research/gilbreath-cap-three-markov-erasure-threshold.md) reads persistence rather than the one-site histogram. With finite hidden memory the exact persistence becomes a Perron root, and at criticality the **anchored** deficiencies are asymptotically Poisson. This concerns the cap-three comparison model, not a cap or law for primes.

## Model and statement

Let P be a strictly positive finite stochastic matrix, π its stationary law, and let b∈{0,1} be the emitted mark, with conditional emissions e_b(s) at hidden state s, independent given the hidden chain. Deterministic emissions are allowed; both letters must be supported somewhere. Write T_b=P diag(e_b), ρ=ρ(T₀)∈(0,1), and let λ(z) be the analytic simple eigenvalue of T₀+zT₁ at ρ. Choose positive right and nonnegative left Perron vectors r,l, with l·r=1. Put
```
κ = (π diag(e₁) r) (l·1),
C_e = κ (λ′(0)/ρ)^e / e!.
```
Fix an erasure budget e. Let I_i=[l_i,r_i] be the cap-three essential intervals, whose starts are consecutive and lengths nondecreasing, and let A_i say that the immediately preceding mark is 1 and that I_i has at most e marks. Away from the protected boundary, an interval of length k has anchored failure probability
```
P(A_i) ~ C_e k^e ρ^k.
```
For any sequence of finite lists of essential free intervals, with minimum length K→∞ and mean anchored count μ_K→μ finite, the count of A_i converges in total variation to Poisson(μ). The lists need only increasing starts and nondecreasing lengths for the count assertion. If their starts are consecutive as in the record construction, the probability of surviving every e-mark erasure tends to exp(−μ). In particular one record run at depth k with L∼μ/(C_e k^eρ^k) has this exact limiting robust mass.

For an infinite wall with no too-short essential interval the probability of robust survival is positive exactly when Σ_k ΔL_k k^e ρ^k<∞. A protected prefix may be fixed before the free tape is sampled; use a stationary free tape for the stated critical constants.

## Perron prefactor and uniform low-count bounds

Restrict T₀ to its positive-emission columns to see a positive block; the omitted columns are zero. The Perron eigenvalue is simple and strictly separated in modulus, and λ′(0)=l T₁ r>0. The upper bound ρ<1 follows since the positive chain has a uniform positive probability of emitting 1 at its next step. The anchored generating function is the exact finite expression
```
π diag(e₁) (T₀+zT₁)^k 1.
```
On a sufficiently small complex disk it is g(z)λ(z)^k plus a uniformly exponentially smaller analytic term, by spectral projection around the simple eigenvalue; g(0)=κ. Cauchy's formula and λ(z)/ρ=1+(λ′(0)/ρ)z+O(z²) give the stated prefactor, since for fixed e only the highest coefficient contributes to leading order in k. The unanchored formula uses π in place of π diag(e₁) and differs only by its positive constant.

We also need a uniform word bound: for any word of length k having ≤e ones, its probability from any hidden starting state is comparable to ρ^k, with constants depending only on the model and e. For the upper bound, split into the zero-runs and at most e single-letter matrices T₁, using ∥T₀^s∥≪ρ^s. For the lower bound note T₀^s 1≥cρ^s 1 uniformly in s and T₁1≥c·1, due to positive P and a nonempty support for each emission. Iterating from the right gives the result. In particular, conditional on A_i, the chance that any particular site in I_i is marked is O_e(1/k); compare the counts of low-count words containing that site with all low-count words. The bound is zero for e=0.

## Poisson proof: remove clumps by the named predecessor

Set each support to [l_i−1,r_i]. Let its dependency neighborhood consist of supports within K sites (all intersecting supports included). If j>i overlaps i, put d=l_j−l_i≥1. Its marked predecessor lies in I_i, costing O_e(1/K) conditional on A_i. Moreover the part of I_j strictly to the right of r_i has length r_j−r_i≥d, and must contain ≤e marks. Conditional on the entire past through r_i, its probability is bounded by C_e(1+d)^eρ^d (alter the constant to bound the supremum over larger tail lengths). Therefore
```
Σ_{j>i, overlapping} P(A_i∩A_j) ≤ O_e(P(A_i)/K),
```
because the positive d are distinct and the geometric-polynomial series is summable. For nonintersecting supports, a conditional future event is bounded by a constant times its stationary probability, uniformly in the previous hidden state. Both the near-disjoint joint term and the product-of-probabilities term tend to zero after summation. In fact for fixed i there are at most |I_i|+K+O(1) later neighbors and their probabilities are bounded by C_e |I_i|^eρ^|I_i| for large K, since lengths do not decrease. Summing all i costs O(μ_K K^(e+1)ρ^K).

For the distant conditional term, condition on the entire exterior hidden/emission history at distance at least K from the support. The hidden bridge over the support weights each internal hidden path by a left and a right boundary factor. Uniform geometric convergence P^n(s,t)=π(t)(1+O(γ^n)) with γ<1 makes their normalized product 1+O(γ^K), relative to the stationary path probability, uniformly in the internal path and its length. The same bound holds upon conditioning on the smaller sigma-field of distant events. Thus the third dependency term is O(μ_K γ^K). The [Arratia–Goldstein–Gordon three-term bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf) applies and all three terms tend to zero when μ_K stays bounded. A boundary test with no available predecessor contributes O(K^eρ^K). If starts are consecutive and a deficient interval other than the first had an unmarked predecessor, the preceding, no-longer interval would also be deficient. The earliest deficiency is therefore anchored, unless it is the first interval. This identifies absence of anchored defects with survival up to the vanishing first-interval error.

## Infinite threshold and a two-statistic counterexample

For convergence, first condition a finite free prefix to all ones, covering enough essential intervals that the sum of unconditioned deficiency probabilities in the tail is arbitrarily small. This event has positive probability. Given any hidden history at the cut, the next-state probability vector is coordinatewise comparable to that from any other history by strict positivity of P, so the future law admits a fixed likelihood-ratio bound independent of the prefix length. The all-one prefix gives every crossing test at least as many marks as any other prefix. Averaging over alternative prefixes bounds every conditional later deficiency probability by a constant times its unconditional probability. A union bound now leaves positive mass. A too-short interval is of course impossible to repair against e erasures.

For divergence, anchored probabilities are comparable to unanchored ones. The at-most-e charge for overlapping occurring anchors from the earlier note still applies. For disjoint supports the relative Markov mixing bound controls the covariance by a constant times P(A_i)γ^d, with distinct distances d for fixed i. Therefore variance is O(mean) and avoiding all infinitely many anchors has probability zero. These convergence/divergence arguments also work for bounded away from zero time-inhomogeneous hidden transitions with uniformly positive support for both output letters, if one phrases the criterion using the actual sum of deficiency probabilities instead of a stationary Perron constant.

The one-site histogram *and* P(0→0) can agree without agreeing on the threshold. Take symmetric hidden transitions with stay probability 9/10, and emit zero with probabilities 9/10 and 1/10 in the two hidden states. The visible zero density is 1/2 and the one-step conditional zero persistence is 189/250. But ρ=(45+√1305)/100≈0.81125. A fair ordinary Markov tape with the same one-step conditional probability instead has ρ=189/250. Record increments growing like (5/4)^k along sufficiently separated record starts give positive erasure-robust mass for the Markov tape and zero for the hidden tape, at every fixed e after avoiding short tests. In the prime application it is therefore a long extreme-run statistic, not merely a one- or two-point calibration, that this model suggests measuring.

Three archive draws: [Poisson omission moment certificates](https://github.com/eliottcassidy2000/math/commit/e686a6fedd01433422f04bb8ea543bd1ca312d38) distinguish a zero-count probability from the existence of a Poisson law; [the Krawtchouk sector carrier](https://github.com/eliottcassidy2000/math/commit/4187cd220ae7cb38fb42bcae9108ac60e39e57ce) also keeps the relation after summing marginal observations; [the marked Heisenberg tower](https://github.com/eliottcassidy2000/math/commit/fd09e50abe99a13b1f9ab34ff4b8e1347e472585) is a separate reminder that named local marks can matter after passing to a coarser invariant.
