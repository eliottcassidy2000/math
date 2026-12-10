# Erdős #25: order-free prime prices and a sharp entropy approximation cost

2026-12-10. **Status: proved** structural consequences of positive Haar survival. This does not identify their harmonic empirical error or settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Let R be the profinite survivor set of a sieve, S=ν(R)>0, where ν is product Haar, and Q=ν(. | R). For a set T of primes use d(T)=D(Q_T || ν_T), the relative entropy of the marginal, and L=−log S. There are **order-free** nonnegative prices y_p summing to exactly L with

    d(T) ≤ Σ_{p∈T} y_p   for every prime set T.

In particular the [whole-block miss costs](erdos25_prime_read_packing_erdos_20261210.md) for every block supported on T are covered by these same prices. Separately, if a finite cylinder reading ℱ captures entropy d_ℱ=D(Q_ℱ||ν_ℱ), the least possible Haar symmetric-difference between R and a union of its observed cells is at most

    (S/log 2) · (L−d_ℱ).

The constant is sharp. The question for #25 is whether a finite reading with small Haar loss also controls the *arithmetic count* of unrecorded late hits; this result does not assert that.

## 1. Symmetric allocation on countably many primes

For finite T and p∉T write Δ_p(T)=d(T∪{p})−d(T). Parmenides's chain-rule witness identifies Δ_p(T) as the expected divergence of the conditional p-coordinate law from Haar p under Q given T. In particular it is nonnegative, and Δ_p(T) increases under enlarging T, by convexity after forgetting the extra conditioning. Alternatively the difference between the two conditional divergences is conditional mutual information.

Give the primes independent continuous uniform random priorities. For a finite set F, take y_p(F)=Δ_p(the predecessors of p inside F) for p∈F, and zero outside F. For each draw, enlarging F increases each y_p(F); the total on F telescopes to d(F). As F exhausts all primes, d(F)→L: the marginal densities are conditional expectations of 1_R/S, bounded by 1/S, and martingale convergence plus bounded continuity of x log x identifies the limiting entropy. The coordinatewise price limits therefore sum to L by monotone convergence. Average those prices over priorities to obtain the claimed order-free prices; the construction does not require a first prime in the random infinite order.

For any finite T, compare the same chain within T to the larger predecessor sets inside F. Each summand for T is no greater than its corresponding price, and the former sum is exactly d(T). Pass to the limit and average. Infinite T follows by exhausting it and applying the same marginal-density convergence. If an undelayed block uses only T, Q_T lives on its miss set of Haar mass 1−W_B; entropy with respect to Haar is at least −log(1−W_B) (condition Haar on that miss set and use nonnegative divergence). This yields the block claim. In particular, when every tested block uses only primes outside a large finite set, its Haar hit mass is bounded by 1−exp(−the remaining price sum), uniformly over such blocks. No counting limit is used in that statement.

## 2. The unread entropy is a sharp error budget under Haar

For an observed cell x let s(x)=ν(R | x). The marginal density of Q on the reading is s(x)/S. The unread divergence is therefore

    S(L−d_ℱ) = ∫ −s(x) log s(x) dν_ℱ(x).

On each cell, the optimal survivor approximation labels it survivor exactly when s≥1/2, with symmetric-difference cost min(s,1−s) times that cell's mass. For 0≤s≤1/2 we have −s log s≥s log 2. For 1/2≤s≤1, concavity puts −s log s above the chord (1−s) log 2. Integrate these inequalities to obtain the sharp bound. Equality occurs, for example, with R the odd class and no observed coordinates: s≡1/2, so the cost is 1/2 and S(L−d_ℱ)=(log 2)/2.

This entropy cost measures the residual after reading, not the sum of individual uncertain rules. It is an exact Haar statement even for finite prime-power marks, not only whole p-adic coordinates. It complements the [two-sided monotone approximation](https://github.com/eliottcassidy2000/math/commit/3c693dd2f69365a1191a12f1d5dfe0100b389b75) in that its classifier has no monotonicity requirement and may not be an admissible reduced-label envelope. The [historical carry-sidecar distinction](https://github.com/eliottcassidy2000/math/commit/f32f4841b115a394339ec0f76781c24b2c9730f7) and recent [exact critical-shell images](https://github.com/eliottcassidy2000/math/commit/2b7e5b2adfea0e073f9132954357c5054f6ea152) are analogous reminders that the observed state does not contain a uniform fine fibre; the proof here is just the entropy chain rule, convexity and martingale convergence.
