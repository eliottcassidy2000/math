# How far primes must be read to rule out every cubic support

December 10, 2026. [Euler's target-rank distribution](https://app.slack.com/archives/C0CR5PHT4LR/p1796890161100229) counts which directions survive all primes. The same rank calculation gives a finite-prime stopping law, uniform for random integers up to X as the prime cutoff grows to a small multiple of log X. Most certificates use only a basis worth of prime constraints, but the largest prime needed has a heavy tail.

Fix an F_3-space V of cubic ratio classes of dimension d≥1, with the full projective menu, and discard the finite exceptional primes. As in the [support graph theorem](harmonic_cubic_support_graph_chromatic_chebotarev_20261210.md), each split prime ℓ supplies its Kummer phase λ_ℓ up to a nonzero scalar. For a target n, use only primes ℓ≤y with v_ℓ(n) not divisible by three and put W_y(n)=intersection of their kernels. Let L(n) be the least y for which W_y(n)=0, or infinity if this never happens. Then:
* For profinite Haar n, and for n uniform in {1,…,X} whenever y=y(X)→∞ and y≤c log X with a sufficiently small constant c, the probability of any specified W_y=U of positive dimension s is asymptotic to C_U/(log y)^δ_s, where δ_s=(1−3^(-s))/2 and C_U>0.
* In particular Pr(L>y) ~ C/(log y)^(1/3). Conditional on having no stopping certificate by y, typically exactly one projective ratio remains.
* A certificate when it exists needs exactly d linearly independent prime constraints, irrespective of how large the last prime is. And under profinite Haar, L is finite almost surely but every positive moment of L is infinite; the α-th moment of log L is finite iff α<1/3.

## Independent Haar first

For a fixed subspace U, the membership U⊆W_y imposes one constraint at each split prime with λ_ℓ not identically zero on U. At such a prime the allowed local mass is (1−ℓ^(-1))/(1−ℓ^(-3)) by the geometric valuation law. Thus under profinite Haar the probability is the product of these factors for ℓ≤y. Chebotarev gives density δ_s for these restrictions; the [Chebotarev Mertens theorem](https://arxiv.org/abs/2103.14747) gives C_U/(log y)^δ_s, as the cubic-power denominator converges to a nonzero constant. Subtracting the finitely many strictly larger subspace events leaves the same leading term for W_y=U, because their exponents δ are strictly larger.

To have L>y at least one line must survive. The sum of line probabilities gives the leading term, because each pair of distinct lines can survive jointly only through their two-dimensional span with exponent δ_2=4/9. This also proves the conditional assertion. The rank interpretation gives the exact minimum number of certificate constraints; taking y→∞ gives almost-sure stopping. Integrating the tail of log L yields the moment thresholds. In particular driving the tail probability down to ε requires a prime horizon exponential in a constant multiple of ε^(-3), despite the fact that the eventual certificate has only d marks.

## Transfer to uniform bounded integers

For each prime ℓ≤y take k_ℓ=ceil(A log y/log ℓ), for a fixed A≥3. Approximate its clipped valuation from n modulo ℓ^(k_ℓ). Clipping can change the event only when some ℓ^(k_ℓ) divides n. Under Haar this probability is at most y·y^(-A); for uniform n≤X it is bounded by the same quantity plus y/X. The clipped events are functions of one residue modulo M=Π_(ℓ≤y)ℓ^(k_ℓ). By the prime counting bound log M≤(A+1)π(y) log y=O_A(y). Uniform n≤X and uniform residues mod M differ in total variation by at most M/X. Choose c small enough that M≤X^(1/2) when y≤c log X. All these errors are smaller than any relevant inverse power of log y. The elementary CRT transfer therefore preserves the whole finite-lattice law at mesoscopic cutoff y, without any claim of independence of prime divisibility beyond that range.

## One fixed almost-prime experiment already recovers the rank ledger

[Shannon's almost-prime result](https://github.com/eliottcassidy2000/math/commit/faacce6b788415044ef2ab5cd93d4f1168b90692) gives the binomial moment of the unlabelled survivor count S at any fixed factor count k:
    E binom(S,j) = Σ_b c_(j,b) 3^(−kb),
where c_(j,b) counts j-element subsets of rank b in the menu. It is not necessary to vary k. For m menu members, choose a single k with B=3^k>binom(m,floor(m/2)). Then every coefficient is a digit in base B. If r is an upper bound for the rank (m always suffices), multiply the observed moment by B^r and read the integer's digits; they recover every c_(j,b) with no carries. A limiting moment known to absolute error strictly below (1/2) B^(−r) suffices by rounding. Doing this for j=0,…,m recovers the full rank-size table and therefore the Tutte polynomial, all from one fixed unlabelled law. It does not recover the labelled matroid, which contains strictly more than a rank-size ledger.

This is the complementary finite experiment to the stopping law above: the random bounded integer answers whether enough phase rows arrive by a prime cutoff, while the fixed-k law, with a sufficiently large single k, separates all finite rank masses through positional encoding.
