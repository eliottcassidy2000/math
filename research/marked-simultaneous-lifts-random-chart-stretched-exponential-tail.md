# A stretched-exponential random-chart tail for simultaneous retained minors

Fix k<m≤n with the robust local bank condition feasible over every prime field. Choose a k-by-n chart uniformly modulo M=2^s, conditioned on every m-column set having rank k modulo 2. Let H be its least sup-norm height among integer lifts for which every retained m-set generates Z^k. There are positive constants c,η and an integer K depending only on k,m,n such that for large R

    limsup_(s→∞) Pr(H>RM) ≤ exp(−c R^η/(log R)^(K−1)).

The modulus tends to infinity first. In particular all fixed quantiles of H/M are bounded independently of M, and a slowly increasing height allowance makes the limiting failure probability smaller than any power of the allowance. This is not an exact tail, an estimate uniform in growing R and M, or a new worst-chart ceiling. It extends the qualitative large-deviation conclusion from [random primitive vectors](https://github.com/eliottcassidy2000/abstract-structures/blob/d687c540c32686d0b497d9eeebaf51da15edf271/abstract-concepts/marked-dyadic-primitive-lift-height-exact-tail.md) to common lifts across all retained minors.

## Use one line with uniformly bounded veto multiplicity

Let K=k·binom(n,m) and fix P₀>max(n,2K,2). For each odd prime p≤P₀ prescribe a good chart and let Q be their product. Lift the random chart to the representative A₀ in [0,MQ) at each entry satisfying those prescriptions. Put V_(i,j)=j^(i−1) on the k-by-n column labels j=1,…,n, and try

    A_t = A₀ + MQ t V,     1≤t≤R₀.

The height is O(MR₀). For p>P₀, any k specified columns of V have nonzero Vandermonde determinant mod p. Thus for each m-set, one chosen k-column minor of A_t is a degree-k polynomial in t with nonzero leading coefficient mod p. The union of all rank-failure events at p excludes at most K residues of t, independently of A₀.

## Deterministic survivors through a small power of the line length

Condition on all residue patterns for p≤z=R₀^η, with η a sufficiently small positive constant depending on K. There are at least c₁ R₀/(log R₀)^K addresses t surviving those primes. Indeed the number excluded at each prime is ν(p)≤K and is zero for primes ≤P₀. CRT gives the count of each squarefree intersection as R₀ g(d)+O(K^ω(d)), where g(d)=∏_(p|d)ν(p)/p. The upper sieve-dimension product bound of dimension K follows from ν(p)≤K and Mertens, and the product of survival factors is at least a constant times (log z)^(-K). Use the [fundamental lemma in bounded sieve dimension](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with level R₀^(1/2): the remainder is O(R₀^(1/2)(1+log R₀)^(K−1)) since K^ω(d)≤d_K(d), and a fixed sufficiently small η makes the relative sieve error less than one half. This part makes no random assumption on the residue patterns.

## Independent prime totals, not independent addresses

In the limiting random CRT model the A₀ entries modulo primes >P₀ are independent uniform across primes. The scalar MQ modulo such a prime may depend on s, but division by MQ makes the line equally distributed with intercept uniform and the fixed direction V, so the finite-prime laws are independent of s. For p>z let X_p count *all* t on the line that fail at p, even if they were already excluded at smaller primes. These independent variables satisfy

    X_p ≤ K(1+R₀/p) ≤ U := 2KR₀/z,
    E X_p ≤ C R₀ p^(−(m−k+1)).

The expectation is the usual union bound over retained m-sets and hyperplanes for a uniform k-by-m matrix. By convexity e^(θX_p)≤1+(X_p/U)(e^(θU)−1). Choose θU=(m−k)log z/2 and sum logarithms of moment bounds. Since Σ_(p>z) E X_p≪R₀ z^(−(m−k)), this gives

    log E exp(θ Σ X_p) ≪ θ R₀ z^(−(m−k)/2).

If no address works, the large primes must veto at least c₁ R₀/(log R₀)^K survivors, counted with multiplicity or not. The expectation term is negligible compared with the corresponding Markov exponent. Thus failure has probability at most exp(−c₂ z/(log R₀)^(K−1)) in the CRT model. The lower sieve and the exponential tilt have distinct jobs: a prime may veto several addresses, but it cannot spend an unlimited number of vetoes.

## Transfer for each fixed allowance

Fix R₀ before letting s grow. Given any good mod-two chart, the entries of A₀ are independent in arithmetic intervals of step 2Q and length M/2 (the arbitrary admissible mod-two chart is then averaged back in). For each named t the shift MQ t V changes only the interval starts. Primes between a growing finite cutoff Y and the box length M/2 have total failure probability O(Σ_(p>Y)p^(−(m−k+1))) by the rank count and the at-most-2/p per-entry residue bound. For primes above the box length use the [large-prime pivot lemma](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f4c77522b944e019d533994462eff49fa8133d3b/sources/marked-robust-banks-polylogarithmic-height-ceiling.md) with interval size M/2 and entry heights O_{R₀}(M). The determinant proof gives O_{R₀}(1/M), because the logarithm of the entry height is O(log M) for each fixed allowance. Union over the finitely many addresses. Consequently the event that the line never works converges to its CRT value first as M→∞ and then Y→∞. Rescale R₀ by a fixed constant to account for the height multiplier Q and V. No rate allowing R to grow with M is claimed.

## Archive crosswalk

- [July residue-factoring barrier for tournament maps](https://github.com/eliottcassidy2000/math/blob/87a99942ec222b81620ca3d1922e84723875ec5d/01-canon/theorems/THM-642-the-image-census-and-residue-factoring-barrier.md): finite residue viability and a height-relevant count are separate. Here the line sieve explicitly bounds the count surviving every small prime, rather than just exhibiting local feasibility.
- [August Hadamard multiplier counterexample](https://github.com/eliottcassidy2000/math/blob/f068e2d020d489da1eb13cf1a966932e6e3fe0c9/01-canon/theorems/THM-3021-the-hadamard-multiplier-question-is-false-and-sfc2-is-appell-squarefreeness.md): multiplicity becomes uncontrolled when a polynomial can vanish identically in a projection. The Vandermonde leading minor prevents that here at each large prime.
- [November ordinal-sum monoid and its address coordinate](https://github.com/eliottcassidy2000/math/blob/a76d055e2538c940255f37db00345339a6b92d5b/05-knowledge/results/residues_monoid_tower_tree_20261116/MONOID.md): a common marked address must satisfy the local tests simultaneously. The candidate line here freezes one such address, but the resulting random-chart bound is not a descent or height estimate for genuine absolute-shtuka sections.
