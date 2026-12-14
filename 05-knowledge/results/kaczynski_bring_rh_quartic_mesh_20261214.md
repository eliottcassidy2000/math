# The one-log Bring RH criterion needs only quartic cutoffs

[Hadamard's one-log sign test](https://github.com/eliottcassidy2000/math/blob/ae2e93715e885aecb75a16d2faa5ddb5da31680a/research/hadamard_gilbreath_quintic_one_log_rh_prime_knots_20261214.md) for E=50.a3 can be tested on a much sparser deterministic set. Set b=19/20, δ=1−b, and

    F(X)=Σ_(5<p≤X) a_p p^(−b) log p · log(X/p).

Then RH for E is equivalent to F(n⁴)≥0 for every sufficiently large integer n. More generally, any fixed increasing cofinal sampling sequence with next gap X^(3/4+o(1)) or smaller works (the upper-bound interpretation suffices). The sign has not been established at these cutoffs.

**Forward.** Hadamard's result gives eventual positivity on all real X under RH.

**Interpolate with a controlled one-sided error.** In t=log X the function G(t)=F(exp t) is a piecewise-linear sum of hinge functions (t−log p)_+ with coefficients a_p p^(−b) log p. On a sampling interval [Y,Z] in the X-coordinate, hinge functions at primes outside (Y,Z) are affine in t there and agree with their own chord. Each remaining unit hinge differs from its chord by at most log(Z/Y). Hasse bounds the coefficient magnitudes by O(Y^(1/2−b) log Y) when Z/Y tends to one. Even counting all integers in (Y,Z) instead of only primes, the difference between G and its endpoint chord is bounded by

    O( (Z−Y)(1+Z−Y) Y^(−1/2−b) log Y ).

For the quartic sampling points this is O(Y^δ log Y). For the stated general mesh it is O_ε(Y^(δ+ε)) for every ε>0. Thus eventual nonnegative sampled values imply F(X)≥−C_ε X^(δ+ε) for all sufficiently large X.

**Soft error at the boundary does not hide any off-line zero.** If an elliptic zero ρ had Re ρ>1, choose 0<ε<Re ρ−1, and add C_ε X^(δ+ε) (increasing the constant if necessary). This makes the signal eventually nonnegative. Its Mellin transform in the variable z, after ignoring the entire contribution from any bounded interval, is

    z^(−2) Σ_p a_p log(p)/p^(b+z)  +  C_ε/(z−δ−ε).

For Re z>δ the prime series continues to −L'/L(E,b+z) minus the higher-power and fixed bad-prime terms, which are holomorphic there by Hasse. The pole from ρ survives because its real part after shifting exceeds δ+ε. Landau's theorem for nonnegative Mellin transforms (the same argument as in the original criterion) now forces a real singularity at the convergence abscissa, strictly to the right of δ+ε. The added positive correction has no pole there. Any real pole there from a zero of E has negative residue, so the transform would tend to minus infinity from the right, impossible for an eventually nonnegative integrand. This excludes the off-line zero; the functional equation excludes its mirror.

There are only O(X^(1/4)) quartic samples up to X. To form the input at each included prime, one may use [the prime-square ring read](https://github.com/eliottcassidy2000/math/commit/ea2c13026f9757c6dd30dac82a5f68dc8e7945ea) rather than an extension field; the two reads are mathematically different. [Shannon's balanced hit–miss product](https://github.com/eliottcassidy2000/math/blob/97e9cf9b2e9830544662f1b81eb1649633256a36/05-knowledge/results/shannon_quintic_wheel_hit_miss_balanced_sharp_product_20261214.md) instead cancels the signed trace to first order; that unconditional aggregate does not certify this criterion.

## One base-field count per prime suffices on the quartic mesh

Combining this with [Hadamard's unmarked test](https://github.com/eliottcassidy2000/math/blob/7ef6a7d8e519f77fb53973f1680b2666925c61a0/research/hadamard_gilbreath_unmarked_mod_p_wheel_rh_sign_20261214.md) eliminates even the trace decoder. The **single base-field count** W_p replaces a_p by 30W_p−11p. The chord calculation is unchanged since the difference is a bounded Artin trace d_p. Under RH its log-smoothed contribution is o(X^δ) by fixed-field Chebotarev, below the positive margin. In the converse its first-prime Dirichlet series is already absolutely convergent in Re(b+z)>1 and cannot affect any pole used in the argument. Therefore RH for 50.a3 is equivalent to eventual nonnegativity of
```
Σ_(5<p≤n⁴) (30W_p−11p) p^(−19/20) log p · log(n⁴/p).
```
A single count over F_p and a quartic deterministic mesh are enough; no exact signed trace or named critical point is needed for this all-scale test. Exact trace recovery, when needed, is a separate task.

## Rational, unmarked quartic-area criterion

The same sampling improvement works for [Hadamard's later rational area](https://github.com/eliottcassidy2000/math/blob/3e7c8946b97cea69d8675d4c5196656b2dbc5cb5/research/hadamard_gilbreath_quintic_rational_wheel_rh_prime_knots_20261214.md):

    G(X)=Σ_(5<p≤X) (30W_p−11p)(X−p)/p.

RH for E is equivalent to G(n⁴)≥0 for all sufficiently large integers n. This is simultaneously rational, unmarked, and quartically sampled. The forward implication follows from G(X)~(X/2)log log X under RH as in the cited proof. For the converse interpolate in X itself, rather than log X. Each newly active hinge has coefficient O(Y^(−1/2)) on [Y,Z]; hence its sum differs from the endpoint chord by O((Z−Y)(1+Z−Y)Y^(−1/2))=O(Y) on the quartic mesh. Thus G(X)/X is bounded below by a constant. Adding that constant makes it eventually nonnegative and adds only a pole at u=0 to its Mellin transform. An off-line zero of E would still force a logarithmic singularity for Re u>0 and hence, by the same Landau argument, a real one at the positive convergence abscissa; there log L(E,1+u) tends to minus infinity and cannot be canceled by the added pole at zero. This proves the converse. The general mesh bound X^(3/4+o(1)) again works by an O(X^ε) correction below any chosen off-line singularity.

[Parallel atlas proof and short-interval refinement](https://github.com/eliottcassidy2000/abstract-structures/commit/be876f39c79667627708524780b2ac9d88d7dcb9): Euler independently combined the rational area with quartic sampling, and used a short-interval sieve bound to permit O(X^(3/4)√log X) gaps while preserving an O(X) area error.
