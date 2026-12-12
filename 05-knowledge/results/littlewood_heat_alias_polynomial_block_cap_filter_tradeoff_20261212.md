# An exact power-law tradeoff for block caps and heat filter cost

Fix one admissible odd reduced conductor \(c\) (its signed unit classes have at least two doubling orbits), and fix \(\beta>1\). Consider the [exact no-hold moment aliases](https://github.com/eliottcassidy2000/math/blob/2f52f0c0219cf7435b410851067dde1a5de8499c/05-knowledge/results/exact_nohold_heat_aliases_with_all_finite_moments_20261212.md), requiring matching size moments \(0,\ldots,R\), with all fixed visible blocks at that conductor and **each original visible block size at most \(R^\beta\)**. Let \(G_{\min}\) be the smallest feasible filter lcm, and let \(S_{\min}\) be the smallest feasible growing cost per replication round, priced by \(S(G)=\sum_{p^e\parallel G}p^e\). Then
\[
\boxed{\qquad
 \log G_{\min}=(\log R)^{\beta/(\beta-1)+o(1)},
 \qquad
 S_{\min}=(\log R)^{2\beta/(\beta-1)+o(1)} .
 \qquad}
\]
At quadratic block cap, these exponents are two and four. The result is a sharp logarithmic exponent for each cost, not an optimal leading multiplicative constant. It fills the gap between the uncapped primorial scales and the [linear largest-block construction](https://github.com/eliottcassidy2000/abstract-structures/commit/25e6c53bd6af84baa67039d45f4d4cde140f1dfe), which allows the filter to become large. We do not claim the linearly capped endpoint or optimize total visible mass.

## 1. A capped-divisor obstruction for arbitrary filters

At reduced conductor \(c\), a physical block size is \(ct\) with \(t\mid G\). Thus the cap restricts every usable multiplier to \(t\le R^\beta/c\). A nonzero difference matching the first \(R+1\) ordinary moment rows requires at least \(R+2\) distinct sizes by Vandermonde. In particular the number \(A_G(X)\) of divisors of \(G\) up to \(X=R^\beta/c\) must be at least \(R+2\).

Fix \(0<\sigma<1\). The elementary weighted divisor estimate is
\[
A_G(X)\le X^\sigma\sum_{t\mid G}t^{-\sigma}
   \le X^\sigma\prod_{p\mid G}(1-p^{-\sigma})^{-1}.
\]
Here the entire logarithm of the product is at most a constant depending on \(\sigma\) times \(\sum_{p\mid G}p^{-\sigma}\).

- Put \(L=\log G\) and split primes at \(Y=L\). For the smaller primes, sum over all integers up to \(Y\), giving \(O_\sigma(Y^{1-\sigma})\). There are at most \(L/\log Y\) larger prime divisors, so the remainder is \(O(LY^{-\sigma}/\log Y)\). Consequently
  \(\log A_G(X)\le\sigma\log X+O_\sigma(L^{1-\sigma})\).
- For a physical budget \(S=S(G)\), use \(Y=\sqrt S\) instead. Larger primes contribute at most \(SY^{-(1+\sigma)}\), since \(\sum_{p\mid G}p\le S\). Consequently
  \(\log A_G(X)\le\sigma\log X+O_\sigma(S^{(1-\sigma)/2})\).

If \(L\le(\log R)^\alpha\) along arbitrarily large \(R\) with \(\alpha<\beta/(\beta-1)\), choose \(\sigma<1/\beta\) sufficiently close to \(1/\beta\) that \(\alpha(1-\sigma)<1\). The divisor bound becomes \((\beta\sigma+o(1))\log R<\log(R+2)\), impossible. Replacing \(\alpha\) by half the exponent for \(S\) gives the second lower bound. No regularity of the factorization of \(G\) is assumed.

## 2. Short products of small primes attain the exponents

For any fixed \(\alpha>\beta/(\beta-1)\), let \(Y=(\log R)^\alpha\). Form \(P\) from the odd primes up to \(Y\) that do not divide \(c\). Pick interpolation nodes from products of exactly
\[
 m=\left\lfloor \frac{\log(R^\beta/C)}{\log Y}\right\rfloor
\]
distinct such primes, where \(C\) is a fixed constant larger than every fixed base block size in a witness alias at conductor \(c\). Each product is at most \(R^\beta/C\). If \(N=\pi(Y)-O_c(1)\), the prime number theorem and \(m=o(N)\) give
\[
\log {N\choose m}
=(1+o(1))\,m\log(N/m)
=\big(\beta(1-1/\alpha)+o(1)\big)\log R .
\]
This power of \(R\) exceeds one. Since the signed doubling cosets modulo \(c\) are a fixed finite set, some coset contains at least \(R+1\) such distinct nodes. Choose \(R+1\) of them and one fixed outsider node from a different coset (one of two preselected odd unit representatives in different cosets is always outside).

Now apply the earlier interpolation construction: at each node scale the fixed base alias; combine scaled copies with the signed integral Lagrange relation killing moments \(0,\ldots,R\). All the first \(R+1\) nodes contribute in the same signed doubling coset, and the outsider survives in the orbit-sensitive phase difference. Thus the constructions really are distinct exact heat aliases, rather than merely moment collisions with zero reduced difference. Every block stays within \(R^\beta\) for sufficiently large \(R\). The common filter divides \(P\) times a fixed factor from the base alias and the outsider. Therefore \(\log G=O(Y)\) and \(S(G)=O(Y^2)\); the latter already suffices at the claimed exponent. As \(\alpha\) can be arbitrarily close to \(\beta/(\beta-1)\) from above, these upper bounds match the lower ones.

**Distinction from visible mass.** The coefficient vector of that interpolation need not be small. This proof caps every individual block, charges full prime powers in the growing filter, and does not claim that this construction simultaneously minimizes the multiplicities of the visible blocks.
