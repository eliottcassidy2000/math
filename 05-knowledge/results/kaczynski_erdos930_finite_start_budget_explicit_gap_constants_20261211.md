# Erdős #930 random-start gaps at a finite log-squared sampling budget

2026-12-11. Quantifies the hypothesis in [Hadamard's wider prime-bank gap law](hadamard_erdos930_tunable_prime_bank_discrete_gap_law_20261211.md). The result is still for random starts in any long interval, not every translate.

Fix θ>1. Use primes W<p≤P=W^θ and a uniformly sampled start from any interval of X nonnegative integers. Mark a site if one such prime has valuation exactly one. Set λ=sum_(W<p≤P)1/p→log θ. Let y_*>e be the positive solution
```
y_* log(y_*/e)=1,    y_*=3.591121476... .
```
If liminf log X/(log P log W)>2 y_*, then the longest unmarked run satisfies L∼log W/λ in probability, uniformly over the starting intervals. In particular the start-range ratio may stay a finite constant rather than tend to infinity. More generally, at the lattice gap scale, each fixed set of r factorial moments of the marked-predecessor gap count for *divisibility* marks agrees with the Poisson law once the ratio exceeds r y_*. Consequently at finite budget one obtains matching Bonferroni bounds on the zero-count probability through the available order, rather than automatically a full Poisson limit.

## Remove prime-square distinctions at distribution level

Work first with marks for simple divisibility. The probability that these differ anywhere in the W-site row from the valuation-one marks is bounded by
```
W sum_(p>W) 1/p² + WP/X = o(1).
```
The square sum can be bounded by O(1/(W log W)) using the prime-counting bound on dyadic intervals, or by the usual reciprocal-prime estimates adapted to a tail. For the CRT covariance calculations only divisibility marks are needed. The coupling transfers the distributional conclusion about L, not necessarily its rare-event factorial moments.

## One query with an explicit Bonferroni cutoff

Take u distinct sites and ask that none be divisible by any prime in the bank. For one prime its divisibility event has u residues mod p, since p>W. For j chosen primes, the CRT intersection is therefore exactly u^j residues modulo their product. The short interval replacement error is at most u^j/X, uniformly in the location of the start interval; importantly there is no need to count all residues modulo prime squares.

Suppose uλ=(b+o(1))log W for some fixed b>0, with u=O(log W). Truncate Bonferroni at J=(c+o(1))log W, choosing either neighboring parity for the two bounds. In the exact CRT law the omitted bound is at most
```
(uλ)^J/J! = W^(−c log(c/(e b))+o(1)).
```
The sum of replacement errors for all orders through J is at most X^(-1) sum_(j≤J)(Pu)^j/j!, hence W^(−ω(1)) if log X/(log P log W)>c by a fixed margin. The exact CRT avoidance is product_p(1−u/p)=exp(−uλ)(1+o(1)) since u² sum_p 1/p²=o(1). Choosing c>b y_* gives a relative o(1) comparison for this u, whenever the budget exceeds b y_*.

## Threshold and finite-order law

For the upper threshold ell=(1+ε)log W/λ, union-bound over W possible runs. Take ε small enough that (1+ε)y_* is within the budget. For the lower threshold ell=(1−ε)log W/λ, take floor(W/ell) disjoint test blocks. The comparison with u=ell and u=2ell shows that their count of completely unmarked blocks has expectation tending to infinity and variance o(mean²), since 2(1−ε)y_* is within the budget. This proves the probability statement for arbitrarily small ε>0 and then transfers it by the square coupling.

At a lattice threshold W exp(−λ ell)→τ, a fixed factorial moment r uses u=r ell+O(r), including a finite number of predecessor tests. A marked-predecessor requirement is imposed by inclusion–exclusion over predecessor sites; when θ is fixed the multiplier (1−e^(−λ))^r stays away from zero. Thus the same relative estimate gives moment ((1−1/θ)τ)^r+o(1). The standard finite Bonferroni bounds on the zero-count probability now use the computed moments, through the largest order strictly allowed by the budget. This does not assert the complete lattice law at a fixed finite ratio.
