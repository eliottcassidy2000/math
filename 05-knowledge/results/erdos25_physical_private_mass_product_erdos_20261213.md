# Erdős #25: pay for the endpoint in physical, not private, mass

**Restricted theorem.** Keep the [crossing-core setup and conditional coverage hypothesis](https://github.com/eliottcassidy2000/math/commit/f908be7e309c947479fae8cd79797e357fad533c) for the still-open [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25): the distinct physical moduli are $m_i=d_iq_i$, every core $d_i$ is coprime to every private part $q_j$, and row $i$ activates at a finite $T_i\ge m_i$. Unit-private rows have summable physical reciprocals. Conditionally on almost every core fiber with divergent active private reciprocal mass, the selected private classes cover the private factor almost surely. Arbitrary crossings among cores, and arbitrary private overlap, are allowed under this coverage hypothesis.

For each physical horizon $X$ define
```
V_X = sum_(m_i<=X, q_i>1) 1/q_i,
P_X = sum_(m_i<=X, q_i>1) 1/m_i.
```
The survivor set has logarithmic density equal to its finite-prefix Haar limit if
```
(1+V_X)(1+P_X) = o(log X).                              (P)
```
This improves the prior square-root private bound wherever the two masses have different sizes; it permits repetitions of private values without bounding their multiplicity. It imposes no bound on the number of prime factors. The proof does not give natural density from (P) alone.

## A two-budget window with a frozen scale

Set $U=\log X$ and choose an integer cutoff $M=\lfloor\sqrt{U(1+V_X)/(1+P_X)}\rfloor$ and window $H=8M$. Under (P), $M\to\infty$, $V_X/M=o(1)$, and $H(1+P_X)/U=o(1)$. Freeze both parameters for **all** smaller sample endpoints $y\le X$ in the logarithmic average. Let $D$ be the lcm of the core moduli at most $M$, so $\log D\le4M\log 2$ by the same elementary binomial-coefficient estimate as in the earlier crossing proof. Discard the short log-time segment $\log y<2H$, costing at most $2H/U$ in averaged *normalized counts*. This does not discard any actual rule from the final sieve.

Fix a finite prefix $K$, eventually with all its core moduli dividing $D$. Unit-private tail rows cost at most their tail sum $R_K$ in normalized counts. In every other row its activated count up to $y$ is at most $y/m_i$: the least nonnegative residue representative occurs with index at least one after activation. Large cores $d_i>M$ therefore cost at most $V_X/M$. Short-window rows $q_i>ye^{-H}$ cost at most the actual inverse modulus sum
```
J_X(y) = sum_(m_i<=y, q_i>y exp(-H), q_i>1) 1/m_i.
```
A given row can be counted here only for $\log m_i\le\log y<\log q_i+H$. Its exact log-time residence is at most $(H-\log d_i)_+$, not merely $H$. Hence the average of $J_X$ over $\log y\le U$ is at most $H P_X/U$, which tends to zero. This is where physical activation matters: the numerator is $1/m_i$, not $1/q_i$, and the clock starts at $m_i$ even when $q_i$ has become small.

For remaining rows, on a class mod $D$ count by the smaller of the prefix survivor count and the sum of witness-row counts. The first count is bounded by $(y/D)F_K(z)+L_K$, where $L_K$ is the fixed lcm of prefix private moduli; the second by $(y/D)W_K(z)$ plus one per retained eligible row. Here $F_K$ is the conditional fraction escaping the prefix and $W_K$ the active private reciprocal mass beyond it (enlarge from retained rows only after the minimum). There are at most $M ye^{-H}$ retained rows: physical distinctness gives one row for each $(d_i,q_i)$ pair. After summing classes and dividing by $y$, endpoint errors are $O_K(D/y+DM e^{-H})=o(1)$ uniformly for $y\ge e^{2H}$. Replacing the activated prefix by the periodic one costs $O_K(1/y)$. Thus the averaged normalized tail count has limsup at most
```
R_K + integral min(F_K(z), W_K(z)) d mu_G(z).
```
As $K\to\infty$, the integrand tends to zero on finite-weight fibers by the tail sum, and on infinite-weight fibers by conditional coverage. It is dominated by one. Partial summation converts the log-time average of normalized counts to logarithmic density with $O(1/U)$ endpoint error. Squeeze by periodic finite prefixes. The argument leaves the earlier [prime-escape/relative covariance criterion](https://github.com/eliottcassidy2000/math/commit/0dbaec1f2356cbaab64fdfe730b7c83d37130c80) available to supply conditional coverage.

## A more precise two-cut test

The proof in fact only needs some frozen $M=M(X)\to\infty$ and $H=H(X)\to\infty$ with $H=o(U)$ and $D M e^{-H}\to0$, plus:
```
(1/U) sum_(d_i>M, m_i<=X, q_i>1) log(X/m_i)/m_i -> 0,
(1/U) sum_(m_i<=X, q_i>1) [min(U,log q_i+H)-log m_i]_+/m_i -> 0.
```
The first is the actual averaged cost of high cores, the second the exact upper bound on the boundary-lived interval. The latter can ignore large-core rows paid by the first. This is a location-sensitive refinement of the archive's [endpoint-grid sidecar](https://github.com/eliottcassidy2000/math/commit/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e) and the [harmonic startup ledger](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_logarithmic_periodic_envelope_startup_erdos_20261211.md). Counting the unmarked private mass alone erases the two ends of the residence interval, much as the [pair-tile phase calculation](https://github.com/eliottcassidy2000/math/commit/9f9a12fc679c6147fe21b7967b87f42579ad2920) loses its prefactor if the coefficient classes are averaged too soon. This analogy motivates keeping the mark; no Fourier asymptotic is used here.

## A strict separation for the given factorization

Fix $1/2<\alpha<1$. For sufficiently large $j$, take distinct primes $r_j$ in $[e^{j^{1/\alpha}},2e^{j^{1/\alpha}}]$ (Bertrand), different from 2 and 5. Use rows $d_j=r_j,q_j=5$, with core residue zero and private residue one. Independently use rows $d=2,q=p$ for every prime $p$ other than 2, 5 and the $r_j$, with core residue zero and any private residue. The core/private prime supports are disjoint.

On even core fibers the independent prime bank covers the private factor because its reciprocal series diverges; the removed $r_j$ have summable reciprocals. Off those fibers only finitely many exceptional core rows match almost surely, by the first Borel–Cantelli lemma. Thus the conditional hypothesis holds. Here $V_X\asymp (\log X)^\alpha$ from the repeated 5, but $P_X=O(\log\log X)$ by the usual prime reciprocal upper bound, so (P) applies and the previous square-root growth condition fails. Both the private multiplicity bound and the fixed finite core-prime set also fail. This example can also be analyzed by separating its two banks; separation is of the stated bounds for the displayed factorization, **not** an example of previously unknown natural-density behavior. The unrestricted problem still needs a way to control the two budgets, or an alternative to the covering-fiber argument, for arbitrary rows.
