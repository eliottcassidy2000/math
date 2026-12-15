# The cube-root prime upgrade cost beyond the all-log-orders window

Compare the [flat feasibility window](https://github.com/eliottcassidy2000/math/blob/52e9e1f5a3170abb7a756601fca9e44be95e3b7b/research/gilbreath-wheel-critical-window-all-log-orders.md) not to its smooth limiting constant, but to a **discrete inert primorial product**. Write y=log X and let z be the last inert prime p≡2 mod 3, p≥5 for which
```
B(z)=2 Σ_(5≤p≤z, inert) log p ≤ y.
```
Put P(z)=(5/6)∏_(5≤p≤z,inert) p/(p+1). For the maximum number m_max(X) of endpoints requiring four flips on one odd wheel D≤X,
```
1 − m_max(X)/X²
  = P(z) [1 + (3^(4/3)/4 + o(1)) z^(−2/3)/log z].
```
In particular the positive difference from P(z) is not a progression prime-count fluctuation. It is the optimal cost of **lifting the small inert primes from square to fourth-power depth**, after paying for those lifts by removing a few primes near z. The crossover for upgrades is p∼(3z)^(1/3). The sign relative to the *smooth* benchmark C/sqrt(log log X) still depends on the signed difference of P(z) from that benchmark.

## A price bound at the actual prime cutoff

By the prime number theorem in the fixed progression, z∼y, the next inert prime is (1+o(1))z, and y−B(z)=O(log z). Let b_p=log(1+1/p) and τ=b_z/(2 log z). The benefit per unit log cost decreases in p. For a selected inert p of exponent a≥2, its local admissibility factor is exp(−b_p+e_p(a)), where e_p(a)=log(1+p^(−2 floor(a/2)−1)). The ramified factor is always at least 5/6. Relative to P(z), add τ times the actual log cost and subtract τ y. This only decreases log(U(D)/P(z)) since D≤X. Arranged by prime, the resulting lower bound has a constant −τ(y−B(z)) and terms:
```
p≤z absent:           b_p − 2τ log p
p≤z selected:         e_p(a) + τ(a−2) log p
p>z selected:         2τ log p − b_p + e_p(a) + τ(a−2) log p.
```
All are nonnegative; unused prime factors, including ramified log cost, contribute nonnegative amounts too. For baseline p≤z/2 the absent option costs more than e_p(2): b_p−2τlog p≥log(1+1/p)−log(1+1/(2p))≥1/(3p), while e_p(2)≤1/p³. Selecting with exponent 2 or 3 pays e_p(2); higher exponents pay at least 2τlog p. Therefore
```
log(U(D)/P(z)) ≥ Σ_(5≤p≤z/2,inert) min(e_p(2), 2τlog p) − O(1/z).
```
For D of order X, passing from U(D) to the actual fraction R(D) incurs relative error O(1/(X P(z))), negligible. Wheels D≤X/2 cannot maximize m_max for large X.

## The two parts of the minimum

The price crossover e_p(2)=2τlog p occurs at w∼(3z)^(1/3), since 2τ∼1/(z log z) and log w∼(log z)/3. Below it the sum is (1+o(1)) 2τ·w/2 by the fixed-progression prime number theorem. Above it, e_p(2) can be replaced by p^−3, and partial summation gives (1+o(1))/(4w² log w). Omitting primes beyond z/2 costs O(z^−2). Consequently
```
Σ min(e_p(2), 2τlog p)
 ~ [3^(1/3)/2 + 3^(1/3)/4] z^(−2/3)/log z.
```
The first constant is the cost of fourth-power upgrades; the second is the uncorrected square-depth excess of larger primes. At the finitely many very small primes higher upgrades will be needed but cost less on this scale.

## Match the price with an actual wheel near X

Start with inert squares through z. For z^(1/4)<p≤(3z)^(1/3), raise the exponent to four. Raise smaller inert primes and 3 to exponent 2 ceil(log z). The extra total log cost is (1+o(1))w, because 2Σ_(p≤w,inert)log p∼w while the cost of raising primes below z^(1/4) more deeply is O(z^(1/4)log z)=o(w). Pay for the upgrades and spare z^(1/4) units of log budget by dropping the largest baseline primes one at a time. Only a terminal set with primes (1+o(1))z is needed: every fixed fractional interval immediately below z has log cost of order z. The last drop overspends by at most O(log z). The benefit lost is therefore (1+o(1))τw, exactly the first term above.

Above w the remaining exponent excess is the second term above. On the primes with fourth-power depth it has sum O(Σ_(n>z^(1/4))n^−5)=O(z^−1), negligible; the deeply raised primes have negligible excess as well. The resulting core M satisfies log M≤log X−z^(1/4). An odd multiple of M within 2M of the cutoff X has no larger U, by monotonicity in local exponents. The population loss is exponentially small in z^(1/4). This construction and the lower bound prove the formula for the maximum feasible sample, using exp(u)=1+u+O(u²).

Archive routes: the [cold-drift primorial](https://github.com/eliottcassidy2000/math/commit/4773c2af2febea3349edd3a8dd0f564b0e702153) keeps the actual prime prefix rather than just its smooth size; [first ownership at a cutoff](https://github.com/eliottcassidy2000/math/commit/0fa70b94cf3617e016067a987f6814947b66c42d) suggests pricing lost and retained factors once; the [one-long monomial cutoff](https://github.com/eliottcassidy2000/math/commit/5241cb129c81ed27ac1219745d823b2782cfa482) motivates separating an enforced minimum depth from the optional extra depth. This is a full-wheel residue result, not a statement about actual prime gaps or an unconditional sign for a Mertens product.
