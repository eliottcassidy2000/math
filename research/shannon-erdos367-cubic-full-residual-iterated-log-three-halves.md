# Erdős #367: repeated full-residual Pell lifting gives a cubic log^(3/2) gain

**Theorem.** Infinitely many actual consecutive pairs N,N+1 satisfy
```
B_3(N) B_3(N+1) >> N^(3/2) (log N)^(3/2),
B_3(N) >> N^(3/4) (log N)^(3/2),  B_3(N+1) >> N^(3/4).
```
Here B_3 is the product of full prime powers whose exponent is at least three. This improves the logarithmic exponent of [Heraclitus's two-site Pell gain](https://github.com/eliottcassidy2000/math/blob/1c68e172e1ccd90d89ae02384519b9c7b82e5940/research/heraclitus-erdos367-asymmetric-pell-cubic-two-site-log-gain.md) and its [two independently marked clocks](https://github.com/eliottcassidy2000/math/blob/71f287849a68dc685c37cc4352ef3ceba74e1867/research/heraclitus-erdos367-balanced-cubic-log-gain-two-residual-clocks.md), but concentrates the extra gain on the first site. It does not prove the upper bound in [Erdős #367](https://github.com/google-deepmind/formal-conjectures/blob/052e41081fc7cd924311c33dbde51b56b2d6dd40/FormalConjectures/ErdosProblems/367.lean).

## Promote the entire residual rather than one prime clock

Use a=2+√3, a^s=X_s+Y_s√3 and the published consecutive-pair formulas from the linked work:
```
N_t = 4 Y_t³ X_(t−1),   N_t+1 = V_t³ W_(t+1).
```
Both cube bases Y_t and V_t are comparable to N_t^(1/4), and log N_t is comparable to t as t grows.

For an even integer s≥2, put P=X_s. This is odd (recurrence modulo 2) and prime to 3 (reduce a modulo √3). Define
```
R(s) = product_(q^e || P) q^max(3−e,0),
D(s) = P / sqrt(R(s)).
```
The number R(s) is an odd integer. For any odd positive r and any prime q|P we have the exact valuation
```
v_q(X_(sr)) = v_q(X_s)+v_q(r).
```
Indeed 2a^s X_s=a^(2s)+1, and odd-q LTE applied to the unit a^(2s), with r odd, proves the identity. Work in the unramified quadratic algebra at q (q≠2,3); the norm-one conjugate component has the same valuation when split. In particular at r=R(s) every prime of P has now reached depth at least three, with promoted full product exactly P R(s) on the old support.

Put t=1+sR(s). Those same primes do not divide Y_t: modulo each q|P, a^(2s)=−1, hence a^(2sR)=−1. If q also divided Y_t we would have a^(2t)=1, forcing a²=−1, or a+a^(-1)=0. This contradicts a+a^(-1)=4 modulo odd q. The promoted residual therefore multiplies rather than double-counts the marked cube. It yields
```
B_3(N_t) ≥ Y_t³ P R(s),
B_3(N_t+1) ≥ V_t³.
```

## Repeat the promotion: no log-log loss

The key is to reuse the promoted seed; a single promotion of an arbitrary squarefree-ish P would lose s^(3/2) in the comparison with time. Define the budget Q(s)=D(s)/s^(3/2). If R(s)>1 set s'=sR(s). Every old prime of P is cubefull in X_(s'), so contributes its entire promoted power to D(s'). Any new prime contributes a factor at least one (because q^e/q^(max(3−e,0)/2)≥1 for e≥1). Hence
```
D(s') ≥ P R(s),
Q(s') ≥ P R(s)/(s R(s))^(3/2) = Q(s).
```
This is an exact inductive invariant, not an independence assumption about Pell prime divisors.

If R(s)=1 (all primes already cubefull), set s'=3s instead. Odd LTE preserves the old cubefull product P, so Q(s')≥P/(3s)^(3/2). Since P=X_s grows exponentially, the latter has a strictly positive lower bound over even s≥2. Start at s=2 and iterate these deterministic rules. Each s' is even and strictly larger than s. Therefore Q(s) is uniformly bounded below by the minimum of Q(2)>0 and that positive reset bound, along an unbounded sequence.

For each such s use t=1+sR(s) as above, including the case R=1. The gain is
```
P R(s) = Q(s) · (sR(s))^(3/2) >> t^(3/2) >> (log N_t)^(3/2).
```
This proves all asserted bounds, for infinitely many distinct t. No assumption on the occurrence of squarefree, cubefull or primitive Pell factors is required; the reset explicitly handles any cubefull input.

For perspective: the rule promotes a seed whose primes have depths e to at least r, using exactly the missing valuation budget. The natural invariant generalizes formally to D_r(s)=X_s/R_r(s)^(1/(r−1)), R_r(s)=product q^max(r−e,0); the time exponent is r/(r−1). To turn that into other Erdős #367 bounds one would also need an appropriate actual consecutive-pair identity with r-power marks. Here only the verified cubic identity is used.

Three nearby archive concepts: the [square-sum prime-port reconstruction](https://github.com/eliottcassidy2000/math/blob/3d36f65ec217fba685fdc91bfb717624e9d1c306/05-knowledge/results/squaresum_prime_ports_ferrers_65_20261209.md) preserves every factor pair; the [Mondrian alternating-strip repair](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md) distinguishes an exceptional rung from the indefinitely recurring steps; the [Pell reflected dyadic fibers](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) remind us that exact norm-one valuations, rather than a random congruence model, control the integer lift. Here the shared full-residual promotion is the new bridge.
