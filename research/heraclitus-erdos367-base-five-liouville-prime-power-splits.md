# Pure-five Pell promotion for an explicit dense uncountable set of irrational splits

[Kaczynski's rational routing](https://github.com/eliottcassidy2000/math/blob/e9d4f56ad03e057595b344dca097d792b65ec035/research/erdos367-prime-power-routing-all-rational-splits.md) puts a fixed five-power denominator into the congruence, leaving the even clock clean. Allowing that denominator to grow gives **irrational splits with the same first-log exponents** and arbitrarily small slack in the Banks–Shparlinski second-log exponents.

Write 2ρ=ξ>0. Suppose ξ has reduced base-five approximants U/V with V=5^v tending to infinity and
```
|ξ−U/V| < V^(−w),    w→∞.
```
Put α=3/[2(1+ρ)], β=ρα and L=2.1115. For every η>0 there are infinitely many actual consecutive pairs such that, simultaneously,
```
B₃(N)   ≫ N^(3/4) (log N)^α / (log log N)^[α(2−2/(3L))+η],
B₃(N+1) ≫ N^(3/4) (log N)^β / (log log N)^[β(2−2/(3L))+η].
```
This class contains an explicit dense uncountable set of irrationals; it is not a claim for every irrational ratio or for the upper bound in #367.

## One uniform routing lemma

Fix a positive integer K sufficiently large and put T=V^K=5^(e+1), with e≥1. Let a=2+sqrt(3). Choose an odd integer h divisible by 9, prime to 5, with
```
h/V = (4/3) log(T)/log(a) + O(1/V).
```
These constraints use a fixed grid independent of V. Search for a prime A in the reduced class
```
12 U A + h ≡ VT/5 (mod VT).
```
It is reduced because 5∤U,h. Every positive candidate is ≫_ρ T: the least positive possible value of 12UA is VT/5−h and U/V stays bounded away from zero. Then s=12A and m=(12UA+h)/V are positive integers, m is odd, 3|m and v₅(m)=e. The even seed contains no 5. For L_m=Σ_{j=−(m−1)/2}^{(m−1)/2} a^j, exact odd LTE gives v₅(L_m)=e+1: a has order 3 mod 5, a³−1 has depth one, and a−1 has norm −2.

We must exclude A|L_m. If it occurs, the odd order of a modulo A divides m and one of A±1. It therefore divides h+12U or h−12U, so A divides L_(h+12U)L_(h−12U). Both indices are positive odd for large T. The product has logarithm O_ρ(V log T) and every candidate prime is ≫_ρ T. Consequently it has at most O_ρ(V) distinct colliding candidate primes. Split the routed class by D additional base-five digits, choosing 5^D larger than this bound but O_ρ(V). The new modulus is O_ρ(V²T). The [Banks–Shparlinski prime-power least-prime bound](https://link.springer.com/article/10.1007/s11854-019-0060-4) supplies distinct primes in these classes of height O_ρ((V²T)^L). At least one avoids the collision. In particular
```
T ≫_ρ s^(1/L_K),    L_K=L(1+2/K).
```
Unlike the fixed-rational argument the fanout is not constant; the full V² charge is included in the height. This is why a slack term remains in the conclusion.

## Compatible complete residuals

Trim the fixed X_12 support by writing P=X_s/X_12. For large A this removes exactly the fixed-support valuations by odd LTE. A prime r|P has norm-one order divisible by 16A, so r≥16A−1 and r≡±1 mod A. A hypothetical r|m would give m=ℓr with ℓ bounded in terms of ρ. Then h≡±Vℓ mod A, impossible because 0<h=o(A), Vℓ=o(A), and h/V→∞. Also A∤m since h=o(A), and by construction A∤L_m. The prime supports of P and L_m are disjoint: the former have even order and the latter odd order. Both residual values are prime to 2 and 3 (reduce the defining scalar/symmetric expressions). With S=L_m/T, the promotion moduli 2sP² and mS² therefore have gcd exactly 3; v₃(s)=1 and 3|m. The targets
```
t≡1+sP² (mod 2sP²),     2t+1≡0 (mod mS²)
```
agree at 3. Use their least positive joint solution. As in the [balanced pure-five proof](https://github.com/eliottcassidy2000/math/blob/7401a1f8d5ef6b03a9634a6e08f1b0dff845ef61/research/cauchy-erdos367-pure-prime-power-pell-routing.md), the residual gains P³ and TS³ multiply the already marked cubes of the two actual consecutive integers N_t and N_t+1. The exclusions from their respective cube bases are the same even/odd order tests, and no coprimality with an unobserved prime pattern is assumed.

## Why the irrational split is exact at main-log order

Select only approximants with w>(K+2)L+1. Then |ξ−U/V|s=o(1), because A≪_ρ V^((K+2)L). In the exponential Pell sizes this is a bounded factor, not an exponent loss. In detail,
```
m/2 = ρ s + (2/3) log(T)/log(a) + O(1),
S ≍_ρ P^ρ T^(−1/3).
```
Thus t≪_ρ s²P^[2(1+ρ)]T^(−2/3), and also t−1 is a positive multiple of sP² so log t≍_ρ s. Raising the upper bound to α and β shows that the residual gains are respectively ≫ t^γ T^(2γ/3)/s^(2γ) for γ=α,β. Use T≫s^(1/L_K), log N≍t, and the cube bases ≍N^(1/4). This proves the asserted estimates with denominator exponent γ(2−2/(3L_K)). Choose K large enough for this to be within η of γ(2−2/(3L)); infinitely many approximants still satisfy the required precision.

For a concrete dense uncountable family, start with any finite positive base-five prefix inside a prescribed interval, then put a digit independently chosen from {1,2} at positions b_j with b_(j+1)/b_j→∞ and put zero in all remaining places. Truncation at b_j is reduced, the next nonzero digit gives the required approximation rate, and the unbounded gaps with infinitely many nonzero digits make the expansion nonperiodic. The representable ratios are irrational even though every routing congruence uses integer data. These are sparse approximation hypotheses, not a metric almost-everywhere statement.

## The published strict inequality absorbs the slack at the quoted exponent

The original statement of [Banks–Shparlinski](https://link.springer.com/article/10.1007/s11854-019-0060-4) is strict: the fixed-prime least-prime exponent is less than 2.1115. Fix any admissible exponent L_*<2.1115 for the powers of 5. Now choose a single integer K such that L_*(1+2/K)≤2.1115, and choose approximants with w>(K+2)L_*+1. The same proof all the way through applies with L_* in the prime search, so L_K≤2.1115. Therefore the statement above also holds with **η=0 relative to the quoted value 2.1115**. If one instead phrases the routing bound in terms of the actual optimal least-prime exponent, this argument gives arbitrarily small slack relative to it; it does not claim to attain that unknown optimum.