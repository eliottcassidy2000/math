# Prime-power energy defects propagate differently at odd primes and at two

December 10, 2026. The [reciprocal-binomial energy recurrence](collatz_phase_weighted_energy_closed_reciprocal_binomial_20261210.md) gives separate [odd-prime](https://app.slack.com/archives/C0CR5PHT4LR/p1796885974463549) and [dyadic](https://app.slack.com/archives/C0CR5PHT4LR/p1796886010398009) jumps. At odd primes the denominator defect persists into the *neighboring* budgets with an exact quadratic correction. At two there is stronger cancellation in the reciprocal sum itself:
    v_2(S_(2^a)−1) = 2a−3  for a≥4.
An actual dilogarithm identity explains the dyadic doubling of precision; it is not just a vanishing residue in a small-block census.

Write S_b=sum_r 1/binom(b,r), T_b=S_b−2, and
    E_b = A(b) T_b −14b+30−16/b,   A(b)=10(b−1)²+16,
for the full weighted energy when b≥4. The screening numerator is 3b−5 at b≥12 by [the exact cutoff](harmonic_collatz_phase_exact_pure_screening_budget_cutoff_20261210.md).

## Odd prime-power neighborhoods

Fix an odd prime p and put n=p^a. For every fixed j in 1,…,p−1 and all sufficiently large a,
    v_p(E_(n+j)) = −a + v_p(A(j)) + 1_(j=p−1).
Consequently the screening rate at n+j has valuation
    a − v_p(A(j)) − 1_(j=p−1) + v_p(3j−5).
Neither formula treats the center j=0, where the separate −16/n term can cancel with the reciprocal sum as at p=3.

Indeed n T_n is a unit: Lucas's theorem gives
    n T_n = sum_{r=1}^{n−1} r/binom(n−1,r−1) ≡ 1/2 (mod p)
by pairing consecutive terms of the alternating sum. Now T_b=1/b+[(b+1)/(2b)]T_(b−1). From n+1 through n+j the additive terms and all denominators are p-adic integers, and the multiplier on T_n is exactly
    2^(−j) (n+j+1)/(n+1).
It is a unit except at j=p−1, where its valuation is one for a≥2. Since the multiplied T_n has negative valuation when a is sufficiently large, the additive terms cannot change it. In E_(n+j) the independent rational correction is integral. For a>v_p(A(j)), A(n+j) has valuation v_p(A(j)); once the leading term still has negative valuation, its valuation is final. The numerator formula follows the same way from 3(n+j)−5.

For p≥7 the missing depth at an interior offset is governed by the quadratic residue condition (j−1)²=−8/5 mod p, equivalently the quadratic character of −10. For instance at p=41 offsets 9 and 34 have A(j) divisible by 41 exactly once, so they lose one denominator digit while the neighboring nonspecial interior offsets do not. At the final offset p−1, the extra polynomial correction is governed by A(−1)=56 mod p, in addition to the one-step recurrence loss. At p=7 this gives a two-digit drop there for large a. This is a local number-theoretic distinction inside the same finite symbolic experiment.

## The deeper dyadic cancellation

The closed recurrence solution is
    S_n = (n+1)/2^(n+1) · sum_{j=1}^{n+1} 2^j/j.
Over Q_2, the infinite sum is −log(−1)=0 (the power-series logarithm is additive on 1+2 Z_2, so its value on −1 vanishes). It follows that
    S_n = −(n+1) sum_{h≥1} 2^h/(n+1+h).
Subtract the value at 0 and expand by a finite algebraic identity, not by assuming termwise Taylor convergence at a varying n:
    S_n−1 = −n A_1 + n² A_2 − n³ R_n,
    A_1 = sum_{h≥1} 2^h h/(h+1)²,
    A_2 = sum_{h≥1} 2^h h/(h+1)³,
    R_n = sum_{h≥1} 2^h h/[(h+1)³(n+1+h)].

Here A_1=(Li_1(2)−Li_2(2))/2=0. For Li_1 this is the logarithm just used. For Li_2 the identity
    Li_2(x)+Li_2(x/(x−1)) = −log²(1−x)/2
holds formally at the origin: differentiate using Li_2'(x)=−log(1−x)/x and compare constants. Both sides converge at x=2 over Q_2, where x/(x−1)=2 and log(−1)=0. The quadratic term A_2 has valuation −3: its h=3 term is uniquely minimal. For odd h write k=v_2(h+1), so h≥2^k−1 and the term's valuation is h−3k; the even h terms are integral.

For n=2^a≥16, if h+1<n then v_2(n+1+h)=v_2(h+1), so the remainder term has valuation at least h−4v_2(h+1)≥−5. If h+1≥n then h≥15 and
    h−3log_2(h+1)−log_2(n+1+h) ≥ h−4log_2(h+1)−1 ≥ −2.
Thus v_2(R_n)≥−5. In S_n−1 the first term is zero, the second has valuation 2a−3, and the last has valuation at least 3a−5>2a−3. This proves the exact dyadic valuation. In particular T_n is a unit near −1, so at the even rung of the energy formula the term −16/n is genuinely the source of the deep pole once a is large. The exact stronger valuation also holds for n=t·2^a with any fixed positive odd t and sufficiently large a: use the equality of denominator valuations only for h+1<2^a, and elsewhere n+1+h≤(t+1)(h+1). This leaves the same remainder bound −5 for large a, since the new constant log_2(t+1) is fixed. The dyadic comparison keeps a second-order logarithmic cancellation that reduction alone cannot read.
