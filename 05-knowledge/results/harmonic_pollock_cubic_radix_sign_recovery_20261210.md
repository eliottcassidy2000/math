# One cubic moment decodes the whole Pollock martingale sign word

December 10, 2026. The [two-point kernel](harmonic_pollock_mixed_nodes_identical_covariance_kernel_20261210.md) loses every layer sign; [Euler's mixed third entries](https://app.slack.com/archives/C0CR5PHT4LR/p1796898777534309) show specifically how a sign survives when its two deeper appearances are paired. On the diagonal, the entries add up to a simple signed radix expansion. One exact unfiltered third moment recovers **all** signs, not just the split/nonsplit label, at every odd prime. The dyadic case has a genuine final hidden bit.

Put r=1/p and E_j(z)=1_{p^j|z}−r·1_{p^(j−1)|z}, j≥1, for Haar-uniform z∈Z_p. For any signs ε_j and finite depth K put X=Σ_(j≤K) ε_j E_j. It is centered. Its variance and complete translated covariance kernel depend on p,K but not on the signs. Its third moment is
    E X³ = Σ_(j=1)^K ε_j w_(j,K),
    w_(j,K) = (1−r)(1+r)r^j − 3(1−r)r^(K+1).
For odd p this is an injective map on all 2^K sign words, and the minimum difference between distinct readings is exactly
    2w_(K,K) = 2(1−r)(1−2r)r^K.
Thus absolute error less than w_(K,K) suffices for nearest-reading recovery; more accuracy than the size of the last layer is genuinely required to recover it in the worst case.

**Calculation.** A term with a unique deepest index has expectation zero by conditioning. On the parent cylinder of E_l with j<l, E_j is the constant 1−r, so E(E_j E_l²)=(1−r)² r^l. Also E E_j³=(1−r)(1−2r)r^j, from a centered Bernoulli variable of parameter r on a parent cylinder of probability r^(j−1). The squared sign of E_l disappears. The coefficient of ε_j is therefore
    (1−r)(1−2r)r^j + 3(1−r)² Σ_(l=j+1)^K r^l,
which gives the formula above.

For odd p, all the weights are positive and w_(j+1,K)≤r w_(j,K). The first index on which two sign words differ decides the sign of the difference: the remaining tail sums to at most r/(1−r) of its weight. If their first difference is before K, then the remaining gap after canceling the maximal tail is at least
    w_(j,K) (1−2r)/(1−r) ≥ w_(K,K),
since w_(j,K)≥w_(K,K)/r and r≤1/3. Equality in the global minimum occurs by flipping only ε_K. Greedy exact decoding reads the sign of the remainder, subtracts that signed weight, and repeats. At infinite depth the weights are (1−r)(1+r)r^j; the formula follows by dominated convergence, since |X|≤O(1+v_p(z)) and all its moments are finite. Infinite sign sequences for odd p remain distinct, and the smallest possible gap between prefix classes differing first at j is 2(1+r)(1−2r)r^j, attained by opposing constant tails.

**What changes at 2.** The same finite formula gives w_(K,K)=0 and positive weights for every earlier index. Each earlier weight strictly exceeds the sum of the later weights at finite depth (their ratios are at most 1/2, with a finite tail). The first K−1 signs are still recovered and the last is invisible. In fact its invisibility is stronger than a cubic coincidence: on the last parent cylinder the only changing summand is the final symmetric ±1/2 increment, and all earlier terms are constant there. Flipping it leaves the entire one-point law unchanged. At infinite depth the cubic reading becomes an ordinary signed binary expansion; the only collisions come from the familiar two expansions at a binary endpoint, namely opposite constant tails after the first unequal digit.

For the local Pollock forms at odd primes, the all-positive word and the alternating word are just two inputs of this theorem. The unfiltered third statistic works because the weights are ordered by depth and a sign from a paired deeper layer cancels. This is not an assertion about positive-height global Pollock representations.
