# A uniform next-order penalty for mixing large singleton-shift signs

**Theorem.** In any sequence of diffuse sheet banks (largest prime m=o(σ), where σ²=Σp²/4), distribute the primes into positive and negative classes in any way. In an independent fair subset let M₊, M₋ be the largest selected weights in the two classes, zero if empty. Let W=Σ p ε_p/2 with independent fair signs ε_p. The least normalized cost over **all integer centers, ignoring denominator parity**, is
```
S/2 + E|W| + E(M₊+M₋) + o(m),
```
uniformly over all sign assignments; S is the prime sum. The centered fluctuation contribution is the same for all assignments even at the finer m scale. This extends the [same-sign diffuse result](https://github.com/eliottcassidy2000/math/blob/5806f0024b9fac5fbe8b50bf8bdaaee05efeff7c/research/ramanujan_mixed_prime_star_diffuse_gaussian_cost_20261214.md) and complements the [exact separated-bank signed comparison](https://github.com/eliottcassidy2000/math/blob/dcd158cc06ef0f74b8a1c68b71ee6d88975f6ccb/research/weil_mixed_prime_separated_star_all_signs_20261214.md).

## Proof: condition on just the largest selected-prime marks

Use the [signed-star norm formula](https://github.com/eliottcassidy2000/math/blob/9c066f780d7e94440cd3de96360dd44e5159b69a/research/mixed_prime_signed_singleton_stars_exact_denominator_obstruction_20261214.md):
```
C(c) = S/2+E(M₊+M₋)+E|c−h|,
h = −(signed selected sum)+M₊−M₋.
```
Fix k. Mark the largest k primes of each class, or the whole class if smaller. Replace each maximum by the largest selected marked prime in its class, or zero. The mean absolute error in h is at most 2m·2^(−k), uniformly in the assignment: it requires all k recorded bits in a nontruncated class to be zero. After replacement, the height has the form Y+Z, with Y the **centered signed sum of the unmarked bits** (with the overall minus sign), independent of Z, which depends only on the marked bits and a deterministic constant. Y is symmetric. Its variance differs from σ² by at most km²/2 for fixed k. The law of Y/σ tends to standard Gaussian uniformly: the log-cosine argument uses the identical signs-free characteristic function of the remaining bits, and its errors are controlled uniformly by m/σ and k. In particular Pr(|Y|≤(2k+3)m)=o(1) for every fixed k.

Condition on Z. Symmetry gives E|Y+z−c|≥E|Y| for any z,c. For the upper bound, choose c the nearest integer to E Z. Then |Z−c|≤(2k+3)m. For any real v a symmetric law satisfies
```
E|Y+v|−E|Y| = E (|v|−|Y|)_+.
```
Thus the upper bound exceeds E|Y| by o(m) for fixed k. The same identity applied to the deleted centered independent bits gives E|W|=E|Y|+o(m), since their total absolute amplitude is at most km. Reinstalling the true maxima changes the entire minimum by at most 2m·2^(−k). Take the diffuse-bank limit for fixed k and then let k→∞. All error bounds were independent of the signs.

## Consequences and boundary

Comparing with all signs equal, the cost difference is E min(M₊,M₋)+o(m), using the same subset. If each sign class has a sheet at least ηm, then with probability 1/4 both of those sheets are selected, so the mixed star loses at least ηm/4+o(m). If the smaller of the two class maxima is o(m), the two optima differ by o(m). For the initial prime banks the [sharper absolute-moment estimate](https://github.com/eliottcassidy2000/math/blob/f7c98df0de53471d7fe2d8d411b5622b42aff179/research/mixed_prime_singleton_star_prime_bank_gaussian_cost_third_term_20261214.md) replaces E|W| by sqrt(2/π)σ+o(m), yielding a uniform signed third-term formula there.

The conditioning step uses the same kind of separation between a small observed packet and many independent unseen bits as the [archived Pollock–Collatz branch-count argument](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/05-knowledge/results/pollock_collatz_five_branch_count_gaussian_20261210.md), but the observed packet here is selected by prime size. This does not control the parity price or general trades.
