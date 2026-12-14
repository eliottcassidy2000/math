# Diffuse sheet banks: Gaussian correction to the best singleton-star cost

Contrast the [three separated top sheets and a flat median](https://github.com/eliottcassidy2000/math/blob/8b7c4773787b062b67b5f2e26b9a0bc56d827fa4/research/weil_mixed_prime_separated_star_median_parity_20261214.md) with a sequence of growing banks in which no prime dominates the root-sum-square. Put S=sum p, Q=sum p², m=max p, and assume m/sqrt(Q)→0. Then the **minimum over all integer centers, with no denominator condition**, of the normalized same-sign singleton-star cost is
```
S/2 + sqrt(Q/(2π)) + o(sqrt(Q)).
```
Every optimizing center is S/2+o(sqrt(Q)). No claim is made about the minimum among odd-numerator centers in this limit, or across all trade footprints.

## Two distinct pieces of the limit

The [exact hinge law](https://github.com/eliottcassidy2000/math/blob/243bb6057a9b4b0f5dba71f2d3adba9cedb5756b/research/ramanujan_mixed_prime_same_sign_star_all_dimensions_20261214.md) has a convenient probability form. Choose a fair random subset, write X for its sum, M for its largest element (zero for the empty subset), and R=X−M. For center u the normalized cost is
```
C(u)=S+u−2 E min(u,R)=S−E R+E|R−u|.
```
This splits the cost into a mean term and a median absolute error. Pointwise 0≤M≤m gives E R=S/2+O(m). If σ=sqrt(Q)/2, then (X−S/2)/σ is the sum of independent signed weights p/sqrt(Q). Its characteristic function is the product of cos(tp/sqrt(Q)). At each fixed t, log cos v=−v²/2+O(v⁴) and sum p⁴/Q²≤m²/Q→0. Hence the characteristic functions converge to exp(−t²/2). Removing M/σ=o(1) preserves the limit. The standardized R have uniformly bounded second moments (the signed sum has variance one, and M/σ→0), so their absolute first moments converge to E|Z|=sqrt(2/π), Z standard normal.

An integer with minimum absolute error is an integer median; medians are integers or interval endpoints for an integer-supported law. After normalization every median tends to zero, since the normal distribution function lies strictly below one half to the left of zero and above one half to its right. By the triangle inequality their mean absolute errors differ from that at the standardized center zero by o(1). Multiplication by σ gives the claimed constant. This shows why a dispersed chart can have a correction on the root-sum-square scale rather than the largest-prime scale.

## Replay and archive connection

Using the exact prefix subset-sum count, the first 16 prime sheets give the unconstrained center 141 and the best odd-numerator center 140, with a gap 423/32768 in normalized cost. On the first 32, 64 and 100 prime sheets the least unconstrained centers are 800, 4142 and 11537 respectively, and each already gives an odd numerator. This is only a finite observation about parity.

The [Pollock–Collatz five-branch result](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/05-knowledge/results/pollock_collatz_five_branch_count_gaussian_20261210.md) derives a Gaussian by first isolating fair dyadic innovations. Here independent fair bits are exact in the auxiliary subset measure, and the marked largest element is an error of at most m. This is a concrete transfer of the independent-bit argument, not a statement about Collatz trajectories or Erdős #600.

**Concurrent refinements.** The [prime-bank third-term proof](https://github.com/eliottcassidy2000/math/blob/f7c98df0de53471d7fe2d8d411b5622b42aff179/research/mixed_prime_singleton_star_prime_bank_gaussian_cost_third_term_20261214.md) isolates the effect of the removed maximum at order p_s for the first s primes. The general diffuse-bank statement above keeps arbitrary weights and stops at the root-sum-square term. The [parity-only inverse](https://github.com/eliottcassidy2000/math/blob/9f181cc3814f47ba96260329f5fc5e44f4161109/research/mixed_prime_sheet_bank_inverse_from_star_denominator_parity_20261214.md) identifies exactly what the denominator filter remembers; the remaining optimization question is quantitative proximity of its odd centers to a median, not reconstruction of the bank.
