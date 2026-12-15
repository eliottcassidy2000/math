# Joint root gates of binomials with the same radicand

The [single binomial reporting spectrum](https://github.com/eliottcassidy2000/math/blob/4df4e7512a9a0b4e99ad0ff107c6123928eda9ac/research/roth_binomial_root_gate_full_frobenius_degree_spectrum_20261215.md) has a joint version for a bank of degrees d_i with the same b. Write D=lcm_i d_i and assume maximal Kummer group at degree D as in that note (for example some rational prime outside D has valuation of b coprime to D). This is a result about all good rational primes via the same Chebotarev theorem, not those selected by Roth's proof.

Condition on a cyclotomic lane u mod D and set g_i=gcd(d_i,u−1). For any subset J of the bank, the density *within the lane* that every gate in J has roots is
```
    1/lcm_(i∈J) g_i .
```
If present, gate i then has precisely g_i roots and its whole-unit-torus report degree is p−1−g_i (above the finite source thresholds). Inclusion–exclusion on these intersection probabilities gives every combination of gate states. In particular two gates are independent in that lane iff gcd(g_i,g_j)=1, unless a gate is constant, which is included in that case.

Indeed choose a D-th root of b and the root-index set Z/D. All affine maps x↦ux+v occur, with v uniform in the fixed cyclotomic lane. Raising the chosen D-th root to D/d_i gives the projection of root indices mod d_i; the translations project by the same reduction. The gate is active iff v≡0 mod g_i. All simultaneous conditions therefore apply to the *same* v: the probability is the reciprocal of their lcm, not the product of reciprocals.

A two-gate relational statistic needs no field-by-field list. Let R_d and R_e be the numbers of rational unit roots (zero when the gate is absent). In a fixed lane,
```
 E[R_d R_e | u] = gcd(g_d,g_e) = gcd(d,e,u−1).
```
Write n=gcd(d,e). Averaging over u, using gcd(n,u−1)=Σ_(a|n,a|u−1) φ(a), gives E[R_d R_e]=τ(n), because u is 1 mod a with probability 1/φ(a). Each marginal mean is 1, so their covariance is τ(gcd(d,e))−1. For d=3 and e=15 with b=2 the covariance is one, even though the 15-root gate has several distinct cyclotomic discounts; for coprime degrees the projections are independent by CRT on the affine group. The same argument gives all mixed moments in a fixed lane by replacing the numerator with the corresponding product of powers of g_i.

The [affine Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c2fcc160b824f49214ce2fb417824fe026a3954d/abstract-concepts/affine-frobenius-fixed-points-price-root-gate.md), [filtered carrier comparison](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md), and [problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) distinguish coherence of the shared carrier from actual terminal selection. The [fixed-axis jet multiplier bound](https://github.com/eliottcassidy2000/math/blob/85441534cf47c31815f9a0d524a190f511486785/research/roth_fixed_axis_exact_jet_order_and_cubic_degree_six.md) prices a different, pointwise requirement. The [15 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/15) is an independent archive index, not evidence.
