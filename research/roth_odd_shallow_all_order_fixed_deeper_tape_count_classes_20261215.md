# Fixed deeper tapes give one eventual count class, or none, at every order

Let v₁,…,v_s be a fixed finite 2-adic tape. The actual tape consists of those deeper entries 2v_i and N variable odd entries. Fix order k≥2. Put
```
M_j=2^(j+v₂(j!)),  Q_j=(-1)^j(2j−1)!!,
V_l=Σ_i binom(v_i,l),
R_j=Q_j^(-1) Σ_(l=1)^j 2^l (j)_l Q_(j−l) V_l  mod M_j.
```
Here Q₀=1 and (j)_l is the falling factorial. Then:

* If R_k does not reduce to R_j for some j<k, no N can work.
* Otherwise every realizing N belongs to the one class R_k mod M_k. Every N in that class with N≥ 2^ceil(log₂ k)(2^k−1) works, constructively. A sharper sufficient bound is the size of the actual positive-multiplicity seed for that count below.
* For k=2 or k≥4 the stated bound is below M_k. Thus at most the least positive representative of that one class can still require a separate small-count test.

This extends the [fixed deeper classifications at order three](https://github.com/eliottcassidy2000/math/blob/f8fb1375bad4ac60e24474ca8e5e300b11b77159/research/roth_actual_shallow_count_first_three_exact_cancellation_20261215.md) and [order four](https://github.com/eliottcassidy2000/math/blob/aa3b2841b990e7d0ba0d4b653d17bf2ec0a2629b/research/roth_four_actual_shallow_moments_sharp_128_without_deeper_tape_20261215.md). The necessary period is the same as the [sharp no-deeper period](https://github.com/eliottcassidy2000/math/blob/e56c1725347b1f571b495233d895b88dabeb487f/research/ramanujan_roth_all_order_odd_shallow_zero_moments_factorial_chart_20261215.md), but an actual deeper tape can shift the class or obstruct it at all widths.

## Proof and exact seed prescription

Use z=(x−1)/2 for each shallow odd x. On a deeper entry x=2v_i this transformed value is v_i−1/2. The first k full x-moments vanish exactly iff their transformed moments equal those of N+s copies of −1/2. In the binomial basis the shallow target is
```
B_j = N binom(−1/2,j) − Σ_(l=1)^j V_l binom(−1/2,j−l).
```
Multiplication by 2^j j! and cancellation of Q_j shows integrality iff N≡R_j mod M_j. The moduli are nested, so incompatibility kills every N and otherwise leaves exactly the asserted class. Note that the last equation alone need not imply the earlier ones: for deeper tape (2), the k=3 residues are N≡0 mod2, 4 mod8, 2 mod16. The last two cannot hold together. The deeper tape (8) gives compatible counts 8 mod16 through order three, but at order four forces 0 mod128, so at order four no count works.

For sufficiency import the all-order factorial chart: with m=ceil(log₂k), the primitive of binom(z,j−1) is a triangular combination of binomial rows whose coefficient on a difference of r rows has valuation at least −r. Seed the binomial sums at respective precisions m+k−j. On support 0,…,k choose multiplicities from highest to lowest, each as the positive representative of its remaining residue modulo 2^(m+k−j). This gives one marked entry at each of 1,…,k and fits if the counts sum to at most N; pad zeros. The primitive changes divided by 2^m are now integral, and the chart jointly lifts them. Its unit derivative and triangular first-bit correction do not depend on what the integral targets B_j are. The total of the allowed positive representatives is at most 2^m(2^k−1). This bound is below M_k when v₂(k!)≥m, which holds at k=2 and at k≥4. The finite cutoff is sufficient, not a claim that each least positive representative is realizable. A soluble example where the deeper tape genuinely shifts the count is k=3 with deeper tape (8): N=24 is compatible, and its actual descending seed uses at most 24 entries (or use the three-moment classification for n≥16).

A fixed deeper tape is not being varied during this argument. Finite precision outputs are truncations of the resulting 2-adic tape, not positive real zero sums of even powers. These are local obstructions and constructions with prescribed ordinary slips, not permissions in the released terminal rows. The [odd-affine moment atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/edc0cf39bc438ff5c4315a18543f9c73acaeb3a7/abstract-concepts/odd-affine-moment-slice-binomial-lattice.md) separates target membership from availability of a named chart.
