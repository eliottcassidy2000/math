# Resolve mixed-degree budgets by the actual remainder channel

The [mixed-degree pair budget](https://github.com/eliottcassidy2000/math/blob/d813249dd8445e446acef136c7ac7c91bf205835/research/erdos-higher-full-mixed-degree-pair-budget.md) replaces each site's tame weights by their maximum over its allowed remainders before combining tests. Keeping the actual channels until after combination can give a strictly stronger bound.

For a fixed-fraction 12-full block, mark sites A,B with allowed nonzero remainders {3} and {4}, respectively. Let each of m≥1 additional marked sites allow {3,4}. Then the product of these m+2 **original coefficients** satisfies
```
∏ A_i ≫ F₃(X)^(8(m+1)) F₄(X)^(5(m+1))
      = (log X)^(13(m+1)) / (log log X)^(75(m+1)).
```
For m=1 the leading exponent is **26**, versus **21** for the site-max assembly on the *same support profile*. Both numbers are sharp optima of their respective leading-order linear tests, not best possible arithmetic bounds.

## Remainder-level assembly and discard penalty

For allowed remainder s at site i, set z_(i,s)=(r+s)log b_(i,s)≥0 and c_(s,d)=(d−gcd(d,s))/(r+s). The [exact tame pair bound](https://github.com/eliottcassidy2000/math/blob/a42e074ad3e0aef3ae036d5603ab33cab8b19f26/research/erdos-higher-full-exact-tame-pair-ramification-budget.md), in a fixed polylogarithmic coefficient box, gives for a test e=(i,j,d)
```
∑_(u∈{i,j}) ∑_s c_(s,d) z_(u,s)
   + (d−1)(log a_i+log a_j) ≥ log F_d − O(1).
```
Here a_i is the discarded cofactor; its contribution is at most (d−1)log a_i regardless of its exponent profile. For nonnegative weights w_e impose a separate constraint at **every actual channel** (i,s):
```
∑_(e incident to i) w_e c_(s,d_e) ≤ 1.
```
Adding tests then charges at most log(A_i/a_i) at site i over its retained channels. Put κ_i=∑_(e incident to i)w_e(d_e−1). Using ∏a_i≪Q from the small-prime seam and restoring the a_i in the original coefficient product gives
```
∏ A_i ≫ [∏_e F_(d_e)^(w_e)] Q^(−max_i max(κ_i−1,0)).
```
For bounded discard, the Q factor is a constant. To remove the coefficient box for the product claim, choose its exponent K greater than Σw_e: a coefficient above the box supplies the claimed product by itself since Q≥1 and all other coefficients are at least one. The leading LP now has one capacity constraint per site and remainder rather than one per site. In particular two degrees can read different channels without pretending to charge the same coefficient mass twice.

## Exact strict separation at threshold 12

Let the two pure sites be A:{3} and B:{4}. Cubic comparison of A with B forces the residue-4 cost at B to be ≥8 log F₃−O(1); likewise compare A with each mixed site to force its own residue-4 cost. Quartic comparison of B with A forces the residue-3 cost at A to be ≥5 log F₄−O(1); compare B with each mixed site to force its residue-3 cost too. The two tame coefficients are 2/16=1/8 and 3/15=1/5, respectively. Every forced cost concerns a distinct actual channel. This proves the bound with weights 8 and 5 and gives Q penalty exponent 16(m+1)+14 if discard is allowed to grow.

For the site-max LP each pure site costs at least 5 and 8 respectively, while a mixed site costs at least 8. The vector of costs (5,8,8,…,8) satisfies all leading pair constraints, including degrees 6 and 12: their coefficients on channel 3 are 1/5 and 3/5, and on channel 4 are 1/4 and 1/2. Hence the collapsed optimum is 13+8m. For the residue-resolved LP the preceding forced costs sum to 13(m+1), and assigning each residue-3 slot cost 5 and each residue-4 slot cost 8 is feasible for all tests (the same coefficients for degrees 6 and 12 only increase the pair loads). This certifies both optima explicitly. For m=1, resolving the channel makes a five-power difference in log X.

The [named remainder support refinement](https://github.com/eliottcassidy2000/math/blob/9f1e120a6812603e450907827ade302fc78bb58c/research/erdos935-higher-full-marked-remainder-support-refinement.md) separates physically present and absent channels; the [second remainder tail](https://github.com/eliottcassidy2000/math/blob/d73455f21c7fbb35f7e405a24b9b65f16d80e7bf/research/erdos-higher-full-remainder-second-layer-tail.md) keeps the same channels in the probabilistic direction, while the [adjacent maximizing atom](https://github.com/eliottcassidy2000/math/blob/283cc805e26a2f9531e2b45749a2e7f65af50c73/research/erdos-adjacent-maximizer-atom-conditioned-gaussian-split.md) is a contrasting example where totals conceal distinct slot costs. This is an effective marked product restriction, not a proof of either unrestricted Erdős assertion.

**Arithmetic scope update.** [Shannon's cross-degree anchor rigidity](https://github.com/eliottcassidy2000/math/blob/047423ebe62714a18417e6c95d3c98a1a807d222/research/erdos935-shared-remainder-one-no-local-obstruction.md#cross-degree-anchor-rigidity-the-finite-modulus-answer-is-not-the-global-answer) effectively excludes this bounded-discard 12-full example at large height: the {3} site is a cubic anchor and the distinct {4} site a quartic anchor. The 21 versus 26 comparison remains a strict result for the formal pair LP, not an asymptotically populated stratum. By contrast the [crossing-menu grid construction](https://github.com/eliottcassidy2000/math/blob/82d06c10c7c4dd43c02f77dd1493a1464dea3d7a/research/erdos-higher-full-crossing-channel-optimal-grid-unbounded.md) has no missing prime channel at any site.
