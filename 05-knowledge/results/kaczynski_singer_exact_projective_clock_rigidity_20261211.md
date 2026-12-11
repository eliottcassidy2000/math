# Fixed-stride projective charts need not have that first clock

2026-12-11. [Shannon's affine result](shannon_bose_every_admissible_first_affine_clock_20261211.md) says every nonempty affine fixed-stride family contains a chart whose first clock is that stride. The analogous assertion for projective lines through 1 is false, already over F_4 in degree three. This is distinct from the [full-degree obstruction for higher-rank spaces](gauss_frobenius_full_degree_projective_threshold_20261211.md): in rank two every nonscalar point has full degree once one does.

Let T be q-Frobenius on F_(q^m), q=p^k. In the joint model of lines W through 1 that are T-stable and have full degree, every chart has the same first absolute Frobenius clock:

* If m divides q-1 (tame), there are phi(m) charts; each has first clock ord_m(p).
* If m=p (wild), there is one chart; its first clock is 1.
* Otherwise no such chart exists.

**Proof.** In the tame case the chart contains the scalar 1-eigenspace and a unique other T-eigenline with primitive mth root eigenvalue lambda. Normal basis implies there is exactly one ambient eigenline for each lambda. Absolute Frobenius sends this chart to the chart for lambda^p. The first return is therefore exactly ord_m(p), independent of lambda. In the wild case the unique rank-two kernel ker(T-1)^2 is canonically defined over F_p and hence fixed by F. The rank-two return criterion rules out the other cases.

In particular, take p=2, m=3 and any even k. The q-Frobenius fixes two marked full-degree projective lines, but both have first clock 2. If k>2, demanding first clock k is impossible in that fixed family. For p=2,q=4,m=3 there is a stronger smallest example: **five** marked full-degree projective charts fixed by F^6 have exact clocks 2 and 3 only. Counting by the [rank-two formula](kaczynski_frobenius_marked_affine_projective_exact_fibers_20261211.md), the respective fixed counts at strides 1,2,3,6 are 0,2,3,5; inversion gives zero at 6. Thus allowing a non-joint stability regime does not restore Shannon's affine conclusion.

Generally if P(e) denotes the exact rank-two full-degree fixed-stride count in that note, the first-clock census is exactly

    E(e) = sum_(d|e) mu(e/d) P(d),   for e|km.

When e is a multiple of k, a chart fixed under F^e need not be T-stable; the joint table concerns T-stability only, or any stride whose cyclic subgroup already contains T. At e=k the table gives the exact fixed family.

Finite scan using the formulas: for p in {2,3,5,7,11,19}, 1<=k<=20, 3<=m<=55, and e|km, 35,060 fixed families were nonempty. Of those, 1,639 had no projective chart with first clock e. These are exact integer formula counts, not claims of multiplicative primitivity.
