# One extra prime-power layer restores the circuit's missing norm distinction

**Proved.** In the [m-return transvection circuit](https://github.com/eliottcassidy2000/math/blob/74363d69620ec79a5ca973ecf1416e19e6759154/research/ramanujan_grassmann_duality_arbitrary_arity_transvection_circuit_20261214.md), let m≥3 and q=p^f, with full additive return group of order q^m. Compare two-planes for the circuit with two-planes for its dual bank (equivalently, (2m−2)-planes for the original bank). The two norm images have equal sizes modulo p through p^f, as follows from the [equal free-orbit count](https://github.com/eliottcassidy2000/math/blob/6b1a161438f4e186dab68f7f76e37ec81ce03e80/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md). At precision p^(f+1) they differ, always.

Write G_t=(q^t−1)/(q−1) and L_m=(q−1)^(m−1). At that first separating layer the difference of base-p logarithms of image sizes, **dual minus original**, is

    (−1)^(m−1) (m q^(m−1) − G_m) + L_m G_(m−1).

For q=2 this equals (m−1)·2^(m−1) when m is odd, and −(m−3)·2^(m−1)−2 when m is even. For q≥3 it is positive. At sufficiently high precision the sign is always negative: the exact stabilized difference is

    f (q−1)^(m−2) [ (q−1) − (q^(m−1)−1)(1+(m−2)q) ].

Thus the binary m=3 example changes from equal mod 2, to the dual image larger by a factor 2^8 mod 4, to smaller by a factor 2^8 after all orbit sizes have been admitted. The group norm, common fixed count, and single-element cycle type are three different readouts. This is not an absolute-shtuka construction.

## Count every stabilizer rank by the projection of the plane

Use F=F_q^m for the original coordinate projection and E={z:Σz_i=0} for the dual one, rescaling the circuit relation as needed. Their kernel dimensions are m and m+1. Use a variable X to record h, the rank of the map from additive return parameters to corrections modulo the plane; the stabilizer has size q^(m−h).

When the projection of a two-plane has dimension two, the plane misses the kernel. Its correction rank is the cardinality t of its coordinate support, on **both** charts. In the dual chart the image vectors are independent. In the original chart, for t<m the active images are independent; for t=m a nontrivial tensor relation would require all projected covectors proportional by the unique full-support image relation, contradicting projection dimension two. Let E_j(t) be the number of full-support j-planes in the coordinate-sum-zero space on t coordinates, and F_j(t) the analog in the full coordinate space. The recursion F₂(t)=q²E₂(t)+E₁(t) in the equal-rank argument shows that the contribution to dual-minus-original plane counts for each prescribed t-coordinate support is −q^(2m)E₁(t) X^t, by counting graph lifts.

When the projection has dimension one and t<m, the line in the kernel can reduce correction rank from t to t−1 exactly if it lies in the span of the t active images. There are G_t such lines on either chart, out of G_m and G_(m+1) respectively. The number of projection lines for a prescribed support is L_t=(q−1)^(t−1) in F and E₁(t)=(L_t+(−1)^t)/q in E, by elementary additive-character orthogonality. Their graph-lift counts over a given kernel line are q^(m−1) and q^m, respectively. Combining with the dimension-two contribution gives, for that support,

    q^(m−1) (−1)^t [ (G_m−G_t) X^t + G_t X^(t−1) ].

This expression also works for t=m **if** one first pretends the original image vectors are independent; correcting the original ranks from m,m−1 to m−1,m−2 changes the difference by q^(m−1)L_m G_(m−1)(X^(m−1)−X^(m−2)). Projection zero contributes only the original/dual difference of kernel plane counts, q^(m−1)G_m, at h=0.

Consequently the complete signed plane-count polynomial is

    D(X)=q^(m−1) [ G_m
      + Σ_(t=1)^m binom(m,t)(−1)^t ((G_m−G_t)X^t+G_t X^(t−1))
      + L_m G_(m−1)(X^(m−1)−X^(m−2)) ].

For example at q=2,m=3 its coefficients at degrees 0,1,2,3 are 16,−48,32,0. These are counted planes, not orbit counts.

## From plane counts to the actual precision test

Convert to orbit counts by D(X/q): rank h contributes orbits of size q^h. On each orbit the integer norm has just one nonzero Smith entry, the stabilizer size q^(m−h). Thus an orbit of rank h contributes max(0,j−f(m−h)) to log_p of the image size modulo p^j. The coefficient of degree m of D is zero, which gives equality up to precision f; at f+1 precisely the degree m−1 coefficient of D(X/q) is newly visible. It is the first expression in the theorem. Nonvanishing for binary q follows from its simplified formulas. For odd m both summands are positive. For even m and q≥3, the second summand beats the magnitude of the first: (q−1)^(m−1)≥m q for m≥6, or for m=4,q≥4, and the remaining m=4,q=3 comparison is 104>68. The same estimate applies to even prime powers q≥4.

The two actions have the same number of orbits by Burnside and their individual cycle types. Hence after admitting every layer, the difference equals f times the derivative of D(X/q) at 1. To evaluate it, sum the displayed binomial terms using G_t=(q^t−1)/(q−1): the portion before the final correction is
     
    q^(m−1)/(q−1) · [(q^m−1/X)(1−X)^m + (1/X−1)(1−qX)^m].
     
Equivalently differentiate the binomial sum directly at X=1/q and divide by q. The equality of orbit totals cancels the growing precision term, yielding the stabilized expression stated above.

The proof reuses the [modular norm orbit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/23cc0275940d27628e2cb42f27b03d9f89a3f801/abstract-concepts/grassmann-joint-norm-rank-free-return-orbits.md) and complements the [common-image norm reversal](https://github.com/eliottcassidy2000/math/blob/33792c5c47bfca2ea58bad9ce011a29cafde379d/research/grassmann_common_image_norm_prime_power_reversal_20261214.md): this circuit is invisible at the first layer, and one extra layer restores a distinction which can subsequently reverse.
