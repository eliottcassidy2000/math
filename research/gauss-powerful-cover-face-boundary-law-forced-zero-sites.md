# The powerful-cover leading constant with forced-zero sites

The [positive-face theorem](https://github.com/eliottcassidy2000/math/blob/438bc54eed948eacf99e604f4b005aa61d2de915/research/littlewood-powerful-window-positive-optimal-face-log-tail.md) gives an Euler product times a transverse cone integral when the minimizing cover face has no identically zero coordinate. Here is the boundary law without that assumption. It retains the actual small powerful values at the sites forced to zero.

Use the cover notation Q={x≥0:Ax≥b}, c=(1/2,…,1/2), α=min_Q c·x, P={x∈Q:c·x=α}, d=dim P. Let I be the sites positive somewhere on P, J the sites vanishing everywhere on P. Let L=span(P−P), regarded as a subspace of R^I, and let A_* denote the rows tight everywhere on P. For v∈R_+^J, define the transverse weight

    W(v) = ∫_(z∈L^⊥, A_*,I z + A_*,J v ≥ 0) exp(−c_I·z) dz.

At each prime, define a finite positive measure on the J marks by

    ν_(J,p)(β) = (1−1/p)^|I| E_p[(∏_(i∈I) B_(i,p))^(1/2) · 1{B_(J,p)=β}].

Take their independent product, multiplying their total masses and assembling the sitewise integer marks, to obtain ν_J. Then the natural-density asymptotic is

    T^(−α) (log T)^d · 2^(−|I|) vol_d(P) · ∫ W(log β) dν_J(β).

The constant is finite and strictly positive. Conditional on the threshold event, the J values converge to the discrete law proportional to W(log β)dν_J(β). The macroscopic log shares converge to the uniform measure on P, independently of those J marks. Thus a coordinate that vanishes in the rescaled picture need not be locally unmarked or have its original marginal law.

## Geometry and the uniform domination

Take a relative-interior x₀ of P, which is positive on I and zero on J. The full transverse cone is

    K = {(z,v): z∈L^⊥, v≥0, A_*,I z+A_*,J v≥0}.

There is η>0 with c_I·z+c_J·v ≥ η(|z|+|v|) on K. To see this, x₀ plus a sufficiently small multiple of any nonzero (z,v) in K is feasible: inactive constraints have slack and the I coordinates are positive. A nonpositive directional cost would contradict minimality or give another point of P in a direction orthogonal to L. Compactness gives the uniform margin. In particular W(v)≪exp(c_J·v−η|v|).

With t=log T, fix the J marks at v and write the I logs as t x₀,I+w+z, w∈L and z∈L^⊥. The allowed w-section divided by t^d tends to vol_d(P) for each fixed (z,v)∈K. This follows directly from the scaled affine inequalities; fixed lower caps on the I logs remove only vanishing face volume, since x₀ is strictly positive there. Its unscaled volume is O((t+|z|+|v|)^d): the sum of all nonnegative coordinates is controlled by their total cost αt+c_I·z+c_J·v. Domination through the cone shows that the normalized continuous contribution is at most C exp(c_J·v−η'|v|) for any fixed smaller η'>0, uniformly over t≥1. It also proves the uniform-face conditional law by inserting a bounded continuous function of the scaled shares into the w integral.

## Extract square carriers only at the positive sites

In the joint local valuation law extract one square carrier at each i∈I, leaving J exact. Equivalently convolve at each prime with the factors δ₁−p^(−2)δ_(p²,i) only on I. The resulting signed correction h(a_I,β_J) is absolutely summable in weight ∏_(i∈I)√a_i · ∏_(j∈J)β_j^(1/2−ε) for small fixed ε>0. For p larger than the offset diameter, only one site can have a nontrivial mark. At I the leading p² term cancels and the remainder is summable (the next retained exponent is at least three); at J the p² terms already contribute O(p^(−1−2ε)) in this norm. At finitely many smaller primes, two valuations cannot simultaneously exceed the maximum v_p of the fixed offset differences, so their weighted moments also converge.

For each fixed correction atom and J tuple, use a continuous approximation to the I square carriers, matching [the positive-face argument](https://github.com/eliottcassidy2000/math/blob/438bc54eed948eacf99e604f4b005aa61d2de915/research/littlewood-powerful-window-positive-optimal-face-log-tail.md): the interval [2log m,2log(m+1)) has exponential weight 1/(m(m+1)), versus 1/m² discrete. The relative error is arbitrarily small away from fixed lower I coordinate slabs. Those slabs have zero normalized face contribution. Increasing all I coordinates by a vanishing fixed amount absorbs the box-rounding error, since A is nonnegative. The correction shifts the I log variables by log a_i, multiplying the density by ∏√a_i; it only inserts fixed lower caps there. The uniform bound above, with ε chosen so that ε Σ v_j≤η'|v|, remains summable in the correction norm. Thus dominated convergence gives the stated limit, and applies to every bounded test of the J tuple as well.

Finally, summing h(a_I,β) against ∏√a_i produces exactly ν_J: at each prime an extracted carrier contributes the scalar 1−1/p after weighting, and the remaining expectation is the positive expression displayed above. The weighted product is well-defined by the same norm estimate (or its specialization with weight one on J). The factors have positive total mass and the nontrivial J atoms are summable in probability. W(v)>0 on finite v because a strictly positive transverse direction satisfies all active inequalities (project the all-ones I vector, which preserves the active row values; every tight row has at least one I site since its right side is positive). This verifies positivity independently of a separate lower bound.

For the star of pairwise tests with at least two leaves, the center is the sole positive site (log-share one), and its leaves are exactly J. The transverse coordinate has lower bound −min_j log β_j, yielding W=2√min_j β_j. The boundary constant is the square-root moment of the minimum under the center tilt, rather than the product of leaf half-moments. This recovers the mechanism of the [shared-window minimum law](https://github.com/eliottcassidy2000/math/blob/8df2af6be3c7e80ab4c8da662ed4a673f0186b16/research/littlewood-erdos367-935-overlap-marked-overshoot-limit.md). The [fractional-cover log order](https://github.com/eliottcassidy2000/math/blob/d8426e9931ab0e07f323417887aaf05d502e3a34/research/erdos367-935-fractional-cover-optimal-face-log-power.md) is unchanged. This is a density result, not a bound on individual powerful blocks.
