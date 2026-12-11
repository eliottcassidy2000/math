# Sharp linear mesh error for the fixed-profile logarithmic inverse

Combine [Euler's weighted variation bootstrap](https://app.slack.com/archives/C0CR5PHT4LR/p1797030344066999) with [quadratic primitive interpolation](grh_finite_log_bank_quadratic_mesh_no_log_20261211.md). On a uniform log mesh, or one with comparable adjacent spacings, the fixed-profile center error improves to

    O(sqrt(M delta) + M h + M exp(−lambda D)),   0<lambda<1 fixed,

and the linear-in-h order cannot be improved in the abstract monotone-tail model even if one has every exact sample on hZ. This is not a signed bound for actual primes or a statement about motion of the optimizing profile.

## Weighted bootstrap with quadratic stencils

Put the center at zero and take W(t)=epsilon+exp(−lambda (D−|t|)_+), E=sup_t |rho(t)−c|/W(t). On each interval of length l<=1 near t the variation is O(Ml+E W(t)): use d rho=rho dt−d mu with mu nonnegative and bound the endpoint difference by the definition of E. W changes by at most a fixed factor at distance one.

Use the three-node interpolation stencil on a, and integrate its error against d rho via the primitive J of K. Within 4h of the cusp the J error is O(h), giving weighted variation cost O(Mh²+E W(t)h). At dyadic distance u between h and 1, its error is O(h³/u²), so the contribution is O(h³/u² · [Mu+E W(t)]). Sum those geometric series to get the same O(Mh²+E W(t)h) pointwise bound. Beyond one unit, the primitive's third derivative decays exponentially and costs only O(Mh³) by the unit-interval variation bound. The gain over linear interpolation is precisely the summable factor h³/u² in place of the harmonic sum from h²/u.

The inverse bump Q_epsilon has weighted L1 norm O(1/epsilon): W(t−x)<=exp(lambda |x|)W(t), and the tail of Q decays at rate 2. Apply it to the interpolation defect and to the O(delta) interpolated sample error in the observation interval. Outside that interval its exponential tail costs O(M W(t)) whenever t is at least two units from the boundary; near or outside the boundary the same weighted bound is already trivial. Apply the two one-sided bumps and divide by W(t)>=epsilon. This yields

    E <= C [ M + (delta+M h²)/epsilon² ] + C(h/epsilon) E.

Choose epsilon a sufficiently large constant times max(sqrt(delta/M),h), whenever this is small; otherwise the final estimate is trivial by boundedness. Absorb the final term and evaluate W at zero. These are the same assumptions as before, with no density regularity imposed.

## Why a linear mesh term is necessary

Take the exact transfer K and a uniform mesh hZ. Let omega=2pi/h, R=Khat(omega)/Khat(2omega), and set

    rho_0(t)=c,
    rho_1(t)=c+a[cos(omega t)−R cos(2 omega t)].

Here take c=M/2 and a a sufficiently small absolute constant times M h, with h sufficiently small. The explicit multiplier gives R tending to 2. Both profiles are in [0,M]; moreover rho_1'<=rho_1 because its derivative has amplitude at most a omega(1+2R), which can be made smaller than its positive minimum. Thus e^(-t)rho_1(t) is decreasing, tends to zero at +infinity, and represents a nonnegative tail in the original variable. Both profiles are valid on the full log line.

The area difference at mesh points is exactly zero: the two cosines there equal one and their transformed amplitudes agree by the choice of R. The center tail difference is |a(1−R)| comparable to M h. This gives indistinguishable exact sampled data and proves sharpness of the mesh order for the general model. If one imposes an additional decay rule at negative log infinity, one can truncate far to the left at arbitrarily small error on any fixed observed band; the exact infinite-mesh example itself only uses the declared boundedness and monotone-tail hypotheses.
