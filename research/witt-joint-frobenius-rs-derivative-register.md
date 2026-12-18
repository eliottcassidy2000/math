# Joint first-lift Hasse registers: one coefficient bank behind several Reed–Solomon views

The [single-order Frobenius–Reed–Solomon comparison](https://github.com/eliottcassidy2000/math/blob/adea935d62f2b46be6d2388af8121c7dac598b0e/research/witt-unramified-first-lift-bottlenecks-frobenius-rs-code.md) keeps one derivative order at a time. For multiple orders applied to the **same** lift, the individual evaluation banks cannot be chosen independently.

Work over F_q, q=p^f. Write the monic lift as Q=X^q−X+pA modulo p² with deg(A)<q, and let S be a subset of {1,...,f−1}. Compare the first-lift registers at orders p^s, s∈S. Subtract their known baseline (the contribution from X^q−X). The change in the register at order s is the evaluation of A^[p^s] over the full field. This algebraic result applies to differences of lift registers whether or not the local inverse at a given center reaches this precision.

## Exact joint image

For each s undo its Frobenius permutation, then interpolate the values to the unique polynomial B_s of degree less than q. For k=0,...,q−1 let k_s be its s-th base-p digit. The joint image consists exactly of the following banks:

* In view s, the only allowed degrees are k−p^s for k_s≠0.
* For each k, whenever two views s,t have k_s,k_t≠0, the coefficient of degree k−p^s in B_s divided by k_s equals the coefficient of degree k−p^t in B_t divided by k_t.

These are complete consistency conditions. Lucas's digit formula gives B_s coefficient k_s a_k, with no mixing across source degrees. Conversely the consistency conditions define a_k uniquely as soon as any view sees k; remaining coefficients are arbitrary. Thus the kernel has dimension **q/p^|S|**, the joint image has dimension **q−q/p^|S|**, and every admissible joint bank has exactly q^(q/p^|S|) lift polynomials A modulo p above it. Specifying the baseline makes the same statement for the affine image of the unsubtracted registers.

For independent uniform lift digits, agreeing with any fixed lift in *all named values* of the selected views has probability q^(-(q−q/p^|S|)). The additional order after r distinct orders contributes exactly (p−1)q/p^(r+1) independent field symbols. With p=3, q=81 and two orders, each view has 54 symbols, but the joint bank has **72**, not 108: 36 of the individual symbols are shared. For the actual improvement-at-every-center event, use the zero target on unsubtracted registers. If every order is strictly below f−1 and the single-order depth hypotheses hold for each, the baseline is zero and the probability above applies. Including f−1 makes simultaneous total improvement impossible, since that view alone has a fixed nonzero leading term outside its linear image.

This is an exact overlap law for local polynomial registers, not the full Smith profile, a cross-prime height estimate, or an absolute shtuka.
