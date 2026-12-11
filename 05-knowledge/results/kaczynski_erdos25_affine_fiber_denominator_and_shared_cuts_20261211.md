# Affine fiber denominators and shared activation cuts for countably many charts

This combines [the countable rational-frame theorem](shannon_erdos25_countable_rational_frames_activation_20261211.md) with [prefix-cover capacity for mismatched local digits](kaczynski_erdos25_rational_chart_local_prefix_capacity_20261211.md). The two tail prices are interchangeable: an active family can be charged to clean rational fibers or to a shared cover of ancestor cylinders. Overlap of the latter covers across charts need not be paid separately.

## The denominator belongs to the restricted affine map

A section is a bank of rules specified on one fiber n≡r (mod Q), 0≤r<Q, with v n≡u (mod m) for a fixed reduced u/v in [0,1). Require activation at least the full joint modulus lcm(Q,m) (incompatible rules are discarded). Let V be the section's unactivated Haar union. Put

    g=gcd(Q,vr−u),   β=vQ/g,   c=(u−vr)/g.

On n=r+Qk, a compatible row is exactly m/gcd(m,g) | (βk−c). Because (β,c)=1, the reduced modulus of a live row is coprime to β. Also |c|<β, and activation gives k≥1. The normalized affine map in the fiber therefore has denominator β, not vQ; full cancellation is possible when Q divides vr−u. Its centered multiple union has Haar measure Q μ(V), since the normalized denominator is invertible modulo every projected divisor. The elementary uniform centered harmonic bound gives, up to a factor 2,

    Σ_(n≤X, section activates n) 1/n ≤ β H_(β(X/Q+1)) μ(V).

Indeed 1/n≤1/(Qk)≤(β+|c|)/(Q(βk−c)) if c<0; for c≥0 the second factor can be β. Thus the displayed inequality holds with an absolute factor 2 for both signs, which is all that is needed. Changing the start k by a bounded amount for the fixed section has no effect on the finite-head logarithmic limit; the usual affine transfer in the centered proof gives limit μ(V). The same finite-head limit holds under any fixed residue-cylinder restriction.

Consequently countably many sections with Σ β_i μ(V_i)<∞ have the same conclusion for their union. In the summable tail assume β_i μ(V_i)<1. If a section is active by X, some compatible full modulus is ≤X, so μ(V_i)≥1/X and β_i<X. Therefore the extra harmonic horizon costs at most 2 log X+O(1), uniformly in active tail sections. Finite unions of sections follow by finite periodic approximation of each one. This extends the denominator rule to affine fibers and allows a factor g in comparison with the naive vQ bill.

## Mixed tails: count a shared prefix once

More generally let the bank be countably partitioned into families each with the finite periodic approximation property in logarithmic density (e.g. a clean section above, or a finite-center family covered by the local prefix lemma). In the union of families beyond a growing finite head, split the **rules**, not necessarily whole families, into two tail parts.

1. Assign the first part to clean affine sections with total β μ(V) tending to zero.
2. Cover the second part by ancestor progressions: every discarded row is contained in one covering congruence of modulus q dividing its full modulus. Ask for a cover with total Σ1/q tending to zero.

Then the full activated union still has logarithmic density equal to its Haar width, also in any fixed residue cylinder. The first part is uniformly small by the activation argument just given; the second is uniformly small already in counting density, since an activated hit in an ancestor of modulus q starts no earlier than q. Their Haar weights are bounded by the same charges. Approximate the remaining finite head by periodic sets and let the two charges tend to zero. The split and cover may depend on the head. In step 2 a prefix is paid once however many residual charts use it; summability of their individual bills is not needed.

For example, let q_j=2^j and let the j-th large batch contain any finite number of otherwise unrelated charts, all of whose exceptional rows pass through the single zero cylinder modulo q_j. Every tail starting beyond the first J batches can cover all remaining exceptional rows by the *one* prefix zero mod 2^(J+1). The individual sum of exceptional charges can diverge by making batch sizes ≥2^j. Clean rows can carry an independently summable affine bill, or be absent. This is a hybrid sufficient condition, not a logarithmic-density proof for arbitrary banks.
