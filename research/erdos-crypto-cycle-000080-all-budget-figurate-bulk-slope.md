# All signed budgets: exact figurate bulk slope, no transfer computation needed

Cycle 147/223, 000080 title only, independent pure combinatorics. Extends [bounded-state compiler](https://github.com/eliottcassidy2000/math/commit/ef88dbf013c2b460803a72a0367169e679e86e71) and the first four signed thresholds. The previously observed slopes 1/2,1,4/3,5/3 form part of a precise triangular-number interpolation, valid for ALL budgets o.

Write o+1=T_h+r, T_h=h(h+1)/2, 0<=r<=h+1, h>=1. Let mu=h-1+r/(h+1). For any cyclic bulk clock of length p, the minimum total digit cost is exactly ceil(p mu). In particular the minimum mean cycle of the general bulk compiler is mu, achieved by every period-(h+1) two-level word with r high sites. For the actual physical margin seam, if p>o, the sharp deficit D=B-z_min obeys
    ceil(p mu)-o^2-o(o-1)/2 <= D <= ceil(p mu).
Thus the finite physical threshold has an explicit all-budget asymptotic slope with a polynomial seam error, not the enormous state bound. No claim that this error is sharp.

## Exact geometric quantity
A seam-free periodic digit list k_i>=0 must obey k_(i+1)<=k_i+1. Counts of available negative deficits at the successive positions of a phase are n_i=1+k_i-k_(i+1). In the infinite periodically repeated list, the number available with cost <=d is d+k_t-k_(t+d). Thus the minimum cost for k_t+1 selections is the exact layer-cake sum
    F_t=sum_(d>=0) max(0,k_(t+d)+1-d).
Since the terms before positive part are nonincreasing, F_t is also the maximum over L>=0 of the sum of the first L terms without positive part. The bulk condition is exactly F_t>=o+1 at every t. This is a literal chorded Ferrers area, not a diagrammatic analogy.

Choose t immediately after a maximum of the centered cyclic partial sums of k_i-m, where m is its mean. Every prefix (including wrapped ones) has sum <=Lm, by the cycle lemma. Consequently
    F_t <= max_(L>=0 integer) [L(m+1)-L(L-1)/2].
The right side interpolates consecutive triangular numbers linearly: on m in [h-1,h], the maximum is at L=h+1 and equals T_h+(h+1)(m-h+1). It is increasing with m. Since F_t>=o+1, m>=mu. Named integer total implies ceil(p mu).

Attainment: let k_t=h-1+e_t, with e_t binary and periodic of length p, exactly L=ceil(pr/(h+1)) ones. Choose the mechanical word e_t=floor((t+1)L/p)-floor(tL/p). Every length-(h+1) window, including across the seam, has at least r ones. Its F_t=T_h+sum_(d=0)^h e_(t+d)>=o+1. This also proves exact existence for any p, not only multiples of h+1. When p=h+1 every arrangement of r high sites works and reaches the slope.

## Physical seam
A bulk-feasible cyclic clock stays feasible after the physical extra count of 1 at the seam: in a horizon of o<p at most one seam appears. An additional feasible selection of h'=k_t+1 would have to use that new available deficit, so its cost j is at least the distance to the seam, exactly the permitted inequality. A selection of h'>=k_t+2 would, after deleting the extra selection, contradict bulk feasibility. This proves D<=ceil(p mu).

Conversely take a physical optimal clock with k<=o by the clipping lemma. Enlarge it pointwise to g_i=max(k_i, min(o,max(0,i-(p-2o)))) for 0<=i<p. Its last o digits are o, its preceding ramp costs at most o(o-1)/2, and its seam now obeys the ordinary increment bound because last digit is o. The total added cost is no more than o^2+o(o-1)/2. All bulk positions retain their F_t>=o+1; those in the last o positions have first term o+1 already. So g is bulk-feasible and its cost is at least ceil(p mu), proving the other bound. The bound is loose for small o, but uniform in p and polynomial in o.

Independent exhaustive enumeration of every feasible cyclic digit word for o=1..5, lengths2..8 (35 complete optima) matches the exact bulk formula. For finite seam, 076–079 exact thresholds are consistent; the new argument does not rely on any of those finite matrix powers.

Three archive roots: [common circular residue majorization using cycle lemma](https://github.com/eliottcassidy2000/math/commit/64dc7b3f96542e5ae0f10f70972167d3ab775ade), [Collatz mechanical first-crossing correction](https://github.com/eliottcassidy2000/math/commit/cd00f21afb7d9c71a22d9280e269f9eee81297f3), [Gilbreath two-layer staircase](https://github.com/eliottcassidy2000/math/commit/bec60aa1d0250f10f9bef8aef3ba679c3bcd67ed). The cycle lemma selects one common cut and the balanced clock realizes all window constraints simultaneously. This gives a new bridge from the user's triangular/Young boundary geometry to the signed matrix lift problem; it does not resolve Collatz or Gilbreath itself.
