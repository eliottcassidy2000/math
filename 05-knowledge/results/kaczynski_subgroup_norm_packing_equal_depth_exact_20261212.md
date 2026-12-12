# Exact subgroup norm packing at arbitrary equal clock depth

2026-12-12. Extends [Hadamard's depth-two norm capacity](https://github.com/eliottcassidy2000/math/commit/ab01f52eb06c6d826f149823ec4dc4424d5bad0e) and the [all-precision conductor bound](https://github.com/eliottcassidy2000/math/commit/70b0f2dd7b789cc8989fdbc795357831f5ead055). We keep the subgroup-norm and full-ideal questions separate.

Let G=(C_(p^a))^d. Given size exponents m_i∈[0,ad], put m_i=a q_i+r_i, 0≤r_i<a, and Q=Σq_i. The maximum exponent of the sum of subgroups of these sizes is exactly

    S_max = a min(Q,d) + sum of the largest (d−Q)_+ residues r_i,

padding with zeros if needed. Equivalently,

    S_max = min_(0≤l≤a) [ld + Σ ((a−l) q_i + (r_i−l)_+)].

To see the upper bound, project onto G/p^(a−l)G, whose kernel has exponent ld. The image exponent of any subgroup of size p^m is at most (a−l)q+(r−l)_+: use Smith coordinates in the equal-depth ambient group, where an invariant axis of length λ contributes max(λ−l,0). Subject to a total size m, that convex sum is maximized by q full lengths a and one residual length r. Adding the separate image dimensions gives the displayed minimization. If Q<d its minimum is the sum of the largest d−Q residues plus aQ (choose a cutoff between the two sorted residue blocks); if Q≥d it is ad. To attain it, assign full axes to cover min(Q,d) distinct coordinates, making them disjoint if Q≤d. If there are unused axes, assign the largest tails to them, disjointly. Any remaining tail can be placed outside its own subgroup's full axes without improving the proven bound. When a tail is present that subgroup has at most d−1 full axes, so the placement is always possible.

Now set A=Z_p[G], B its normalization, K_h=(A∩p^hB)/p^hA. A scaled hidden subgroup norm of size exponent m has scale p^max(0,h−m). The product of j norms is a norm on the subgroup sum, with exponent of its scalar exactly Σmax(h,m_i)−log_p|Σ H_i|. The minimal exponent is attained by setting each m_i=h if h≤ad, or m_i=ad otherwise. Indeed raising an m_i<h does not increase the cost and can only increase S_max; lowering an m_i>h saves at least the decrease in S_max. For the latter, S_max changes by at most one when a single m_i moves by one, by the minimum-of-cutoffs formula (each summand is the maximum image under that fixed cutoff, stepping by zero or one).

Write h=a q+r, 0≤r<a. The least possible scalar valuation of such a j-fold product is exactly

    max(0, jh−ad, r[j(q+1)−d]).

For h≤ad this follows immediately by applying the packing equality to equal sizes; above ad the first nonzero term jh−ad dominates and is attained using the full group. It is sharp also as a coefficient-of-identity trace bound. Allowing arbitrary linear combinations of the scaled norms cannot lower the valuation, since multiplication expands into literal products. Thus the maximum number of factors with nonzero product in K_h, in the subgroup-norm span, is

    ceil(ad/h)                                      if r=0;
    min(ceil(ad/h), floor((d+floor((h−1)/r))/(q+1)))  if r>0.

When this reaches the conductor bound it also gives the exact nilpotence index of the full hidden ideal, by adding one. For a=2 the formulas reduce to Hadamard's result. A genuinely new gap occurs already at a=3,d=7,h=5: the norm span allows four factors, while the full ideal may allow five. A witness or obstruction for the fifth must exploit something other than a sum of individually hidden subgroup norms. No full-ideal claim beyond the matching bounds is made.
