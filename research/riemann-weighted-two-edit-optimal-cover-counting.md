# Count weighted-optimal covers at binary demand, not only find one

The [weighted binary-level theorem](https://github.com/eliottcassidy2000/math/blob/dbe4afdee3459a92b2f0252aa65beef2b338b9b5/research/weighted-binary-level-two-edit-verifier.md) finds an optimal multiplicity vector for arbitrary binary rational prices at bounded interaction width. The same period-reduction structural input also permits **exact counting of all labeled optimal multiplicity vectors**, for arbitrary fractional slope, unpaired supports, and binary demand. The count is polynomial-time for a supplied fixed-width decomposition if prices are strictly positive. If a price is zero, the literal number of optimal covers is infinite, since arbitrarily many copies of that probe preserve feasibility and cost. A unique optimal cost does not imply a finite cover fiber.

This result differs from [fixed additive excess at slope two](https://github.com/eliottcassidy2000/math/blob/9ef8e27880966c5371a0a5ba9a914e9793f10e29/research/riemann-paired-verifier-binary-level-exact-counting.md). In particular the weights need not be commensurate on a small numerical scale, and there is no bound on the unweighted count of extra reads.

## Set-up and the obstruction to counting by cutback alone

Use the pointed cover cone C={(x,k)≥0:Ax≥k1}; let tau be the optimal fractional cost per demand and delta(x,k)=price·x−tau k. All ray defects are nonnegative. Use the polynomial two-edit bound M on primitive integral ray levels and an optimal ray of level q, 1≤q≤M, from the weighted theorem. That theorem gives a polynomial threshold T, independent of numerical price magnitudes, beyond which the minimum defect is a value delta_r depending on k mod q.

Adding copies of the optimal ray lifts an optimum at a small representative, but is not a bijection on optima. To count we retain all optimal rays and separately control how many nonoptimal rays can appear at any optimum.

## Only boundedly many costly rays in every optimum

Triangulate C into simplicial cones on its existing extreme rays; inclusion–exclusion over faces is sufficient, so no triangulation need be computed. A lattice point in one simplicial cone is an integral remainder in its fundamental half-open parallelepiped plus nonnegative integer multiples of the primitive rays. The remainder's level is at most (P+1)M.

There are at most q−1 full **nonoptimal** ray copies in any optimum, counting multiplicity. Otherwise order any q such copies and look at the q+1 partial levels modulo q, including zero. Two match. The intervening nonempty packet has level divisible by q and strictly positive defect. Remove it and replace it by that many levels of the chosen optimal q-ray. If its level is zero, remove it and replace it by nothing. Both operations preserve demand and lower cost, a contradiction. Strict positivity of prices ensures that a nonzero level-zero ray has strictly positive defect. This argument bounds costly-ray multiplicity for all optimal covers, not just a smallest representative.

Thus, in each simplicial piece, the remainder plus the full nonoptimal rays is one of a finite collection of seeds of level at most (P+q)M. We do not need to find those seeds individually. The unbounded part consists of multiples of the optimal rays of this piece.

## Polynomial-degree rational series

For each optimal ray of level l write its multiplicity as q times a free nonnegative quotient plus a remainder in 0,...,q−1. Fold these remainders into the finite seed. Its enlarged level remains at most O(P q M); its residue fixes the residue of every completion. Its defect also fixes the defect of every completion, since the free rays are optimal. Thus for the ultimate count, retain this seed exactly when its defect equals delta_r for that residue r. For each retained seed all its free completions are optimal above T, and every true optimum above T occurs in this description in its simplex.

The resulting generating function, with inclusion–exclusion across the simplicial pieces, has common denominator dividing
```
D(z) = product_(l=1)^M (1−z^(q l))^(P+1).
```
All its numerator degrees are bounded by a polynomial in P,M,q. Correcting coefficients below T adds only a finite polynomial. The actual series of counts of optimal labeled multiplicity vectors therefore also has this denominator and a polynomial-degree numerator. The argument uses no bound on the bit size of delta_r beyond ordinary rational arithmetic, and no enumeration of the cone pieces.

## Algorithm and bit complexity

Compute the first polynomially many coefficients from the small-demand bag DP of the [weighted theorem](https://github.com/eliottcassidy2000/math/blob/dbe4afdee3459a92b2f0252aa65beef2b338b9b5/research/weighted-binary-level-two-edit-verifier.md#weighted-dynamic-program), storing both the best rational cost and the count of assignments attaining it. At a minimum over alternatives, discard worse costs and add counts on ties; at a join multiply the counts for disjoint forgotten vertices and then sum over admissible splits. For strictly positive prices an optimal x_i cannot exceed k, since truncating it at k preserves every lower-bound support and strictly reduces cost. Thus the DP sees every optimum, not just one truncated representative. Fixing the two actual shore totals makes each assignment appear in exactly one table run.

Compute D from the selected optimal ray and the uniform polynomial bound M. Multiplying the initial coefficient segment by D recovers the polynomial numerator. Obtain the coefficient at the binary demand by recurrence powering. Bit complexity is polynomial: with degree L, coefficients of 1/D at index j are at most binomial(j+L,L), by forgetting the positive monomial weights in the denominator factors. The total coefficient norm of D is at most 2^L. These estimates bound the entries of powers of the recurrence companion matrix at binary indices by polynomial bit length, as in the fixed-excess count. The initial DP counts also have polynomial bit length. This proves polynomial-time exact weighted-optimum counting under the same width hypothesis, with the explicit infinite-count detection for zero-price probes.
