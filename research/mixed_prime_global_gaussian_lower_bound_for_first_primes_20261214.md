# A global Gaussian lower bound for full-denominator trades on the first primes

Let S and Q be the sum and squared sum of the first n sheet primes, and measure degree in normalized units H. **Every full-denominator trade costs at least**
```
S/2 + sqrt(Q/(2*pi)) - o(sqrt(Q)).
```
This is over arbitrary trades; the small prime directions may use high corners, nonminimal prefixes, mixed signs, or multiple amplitudes. If one asks for all n directions to be high in a single block but drops denominator parity, the bound is sharp to this order by the known singleton-star construction. For full denominator, the bound does not assert a matching Gaussian-order upper bound on the initial-prime banks.

## A finite inequality that pays for small sheets without spending the large-sheet fluctuation

Consider a block with every axis high and exact normalized cost <=K. Choose a cutoff L>=5 with L²>K. Write P for the primes above L and U for the remaining primes. The corner bound and high-level bound in the [sitewise norm](https://github.com/eliottcassidy2000/math/blob/c637f07bd071c4e9fcfb2674bdf049e6fc29f40c/research/mixed_prime_first_fraction_all_banks_corner_bound_20261214.md) apply before padding: no site is high in two P-directions, and no P-axis uses exponent >=3. Write k=|U|, h=|P|, and freeze a point w of the U-grid.

At such a point the P-array is an arbitrary signed singleton star. Indeed each high P-slice is binary on the remaining P-axes, and removing the corresponding singleton shifts leaves the binary central checkerboard. Write X(w) for its coefficient at zero and Y_p(w) for the signed shift magnitude at p. Each X and Y_p is a zero-line-sum array on the U-grid (take the corresponding coordinate read of the original array), and Y_p is divisible by p. Moreover if p is high, its Y_p is nonzero. The normalized raw mass before the b multiplier is exactly
```
(1/2) sum_p U_p + 2^(-k) sum_w E_I |X(w) + sum_(p in I) Y_p(w)|,
U_p=2^(-k) sum_w |Y_p(w)|,
```
where I is a fair subset of P. The first term is the disjoint mass on singly high P-sites. The cost dominates this expression.

For a small sheet u>=5 call it attached if it is high somewhere on an array Y_p, and assign it to one such p. Let A_p be the sum of the small sheets attached to p. The [disjoint maximal-pattern lemma](https://github.com/eliottcassidy2000/math/blob/b6ee038890157e7e376212a00765ae9bf37aab82/research/mixed_prime_global_full_denominator_lower_bound_and_tight_bank_optimizer_20261214.md) on the zero-line-sum array Y_p/p gives U_p>=p A_p/2. It applies to the specified high axes even if some other axes are not high. When A_p>0 it is at least 5, and p>=5 implies p A_p/2>=p+A_p. When A_p=0 the ordinary support bound gives U_p>=p. Hence the singly high P-sites already pay half the sum of all P sheets and all attached small sheets.

For each remaining small sheet u>=5, select one high level occupied by X; such a level exists since the original axis is high but it is not high in any Y_p. Wherever any of these selected levels occurs, **all** Y_p vanish. The binary P-cube bill there is consequently just |X(w)|. Apply the disjoint maximal-pattern lemma to the selected X levels, counting only their maximal-pattern slices. Those slices lie entirely in the set with Y_p=0, and so pay at least half the remaining small-sheet sum without consuming any P fluctuation.

On the other w-fibers the law of the centered signed sum is symmetric. Thus E_I|X(w)+sum Y_p(w)| is at least E_eps |sum eps_p |Y_p(w)|/2|. The function of the nonnegative amplitudes on the right is convex, homogeneous, and coordinatewise nondecreasing (condition on all other signs and use E_eps|z+eps a|=max(|z|,a)). By the triangle inequality for this norm, summing its values over w with the factor 2^-k gives at least its value at (U_p)_p. Removing the charged X slices does not change these U_p, since their Y_p all vanish. The fluctuation term is therefore at least E|sum_(p in P) eps_p p/2|.

This proves the simultaneous lower bound
```
cost >= (1/2) sum_(p>=5) p + E|sum_(p>L) eps_p p/2|.
```
Prime-free scaling b>=1 only strengthens it. The key point is not to add two lower bounds for the same cells: attached sheets are paid in the high P-sites, unattached sheets in binary fibers with zero P-fluctuation, and the Gaussian term on the complementary fibers.

## Apply to the first n primes

For costs up to 2S choose L=2 sqrt(S); anything above 2S already exceeds the claim. By the prime number theorem S has order n² log n, Q has order n³ log² n, and the squared weight at p<=L is at most L³=o(Q). The largest retained prime is o(sqrt(Q)). The Lindeberg central limit theorem for the independent signs, with uniform integrability from the second moments, gives E|sum_(p>L) eps_p p/2| = sqrt(Q/(2*pi))+o(sqrt(Q)). The ignored primes 2 and 3 cost only 5/2 in the lower bound. A full denominator forces some block with all axes high, even if the full trade has many blocks, so the bound applies. The [unconstrained singleton-star estimate](https://github.com/eliottcassidy2000/math/blob/f7c98df0de53471d7fe2d8d411b5622b42aff179/research/mixed_prime_singleton_star_prime_bank_gaussian_cost_third_term_20261214.md) attains this order and has all directions high. Proving parity-feasible centers at comparable cost in this non-tight regime remains a separate step.
