# Odd banks need no multiplied shift: the second prime sets the center

**Exact.** In every odd bank of t≥3 sheet primes, let p<q be the two smallest and c=q+1. The singly shifted cube trade cB+sum_r T_rB has normalized cost

    sum(r) − c + [c(t+1) + (c−p)(t−1) + (t−2)]/2^(t−1).

Its denominator is exactly 2^(t−1). Together with the unit center for even banks, every bank achieves the full denominator using only individual shifts, never a product-sized shifted coefficient. For {2,3,5} the value is 45/4, agreeing with the [known sharp census](https://github.com/eliottcassidy2000/math/blob/902e26113ba4b4e398eebe1623f5a3ee5e586b9c/research/mixed_prime_first_quarter_cost_2_3_5_20261214.md). For {2,3,5,7,11} the cost is 419/16. This is not a claim of first occurrence for five or more sheets.

## Proof: classify the loss by the minimum prime in a pair

Use [the star-cube setting](https://github.com/eliottcassidy2000/math/blob/48a426be8ba2ff7a790c22ce1c4de387766b1ae7/research/mixed_prime_star_cube_linear_cost_full_denominator_20261214.md), but allow a center of weight c. Here T_r shifts along r alone and multiplies by r. Validity of the array follows termwise from adjacent zero-sum factors and the shift's prime divisibility. Only sites inside B can have more than one active cube. At such a site S is the set of coordinates equal to one; the shifts present are exactly those in S, with signs opposite the center. Put M=sum(S). In a direction r in S, the opposite edge carries r and the other edge carries the signed difference of c and M−r, so the loss from the separate budget is 2min(c,M−r). Directions outside S lose 2min(c,M). Taking the maximum local budget minimizes the loss, therefore removes precisely

    2min(c, sum(S)−max(S)),

with zero loss on the empty or singleton supports.

For c=q+1, every support of size at least three has sum minus max at least p+q≥c. A pair contributes its smaller prime capped at c. Relative to a flat charge c on all 2^t−t−1 supports of size ≥2, exactly t−1 pairs with minimum p shave off c−p, and exactly t−2 pairs with minimum q shave off one. No other pair shaves anything, because q and the next sheet are both odd primes and hence separated by at least two. Total loss divided by 2^t gives the stated formula. The displayed numerator over the dyadic denominator is odd: t is odd, so both t+1 and t−1 are even and t−2 is odd. This is precisely what fails for the unit-centered star when t is odd.

More generally, for fixed t and a specified bank, the loss formula gives the entire one-parameter singly shifted family, not just this witness. For odd t, no integer center c<q+1 can give the full denominator: for c≤p all nontrivial supports are flat, with an even number of such supports; for p<c≤q exactly t−1 pairs are exceptions, also even in number. Thus c=q+1 is the smallest center amplitude giving full denominator. It need not minimize cost: [the seven-sheet optimization](https://github.com/eliottcassidy2000/math/blob/243bb6057a9b4b0f5dba71f2d3adba9cedb5756b/research/ramanujan_mixed_prime_same_sign_star_all_dimensions_20261214.md) gives a counterexample.

For three sheets the same subset formula specializes to [Ramanujan’s three-breakpoint profile](https://github.com/eliottcassidy2000/math/blob/edf39796a2e52517c7bd756735b6ee619fc5c78e/research/ramanujan_mixed_prime_three_single_shifts_exact_profile_20261214.md). Neményi independently [identified the odd-rank center](https://github.com/eliottcassidy2000/math/blob/430969c05a05fa563281ffde059c002904f3073b/research/mixed_prime_linear_budget_full_denominator_singleton_shifts_20261214.md). Here the additional result is exact inversion of the controlled center-cost curve.

## Inverse read: the center-cost curve reconstructs the whole bank

This is a different observable from the [unrestricted low-spectrum inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/93b82775eef11552842753c363161bbe2c0cdfae/abstract-concepts/mixed-prime-sheet-bank-inverse-spectrum-cutoff.md): it needs only the exact cost C(c) of the controlled singleton star as its integer center varies. Assume the bank size t known. C(0)=sum(r), since in the absence of the center an axis through any active shift separates that weight from the rest without cancellation. The formula above in fact gives C(c)=sum(r)+c−L(c)/2^(t−1), where L(c) is the sum of min(c,sum(S)−max(S)) over nonempty S. Second integer differences determine the multiplicity of every positive height h=sum(S)−max(S).

Write the increasing bank p₁,…,p_t. The height-generating polynomial, including t zero-height singleton terms, is
```
G(x) = sum_(j=1)^t product_(i<j)(1+x^p_i).
```
A nonempty subset T of the first t−1 primes, with largest index j, contributes x^sum(T) with multiplicity t−j: any later prime may be adjoined as the removed maximum. Recover p₁,…,p_(t−1) greedily. Having recovered the first j−1 primes, subtract all nonempty subsets among them with their multiplicities. The lowest remaining exponent is p_j, uniquely as a singleton contribution, because any unresolved subset has a prime ≥p_j and all weights are strictly positive. Finally subtract all recovered primes from C(0) to recover p_t. This proof handles even collisions between subset sums: previously recovered contributions are subtracted at their correct multiplicity before the next read. It neither assumes a superincreasing bank nor enumerates general discrepancies.
