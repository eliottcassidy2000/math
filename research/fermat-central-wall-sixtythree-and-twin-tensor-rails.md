# The central CRT wall is exactly a divisor chart of 63

The [signed wedge](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md) allows a diagonal root of 2 or −2. The older [central table chart](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md) marks the actual central diagonal entry 4^−1 modulo an odd modulus m. Combining these two conditions gives a much tighter finite cutoff than the unrestricted wedge.

## Exactly which central cells glue

At an odd prime power dividing m, the *central entry* equals +2 exactly when that prime power divides 7, and equals −2 exactly when it divides 9: multiply by 4. Thus the central cell lies on a signed wall at **every local prime power iff m divides 63**. In this case the entry really is a square, with root 2^−1, but it uses a **global** choice +2 or −2 iff m divides 7 or 9. The nontrivial mixed cases are precisely **21 and 63**. In both, 4^−1 is the integer residue 16, equal to −2 on the 3-primary component and +2 on the 7-component. The central diagonal is an honest square while neither globally prescribed signed product has a root. This is a stronger marked statement than just testing the split types of the modulus, and not a claim that other local ±2 roots occur only at those moduli.

More generally, compare a reciprocal-square mark r^−2 with ±a, with m odd and coprime to ar. Since a r²−1 and a r²+1 have odd gcd one, the prime-power tests glue locally iff m divides their product, and they use one common sign precisely when m divides one single factor. For r=2 and a=2^k, the product is 2^(2k+4)−1. At k=1 this is the precise marked split (2³−1)(2³+1)=7·9 at the Zsigmondy exception 63; the equality alone does not classify primitive primes or imply a descent bound.

## The twin-prime rail has its own two-sided tariff

The [2,4,8 sandwich atlas](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/twin_sandwich_18_dyadic_and_42_common_return_20261209.md) uses the inward signed half-steps on a center C: C−1 takes (3x+1)/2 and C+1 takes (3x−1)/2. This creates center C'=3C/2. Ask for all flank pairs at times −k,...,j to consist of primes **greater than 3**. Then every center is even and divisible by 3, so necessarily

    2^(j+1) 3^(k+1) | C.

The first power is read at the last center and the second at the earliest. Conversely this condition supplies all the integer centers and removes every obstruction at 2 and 3; it is not sufficient for primality. With C=2^(j+1)3^(k+1)t, the flank forms are a_i t±1, where a_i=2^(j+1−i)3^(k+1+i). At any p>3 the forbidden t are ±1/a_i. Their exact number is

    2 min(j+k+1, ord of 2/3 in F_p^*/{±1}).

This follows because the pair of bad residues moves by 2/3 at each inward-center step, whereas 4/3 applies to the table parameter, not the inward center. Zero is never forbidden. Thus the prime tuple is locally admissible at every prime; fixed-depth simultaneous prime existence would follow from the corresponding prime-tuples conjecture, not from admissibility alone. The short old example 8→12→18→27 uses 7,9 at the first center and loses odd flanks at the last; 2 and 4 have the exceptional flanks 1 or 3, so none are counterexamples to the tariff.

## Why 9/4 occurs on a literal matrix

Let v(C)=(C−1,C+1)^T and P(C,D)=v(C)v(D)^T be the honest rank-one two-sandwich matrix. For H=[[1,1],[1,−1]], its signed chart is

    H P(C,D) H / 4 = [[CD, −C], [−D, 1]].

Moving both centers inward multiplies these four slots by 9/4, 3/2, 3/2, and 1, respectively. The corner growth 9/4 is the product of two scalar gains, not a growth rate for the whole matrix. In the marked two-halving table rail the parameter instead changes by 3/4, so the raw product parameter changes by 9/16. The exact coordinate conversion over a forward clock is C_i=2^(i+1) h_i starting at C_0=2h_0; it explains the factor of four per step between the two product readings. This is another finite 9/4 mechanism, distinct from the [square-count/cycle-rank chart](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/micro_macro_descent_atlas_20261205/FIFTEEN-PETERSEN-MIRRORS-AND-THE-NINE-FOURTHS-CHART.md) and not an implication about the matrix multiplication exponent.
