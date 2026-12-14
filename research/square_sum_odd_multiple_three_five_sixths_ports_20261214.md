# A five-sixths modular port palette for odd centers divisible by three

Fix a positive odd multiple C of 3. Then the minimum height of an induced square-sum subdivided r-star with center C is at most
$$
\frac{36}{25}r^2 + O_C\left(r^2\exp[-c(\log r\,\log\log r)^{1/3}]\right)
$$
for some c>0. In particular the coefficient at C=3 improves from the earlier upper bound 16/9 to 36/25. This is an upper bound, not a sharpness claim for the actual integer graph.

**Keep every root except odd multiples of 3.** The port at root t is t²−C. If a,b are both odd, their square sum minus 2C is not always excluded by the dyadic test, and the next check handles the whole type. But both selected odd roots are nonzero mod 3, so this sum is 2 modulo 3, a nonsquare. If exactly one root is even, their square sum minus 2C is odd and 3 modulo 4, hence a nonsquare. If both are even, the sum is 2 modulo 4. These are all pair types, including repeated residues. The selected roots have density 5/6. Since 2C has odd dyadic valuation, it is nonsquare and the [private leaf transfer for an arbitrary independent port bank](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md) applies with its existing error. Take M=(6/5)r+O_C(r exp(−cU)) with U=(log r log log r)^(1/3) and discard excess full arms.

**Sharp for palettes certified only modulo 12.** Odd multiples of 3 have square residue 9 modulo 12. For two such roots the port sum is 18−2C≡0 mod 12 because C≡3 mod 6. No root class of that type can be included in a residue palette that excludes square sums modulo 12 (even two distinct roots of the same class make a forbidden residue). On the retained classes the previous argument checks all pairs modulo 12. Thus 5/6 is exactly the largest density for this local certification, not a lower bound on integer independence.

This uses the mod-3 guard only on the one pair type that the dyadic check cannot separate. Applying the guard globally would retain just two thirds; keeping named pair types gives five sixths.
