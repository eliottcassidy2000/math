# The two quintic exceptions have a closed one-probe budget

[Euler's quintic census](https://github.com/eliottcassidy2000/math/blob/6d42126b873ca38246e96d7d2ca111eba9b0d028/research/euler-palette-quintic-projective-orbit-census.md) and [partition reduction](https://github.com/eliottcassidy2000/math/blob/c1c14a7e4e46556ab0001090d71330b9595cf6b0/research/euler-palette-quintic-one-probe-partition-budget.md) leave a finite optimization when p≡±1 mod 5, with two exceptional classes. This closes that optimization. If s=(p²−1)/5 is the number of ordinary classes and w_i are the partition weights in increasing order, including empty and counting ties, then the exact minimum number of generators is
[
 10left(sum_{i=1}^{s} w_i+lceil w_{s+1}/5ceil+lceil w_{s+2}/5ceilight).
]
Thus the two exceptions contribute two independent ceiling terms at distinct cutoff positions. They never incur a collision surcharge at the relevant primes.

## Removing two partitions moves two cutoffs

The two exceptional physical partitions have weights h_1≤h_2 and must be distinct. Their encoded ordinary partitions are their fivefold multiplicity repeats, with weights a=5h_1 and b=5h_2. These two ordinary codes are forbidden. Put W=w_(s+1), V=w_(s+2). Excluding these two distinct partitions raises the sum of the s cheapest ordinary weights by exactly
[
 (W-a)_++(V-b)_+.
]
To see this, take the last two weights of a prefix of size s+2. If both forbidden partitions lie in that prefix, the new cheapest sum increases by W+V−a−b, except that removing a forbidden partition already at a replacement position costs zero; the same formula gives zero for its own cancelled contribution. If only the smaller forbidden partition lies in the prefix, the second cannot have weight below V and the first replacement costs (W−a)_+. If neither lies there the cost vanishes. At ties one may choose the ordering of equal weights freely; all resulting costs agree. Direct enumeration also verified the formula over all deletion pairs in the first 22 partition entries for every admissible prefix.

The contribution of exceptional i is then h_i+(T_i−5h_i)_+, for T_i=W,V. Each separately has minimum ceil(T_i/5), attained at that ceiling. Because the smallest odd prime with p≡±1 mod 5 is 11, s≥24, and already W≥6 (only 19 partitions have weight ≤5). Both chosen h_i are therefore at least two. If their weights coincide, use the distinct partitions (h_i) and (h_i−1,1); this gives distinct encoded codes at no extra cost. The ordered cutoffs ensure h_1≤h_2. The original companion-pencil construction attains the formula, and the quota on available quintic polynomials is the same as in Euler's reduction.

The calculation uses the exact probability oracle, not sample estimates, and does not imply an arithmetic theorem for primes.
