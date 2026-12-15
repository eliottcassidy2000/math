# The deepest observable digit of an angular low-order layer

For the [exact-support lattice at cutoff h](https://github.com/eliottcassidy2000/math/blob/96dd069c7255a7fbdaf57c19fc238cd3c8d89687/research/scalar-angular-exact-support-all-quotient-depths.md), let a_i be the cyclic depths, n=Σa_i, h_i=min(h,a_i), g=min_i(a_i−h_i), and r_0 the number of indices attaining that minimum. Put k=p−1−j for the reciprocal angular weight. The largest Smith exponent of the supported lattice, relative to its entire coordinate layer, is
```
n−1−g,
```
and its multiplicity is exactly
```
binom(r_0+k−1,k).
```
Thus the deepest loss is controlled by the *shortest remaining lift*, while its count records how many coordinates share that shortest lift. For balanced rank two this gives p−j at every cutoff; with unequal depths a>b and h<a, there is one deepest factor. Once h reaches a both dimensions count and the deepest multiplicity becomes p−j.

Indeed the inverse of the layer presentation in that note has row at quotient mark v equal to the reciprocal quotient row with its angular factor stripped, multiplied by p^(e(v)−n), where e(v) is the least lift order exponent. That row has a unit before the p-power scaling. The smallest e is g+1, attained by choosing a nonzero coordinate of valuation h_i−1 and lift deficit g. A quotient mark attains this minimum exactly when it uses only these r_0 coordinates and is supported entirely at their top digits p^(h_i−1): a nonzero coordinate in any other direction, or any lower digit there, forces a bigger lift. This proves the largest exponent.

Multiply the inverse by p^(n−1−g) and reduce mod p. The only surviving rows are the projective directions of that r_0-dimensional top-digit space, and their entries are (u·x)^k over F_p with x the reduction of the character generator on those coordinates. Every projective x is covered, since we can lift its coordinates and take the generated cyclic mark. These rows have rank equal to the dimension of homogeneous degree-k forms in r_0 variables. The powers of linear forms span by polarization since k! is invertible. Evaluation is injective since k<p and a polynomial of degree below p in each variable cannot vanish throughout F_p^(r_0) unless zero. This gives the binomial multiplicity, because the rank of the normalized inverse mod p counts exactly the largest exponents of the original lattice.

For one named character mark in the *full* row-weighted image, with nonzero generator coordinates x_i, the same inverse gives its isolated change threshold explicitly: p^(n−1−min_{x_i≠0} v_p(x_i)). The least element order that can pair nontrivially with it is one plus that minimum valuation; a single coordinate there attains a primitive p-th-root evaluation. This need not agree with the transposed convention.

These are scalar lattice statements, not an identification of the projective Lean comparison.
