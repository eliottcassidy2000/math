# The first fractional mixed-prime cost for every bank

Remove the separation hypothesis from the [first fractional footprint](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md). For **every** bank with two or more sheet primes, let p<q be its smallest two. Then the first nonintegral normalized padded degree is p+q+1/2. Its oriented discrepancies are the two global signs of the same 3-by-3 footprint, extended by the alternating binary factor in every other direction. A bank with just one sheet prime has integral normalized costs.

Use the [sitewise prefix-max norm and block quotient](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). In a prime-free b-block on t axes, the cost is b/2^t times the sum of the maxima and is at least b/2^t times the absolute mass of its array. An axis is high if the array uses an exponent >=2 on it. Binary axes factor out with alternating signs.

## A corner costs the product, not the larger marginal

If a site is high on two axes of primes u,v, fix the two high exponents. The remaining zero-line slice has at least 2^(t−2) nonzero sites and each is divisible by uv. For each such site, fix its other exponents and examine the two-dimensional plane. Both the row and the column through it require opposite mass at least its absolute value, on disjoint sets of sites. Since total plane mass is zero, its absolute mass is at least four times that value. The resulting planes are disjoint. Hence any simultaneous high site costs at least b u v. In the budget K=p+q+1/2 no such site exists, since p q>K.

## Two high axes already cost their sum

A fractional block must have at least two high axes: with zero or one, all others factor out and the one-axis prefix total is twice an integer. Let r be its largest high prime. Then r>=q; in the budget K, its highest possible exponent is 2, since r²>K. Call the three slices A_0,A_1,A_2. The r-direction by itself costs
```
b/2^(t−1) * (||A_0||_1 + ||A_2||_1).
```
The second norm is at least 2^(t−1)r. If another prime u is high at exponent e>=2, it cannot meet the high r slice by the corner bound. Hence on that u-level the first and middle r-slices cancel exactly and both are nonzero. In the first slice the u-level has minimum support 2^(t−2) and weights divisible by u^(e−1). Cancellation along u inside A_0 at least doubles that absolute mass. Thus the block costs at least b(r+u^(e−1)).

It follows that b=1, r=q and u=p are forced for a fractional block in budget K. The p-exponent can be only 2 at a high site, since q+p²>K. All other axes are binary. This argument avoids any estimate on the number of sites in the high q-slice, which was the only point requiring separated primes in the earlier proof.

## Exact 3-by-3 norm in one line

Write A=a p and B=b' q for the nonzero high row and column amplitudes. The zero corner and line sums make the array
```
 x          -x-B       B
 -x-A        x+A+B    -B
 A          -A         0 .
```
Directly from the prefix-max formula, four times the normalized norm is
```
3|x| + 3(|A|+|B|) + max(|x+B|+|A|, |x+A|+|B|).
```
By the triangle inequality this is at least 4(|A|+|B|)+2|x|. In budget K the amplitudes must have magnitudes p and q and x is -1,0 or 1. At x=0 the cost is the integer p+q. At |x|=1 the cost is p+q+1/2 precisely when both A and B have sign opposite to x, and is p+q+1 otherwise. Thus the unique footprint up to sign is
```
 -1     1-q      q
 1-p    p+q-1   -q
  p     -p       0 .
```
No additional nonzero b-block can fit once this footprint occurs. This proves the first threshold and orientation count for all banks, including neighboring primes and banks with many extra directions. The result does not claim that higher fractional costs are always half-integers.
