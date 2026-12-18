# A short constant offset for any prescribed quadratic endpoint wheel

**PROVED, finite wheel only.** The [constant-interior repair](https://github.com/eliottcassidy2000/math/blob/50828161ba96dcd2a8447fd756fc0f3029fe166c/research/gilbreath-sparse-ap-block-defects-splitting-prime-obstruction.md) may choose the cumulative offset modulo the full prime product. A character completion shows that the search interval can instead be essentially the square root of that product, uniformly in the nominal starting endpoint.

Let F(i)=ai²+bi+c with integral coefficients, and let P be k distinct odd primes avoiding a. Write M=prod P. Seek an even constant offset 2j such that F(i)+2j has **no** zero modulo any chosen prime for any integer i. For any interval I of H consecutive choices of j, the number of eligible offsets is
`
 H * prod_(p in P) ((p−1)/(2p))
   + O(2^(−k) log(2M) * prod_(p in P) (2+sqrt(p))).
`
The constant is absolute; uniformity includes a,b,c and the placement of I. In particular every interval of length at least a suitable absolute constant times
`
 sqrt(M) log(2M) * prod_(p in P) [(1+2/sqrt(p))/(1−1/p)]
`
contains a working choice. For fixed k this is O_k(sqrt(M) log M). Full CRT alone would give a uniform interval of length M.

## Proof

For each p let Delta_p(j)=b²−4ac−8aj modulo p. It is a nonconstant affine function under the hypotheses. Over F_p the shifted quadratic has no root exactly when this discriminant is a nonzero nonsquare. Its indicator is
`
 (1−chi_p(Delta_p(j))−1_(Delta_p(j)=0))/2.
`
Expand the product of these three-term factors across primes. A term chooses a set S of character primes and a disjoint set Z of zero-discriminant primes. If S is empty, CRT reduces the Z constraints to a single progression of modulus d=prod_Z p. Its number of hits in I is H/d+O(1). Summing these main terms with their signs gives exactly H·2^(−k) prod_P(1−1/p); the errors over all Z are O(1).

If S is nonempty, restrict to the Z progression and write j=j0+dt. The discriminants are nonconstant in t at every p in S since d is a unit there. Up to a fixed sign, their product is one shifted primitive quadratic character modulo m=prod_S p, by CRT. Fourier completion bounds its sum on the resulting interval by O(sqrt(m) log(2m)): complete periods sum to zero, its nonzero Fourier Gauss sums have absolute value sqrt(m), and the finite interval Fourier coefficients have total O(m log(2m)). See the [same completion in the affine splitting-clock moment proof](https://github.com/eliottcassidy2000/math/blob/ec13a9afde23dd1966fe1c357059c5ebd0720cbd/research/fermat-gilbreath-affine-prime-endpoints-splitting-clock.md). Finally sum sqrt(m) over the three assignments at every prime, with weights sqrt(p) for S and 1 for either Z or the constant. This is prod_P(2+sqrt(p)); restoring 2^(−k) gives the stated error.

## Boundary and scope

In the [11,13,17 Hall-deficient toy tape](https://github.com/eliottcassidy2000/abstract-structures/blob/a797f1373f686e766ee5e881d7e26de4eac19c00/abstract-concepts/gilbreath-wheel-exact-offset-veto-density.md), the least nonnegative working constant **even offset is 12**. For offsets 0,2,4,6,8,10,12 respectively, checking the three cyclic root counts gives (2,0,0), (2,0,0), (0,2,2), (0,2,2), (0,2,0), (2,2,0), (0,0,0). This does not replace the offset palette {0,2,4} in the Hall result; here the task is specifically to find one fixed interior offset in a larger interval.

A single fixed offset can be undone at the last endpoint when both original endpoints are wheel-safe, at the cost of changing just the first and last block sums. For a positive even eight-gap toy tape, the first and last sums must be large enough to leave eight positive even gaps; they can be made large by changing the nominal linear term by a multiple of M, which preserves the residue test. As in the cited construction, intervening positions can then be filled with multiples of 2M before the last gap. Neither the short offset nor that padding certifies actual primality or depth-six Gilbreath saturation.
