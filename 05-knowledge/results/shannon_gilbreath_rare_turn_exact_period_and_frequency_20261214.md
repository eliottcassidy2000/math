# The last turn is the most frequent mixed constant-row word

This combines [Cauchy's winner-cone volume](https://github.com/eliottcassidy2000/math/commit/f514d359a5ca07ecaf5ba5966d06517c13d83b14) with [Euler's minima coordinates and their descent-set weights](shannon_gilbreath_sharp_one_spare_three_decks_20261214.md#eulers-inverse-coordinates-have-permutation-descent-weights).

Take n positive gaps (n+1 strictly increasing integer inputs) in [1,P]. Fix a sign word of k strict, constant rows, then a tail of tie rows, or no tail if k=n-1. For r=0,...,k let D_r count the permutations of r+1 letters with exactly the descents prescribed by the R's in the first r rows. Let w_r=binom(n,r+1)D_r and W=sum w_r. The row minima a_0,...,a_k are independent positive integers and the total gap span is sum w_r a_r. Thus for the number N(P) of matching input tuples,
```
sum_(P>=0) N(P) q^P = q^(1+W) / [(1-q)^2 product_(r=0)^k (1-q^w_r)].
```
Here one factor (1-q)^(-1) accounts for translation and one for unused slack after the final input. Consequently N(P) is an exact quasipolynomial of degree k+2 with **minimal period** lcm(w_0,...,w_k) and leading coefficient
```
1 / [(k+2)! product_(r=0)^k w_r].
```
The rational function is proper; partial fractions prove quasipolynomiality for every P>=0. No root of a denominator factor is canceled by the monomial numerator. A primitive w_r-th root is therefore a genuine pole; a quasipolynomial period must be divisible by every w_r. The pole at 1 gives the displayed leading coefficient. All other poles have strictly lower order.

For k>=2, among all words that use both directions, a word that changes direction **only at its final row** maximizes the count at every P. The other maximizer by reflection has the same weights. Its leading coefficient is exactly 1/k of the pure direction case. An earlier switch has strictly smaller leading coefficient.

To prove the extremal statement, a mixed comparison word of length r has at least r realizations on r+1 labels. At its first switch, the preceding run is monotone and the last comparison is the opposite. The first r values are determined in order once the final value is chosen, and in the increasing-first convention any final value except the greatest is allowed. There are r choices. Appending another comparison adds at least one realization: every old linear extension permits the new label as the appropriate extreme, and there is at least one with the new label nonextreme. In the increasing append case, the old final position cannot be a greatest element of the path order because its prefix was mixed. Some old position is not below the old final position, hence is not below the new one (the new position attaches only to the old final position); an order extending the path can put it after the new one. Reversing order gives the decreasing case. This proves D_r>=r whenever the r-prefix is mixed, in particular D_k>=k. A final-only switch has (D_0,...,D_k)=(1,...,1,k), entrywise minimal among mixed words. The same vector of minima and the same translation remains valid when its span weights are decreased, proving the pointwise count comparison. An earlier switch imposes D_r>1 somewhere among r<k, proving the strict leading-coefficient claim.

Example: n=4 gaps and k=2 rows followed by ties. RR has weights (4,6,4), period 12 and leading coefficient 1/2304. RL has weights (4,6,8), period 24 and leading coefficient 1/4608. Same tie rank, now a different exact period as well as different volume. These comparisons concern full integer intervals, not uniform samples of arbitrary pools or consecutive primes.


## Prime-subsequence consequence: no reversal within this particular family

Cauchy's two general winner cones can have different prime weights. In contrast, all constant-row direction words at a fixed tie depth have the very same integral tie lattice. With a uniform strict winner in each of the first k rows, those absolute-difference rows are signed ordinary finite differences. Hence the first all-tie row is precisely Delta^(k+1)g=0. In source positions this says the list p_0,...,p_n is an integer-valued polynomial of degree at most k+1 on these consecutive indices. If k=n-1 and no tie row remains, the same polynomial statement is simply the Newton interpolation identity. In either case the common unrestricted integral lattice is parametrized bijectively by
```
p_i = sum_(j=0)^(k+1) u_j binom(i,j),    u_j in Z.
```
Triangular evaluation at the first k+2 indices makes this an integral parametrization, not just a rational isomorphism. The direction words are open real cones in this common lattice, cut by 1<=p_0<...<p_n<=P. Their volumes are exactly the leading integer coefficients already computed. The frozen coordinate forms are pairwise nonproportional (the coefficients of u_0,u_1 are 1,i) and locally admissible (choose u_0=1 and higher u_j=0). Therefore the [Green–Tao linear-forms theorem](https://annals.math.princeton.edu/2010/171-3/p08), with the [Green–Tao–Ziegler inverse theorem](https://annals.math.princeton.edu/2012/176-2/p11), gives for each such fixed word
```
prime tuple count ~ (common singular series) P^(k+2) /
                    [(log P)^(n+1) (k+2)! product w_r].
```
To unweight, first work where every p_i>=epsilon P and then bound the remaining strip by the nonnegative von Mangoldt count on p_0<=epsilon P. For p_0<P^eta, for any fixed 0<eta<1, its thin strip can instead be split dyadically into polynomial-size regions, or use the bound O(P^(k+1+eta)) on all integer tuples there. On the remaining strip all log p_i>=eta log P, and its scaled volume tends to zero with epsilon. Prime powers have negligible contribution by slicing at a fixed coordinate and counting O(P^(1/2)log P) power values. The statement allows intervening primes.

The shared local factor itself has a closed formula at every prime ell>k+1. Put d=k+2 and t=min(n+1,ell). All binomial coefficients of order <d form a polynomial basis over F_ell. At j distinct indices the zero constraints have rank min(j,d) by interpolation. Inclusion–exclusion gives
```
beta_ell = (1-1/ell)^(-(n+1))
 [ sum_(j=0)^min(d-1,t) (-1)^j binom(t,j) ell^(-j)
   + 1_(t>=d) (-1)^d binom(t-1,d-1) ell^(-d) ].
```
This also proves absolute convergence, since for ell>n the pair constraints give beta_ell=1+O_n(ell^-2). The finitely many remaining local factors follow directly by reducing the integral Newton evaluation matrix. Thus no singular-series reversal is possible *inside* this fixed-rank row-constant family: among mixed words, the last switch retains its optimum asymptotic on prime tuples, and its ratio to a pure word remains exactly 1/k.
