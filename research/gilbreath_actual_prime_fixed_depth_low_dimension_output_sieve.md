# Count actual prime blocks whose fold heights follow an unknown low-dimensional pattern

The [joint fixed-depth sieve](https://github.com/eliottcassidy2000/math/blob/89125c95949668af60084c870aca7a1992f313dc/research/gilbreath_actual_prime_fixed_depth_joint_divisibility_sieve_20261214.md) accepts literal zeros and prescribed divisibility. A different class of output patterns has small **dimension** without having known values. The same exact overlapping-cone pivot gives a saving for those patterns, including positive plateaux at an unspecified height.

Fix depth \(d\ge1\) and block length \(r\). In \(I=(x,x+H]\), with \(X\le x\le2X\) and \(X^\epsilon\le H\le X\), count starts of \(r\)-entry depth-\(d\) blocks of actual consecutive primes whose full input cone is in \(I\). Let \(\mathcal V\subseteq\mathbf Z_{\ge0}^r\) be the allowed output bank and suppose that for \(B\ge1\)
\[
 |\mathcal V\cap[0,B]^r|\le C B^k/K,\qquad 0\le k\le r.
\]
Here \(C,K>0\) may be external parameters, and no independence of output coordinates is assumed. Then the start count is
\[
 \ll_{d,r,\epsilon} \frac H{\log X}\,
 \min\!\left(1,\left(\frac{C}{K(\log X)^{r-k}}\right)^{1/(d+k+1)}\right).
\]
In the first (trivial) regime, use the fixed-cardinality upper bound for the number of primes in the interval itself. Neither a global cap on prime gaps nor a distribution on comparison signs is needed.

## Some consequences

- **Unknown constant plateau**, including unknown positive height: \(k=1\), so the fraction-scale is \((\log X)^{-(r-1)/(d+2)}\). The bound is uniform over the choice of the height at each counted start. If its height must also be positive and divisible by \(m\), the fraction-scale sharpens to \([m(\log X)^{r-1}]^{-1/(d+2)}\), since there are at most \(B/m\) possible plateau heights.
- **Unknown affine progression of heights:** \(k=2\), fraction-scale \((\log X)^{-(r-2)/(d+3)}\) for \(r\ge2\). More generally an output row polynomial of degree at most \(k-1\) has the same exponent \((r-k)/(d+k+1)\). Neither its coefficients nor its starting value need be fixed, and negative differences are allowed; only the actual heights must be nonnegative.
- **Any affine \(k\)-plane** of allowed row heights, or a union of \(J\) such planes, has \(C\ll_r J\), \(K=1\). Choose \(k\) output coordinates whose projection on the plane is injective. If on those specific coordinates positive divisibility constraints are imposed, the same count takes \(K\) equal to the product of their moduli (up to the fixed constants for other coordinates). On a single plane one can choose the best available coordinate projection.
- Allowing at most \(e\) arbitrary outlying positions in a degree-\((k-1)\) polynomial row costs at most \(e\) extra dimensions and a factor \(\sum_{j\le e}\binom rj\) in \(C\). Choose their locations, keep their \(e\) values as extra coordinates, and apply the previous point. If too few uncorrupted sites remain to determine the polynomial, the dimension cap \(r\) recovers the trivial bound.

## Exact moving-window argument

Set \(B=\lceil L\log X\rceil\) with \(L\ge1\). Every top half-gap larger than \(B\) spends more than \(2B\) of the interval length; it spoils at most \(d+r\) possible starts. Its charge is \(O_{d,r}((H/\log X)/L)\). The retained cones have all heights at most \(B\), since nonnegative absolute differences do not increase the maximum.

Write the original half-gaps \(g_i=u+v_i\) with \(v_0=0\). Fix a realized signed chart. Each prescribed output depends only on the \(v_i\), and has coefficient \(\pm1\) on the newest gap of its cone. Fix the first \(d-1\) free shape coordinates and prescribe the entire output vector. The \(r\) overlapping equations then solve the other \(r\) shape coordinates one at a time with unit pivots. Thus across the finitely many sign charts the shape bank costs \(O_{d,r}(C B^{d-1+k}/K)\). This does not equate a signed coefficient with an unsigned Pascal coefficient.

For each shape, the upper-bound prime tuple sieve can ignore consecutiveness. Running \(u\) over its allowed \(O(B)\) values makes every pairwise prime-spacing form a nonconstant affine function, with distinct positive integer values of size \(O_{d,r}(B)\). The divisor-weight moment estimate and Hölder averaging from the joint sieve sum the full singular-factor cost in this family at \(O_{d,r}(B)\). With \(d+r+1\) prime labels, this gives after division by \(H/\log X\)
\[
 O_{d,r,\epsilon}\!\left(L^{-1}
   +\frac{C L^{d+k}}{K(\log X)^{r-k}}\right).
\]
Balancing proves the bound. The constants depend on fixed depths and block lengths; the theorem neither bounds the longest plateau nor shows where a large zero or positive-divisible block can occur at moving depth. In particular it is not a bound for a fixed small modulus without the low-dimensional constraint.

The atlas's sharp cut-to-Laplacian card suggests counting independent output constraints before pooling; the marked-span fiber motivates keeping the unresolved shape coordinates; the quartic wheel shows why even locally admissible exact polynomial continuations deserve an actual-prime count rather than a wheel veto.
